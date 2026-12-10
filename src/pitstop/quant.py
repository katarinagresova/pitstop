"""CDS quantification: assign footprints by P-site, then EM over equivalence classes.

A read is compatible with a transcript's CDS when one of its alignments to that
transcript puts the P-site inside the CDS. Model: a read comes from CDS t with
probability theta_t, and from each of its L_t positions equally, so
P(read) = sum over compatible t of theta_t / L_t. Without the 1/L_t, shared
reads would split by read share instead of density.
EM starts from an even split of every read over its compatible CDSs (no
randomness) and runs until one EM step moves no expected count by `tol` reads.
SQUAREM extrapolates along pairs of EM steps: plain EM needs 10^5-10^6 steps
where near-identical CDSs (histone paralogs, UTR variants) split their reads
by a handful of distinguishing reads.
"""
import logging

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import annotation, bam, offsets
from .tables import write_stats, write_tsv

log = logging.getLogger(__name__)


def assign(aln, anno, table, lengths):
    """(has_offset, psite_in_cds, psite) per alignment. psite is the 0-based transcript
    position of the P-site's first nt, valid (whatever has_offset/psite_in_cds say) once
    has_offset."""
    t = aln.tx
    phase = (aln.pos5 - anno.cds_start[t]) % 3
    off = table[(aln.length - lengths[0]) * 3 + phase]
    psite = aln.pos5 + off
    has_off = off >= 0
    in_cds = has_off & (psite >= anno.cds_start[t]) & (psite <= anno.cds_end[t] - 3)
    return has_off, in_cds, psite


def equivalence_classes(read, tx, n_orf, weight=None):
    """unique[t] = reads compatible with t alone; classes = CSR (class x ORF) holding each member's
    weight in P(read | ORF) (1 without `weight`), counts per class. A read with several compatible
    P-sites on one ORF counts once for it, with the largest weight."""
    w = np.ones(read.size) if weight is None else weight
    key = read.astype(np.int64) * n_orf + tx
    o = np.lexsort((-w, key))
    key, w = key[o], w[o]
    first = np.ones(key.size, dtype=bool)
    first[1:] = key[1:] != key[:-1]
    pairs, w = key[first], w[first]
    r, t = pairs // n_orf, pairs % n_orf
    starts = np.flatnonzero(np.r_[True, r[1:] != r[:-1]])
    sizes = np.diff(np.r_[starts, r.size])
    single = sizes == 1
    unique = np.bincount(t[starts[single]], minlength=n_orf).astype(float)
    counts = {}
    for s, n in zip(starts[~single], sizes[~single]):
        key = t[s:s + n].tobytes() + w[s:s + n].tobytes()
        counts[key] = counts.get(key, 0) + 1
    members = [np.frombuffer(k, dtype=np.int64).reshape(2, -1) for k in counts]   # ORFs, weights' bits
    indptr = np.r_[0, np.cumsum([m.shape[1] for m in members])].astype(np.int64)
    indices = np.concatenate([m[0] for m in members]) if members else np.zeros(0, dtype=np.int64)
    data = np.concatenate([m[1] for m in members]).view(np.float64) if members else np.zeros(0)
    classes = sp.csr_matrix((data, indices, indptr), shape=(len(members), n_orf))
    return unique, classes, np.array(list(counts.values()), dtype=float)


def em(unique, classes, counts, lengths, tol, max_iter):
    """Expected reads per ORF, by EM accelerated with SQUAREM (Varadhan & Roland 2008, scheme S3).
    Stops when one EM step moves no expected count by `tol` reads; `max_iter` caps the EM steps.
    Returns (alpha, EM steps, last max change, log-likelihood)."""
    classes_t = classes.T.tocsr()
    sizes = np.diff(classes.indptr)
    n = unique.sum() + counts.sum()
    pos = np.flatnonzero(unique > 0)
    unique_pos = unique[pos]

    def step(alpha):
        w = alpha / lengths
        return unique + w * (classes_t @ (counts / (classes @ w)))

    def loglik(alpha):
        w = alpha / lengths / n
        return (unique_pos * np.log(w[pos])).sum() + (counts * np.log(classes @ w)).sum()

    alpha = unique + (classes_t > 0) @ (counts / sizes)
    ll, steps, change = loglik(alpha), 0, np.inf
    while steps < max_iter:
        a1 = step(alpha)
        steps += 1
        r = a1 - alpha
        change = np.max(np.abs(r)) if r.size else 0.0
        if change < tol:
            alpha = a1
            break
        a2 = step(a1)
        steps += 1
        v = a2 - 2 * a1 + alpha
        # sums, not BLAS dot products: their result can depend on the thread count
        vv = (v * v).sum()
        s = min(-np.sqrt((r * r).sum() / vv), -1.0) if vv > 0 else -1.0
        # s = -1 is a2, two plain EM steps; move s towards it until no positive count turns <= 0
        not_pos = ~(alpha > 0)
        for _ in range(30):
            ext = alpha - 2 * s * r + s * s * v
            if ((ext > 0) | not_pos).all():
                break
            s = (s - 1) / 2
        else:
            ext = a2
        a3 = step(ext)
        steps += 1
        ll3 = loglik(a3)
        if ll3 >= ll:
            alpha, ll = a3, ll3
        else:
            alpha, ll = a2, loglik(a2)
    return alpha, steps, change, loglik(alpha)


def run_em(unique, classes, counts, lengths, tol, max_iter, stats):
    """em(), with its numbers in stats. Raises RuntimeError if it did not converge. Returns alpha."""
    alpha, iterations, change, loglik = em(unique, classes, counts, lengths, tol, max_iter)
    stats.update(em_iterations=iterations, em_last_max_change=change, em_tol=tol, em_loglik=loglik)
    log.info("EM: %d iterations, last max change %.3g reads, log-likelihood %.6f", iterations, change, loglik)
    if change >= tol:
        raise RuntimeError(f"EM did not converge in {max_iter} iterations (last max change {change:.3g} reads)")
    return alpha


def tie_groups(unique, classes):
    """ORFs that no read tells apart: no unique reads, identical class membership and weights."""
    classes_t = classes.T.tocsr()
    groups = {}
    for t in np.flatnonzero((unique == 0) & (np.diff(classes_t.indptr) > 0)):
        a, b = classes_t.indptr[t], classes_t.indptr[t + 1]
        key = classes_t.indices[a:b].tobytes() + classes_t.data[a:b].tobytes()
        groups.setdefault(key, []).append(t)
    return [g for g in groups.values() if len(g) > 1]


def qc_table(aln, anno, lengths, has_off, psite_in_cds, psite):
    """Reads per read length, P-site region and 5' end phase (qc.tsv), every read of `aln` once: split evenly
    over its alignments to transcripts with a CDS or, if it has none, over all its alignments.
    lengths: the QC read lengths (quant's --qc-read-lengths, default --read-lengths).
    has_off, psite_in_cds, psite: assign() on the alignments of `aln` to a transcript with a CDS at a length
    in `lengths`, in their order in `aln`.
      region  where the P-site is: 5UTR, CDS (start codon to last sense codon) or 3UTR (the stop codon
              and after); NA without a CDS, at a length outside the QC read lengths or without an offset
      phase   (5' end - CDS start) mod 3, as in offsets.tsv, if the 5' end is in the CDS; else NA"""
    has_cds = np.zeros(aln.n_reads, dtype=bool)
    has_cds[aln.read[aln.tx >= 0]] = True
    aln = aln.subset((aln.tx >= 0) | ~has_cds[aln.read])
    weight = 1 / np.bincount(aln.read)[aln.read]
    coding = aln.tx >= 0
    t = np.maximum(aln.tx, 0)   # tx -1 (no CDS) is masked by `coding`
    start, end = anno.cds_start[t], anno.cds_end[t]
    in_cds = coding & (aln.pos5 >= start) & (aln.pos5 < end)
    window = np.flatnonzero(coding & (aln.length >= lengths[0]) & (aln.length <= lengths[1]))
    assert window.size == psite.size
    # small integer codes, not strings and Int64 (less memory), in the order in which a groupby with
    # dropna=False sorts the labels: phase 0-2, NA 3; region CDS 0, 5UTR 1, 3UTR 2, NA 3
    phase = np.where(in_cds, (aln.pos5 - start) % 3, 3).astype(np.int8)
    region = np.full(weight.size, 3, dtype=np.int8)
    region[window[has_off]] = np.select([psite < start[window], psite_in_cds], [1, 0], 2)[has_off]
    qc = (pd.DataFrame({"length": aln.length, "region": region, "phase": phase, "reads": weight})
          .groupby(["length", "region", "phase"])["reads"].sum().reset_index())
    r, p = qc["region"].to_numpy(), qc["phase"].to_numpy()
    qc["region"] = pd.array(np.array(["CDS", "5UTR", "3UTR", None], dtype=object)[r], dtype="string")
    qc["phase"] = pd.arrays.IntegerArray(np.where(p < 3, p, 0).astype(np.int64), p == 3)
    return qc


def quantify(bam_path, gtf, fasta, lengths, out_prefix, offsets_path=None, min_support=30,
             tol=1e-3, max_iter=100_000, qc_lengths=None):
    """qc_lengths: read lengths that get offsets and a qc.tsv region (default `lengths`); it must contain
    `lengths`. Only `lengths` are counted: the other outputs, and the offsets of `lengths`, are as without it."""
    lo, hi = lengths
    qlo, qhi = lengths if qc_lengths is None else qc_lengths
    if qlo > lo or qhi < hi:
        raise ValueError(f"the QC read lengths {qlo}-{qhi} do not contain the read lengths {lo}-{hi}")
    stats = {}
    anno = annotation.load_annotation(gtf, fasta)
    stats.update({f"annotation_{k}": v for k, v in anno.stats.items()})
    aln = bam.read_bam(bam_path, anno, stats)
    bam_aln = aln

    aln = aln.subset((aln.length >= qlo) & (aln.length <= qhi))
    counted = (aln.length >= lo) & (aln.length <= hi)
    stats["reads_in_length_window"] = aln.subset(counted).count_reads()
    aln = aln.subset(aln.tx >= 0)
    counted = (aln.length >= lo) & (aln.length <= hi)
    stats["reads_on_cds_transcript"] = aln.subset(counted).count_reads()

    if offsets_path is None:
        offsets_df = offsets.estimate_offsets(aln.subset(counted), anno, lengths, min_support)
        if (qlo, qhi) != (lo, hi):
            # a second estimate, not one over the QC lengths: read_weights counts a read's alignments in the
            # subset, and a 5' soft clip can put one read's alignments on both sides of the counted lengths
            qc_df = offsets.estimate_offsets(aln, anno, (qlo, qhi), min_support)
            offsets_df = pd.concat([offsets_df, qc_df[~qc_df["length"].between(lo, hi)]]).sort_values(
                ["length", "phase"], ignore_index=True)
    else:
        offsets_df = offsets.read_offsets(offsets_path)
    table = offsets.lookup(offsets_df, (qlo, qhi))
    has_off, in_cds, psite = assign(aln, anno, table, (qlo, qhi))
    qc = qc_table(bam_aln, anno, (qlo, qhi), has_off, in_cds, psite)
    del bam_aln   # only qc_table needs every alignment
    aln, has_off, in_cds, psite = aln.subset(counted), has_off[counted], in_cds[counted], psite[counted]
    stats["reads_with_offset"] = aln.subset(has_off).count_reads()
    psite = psite[in_cds]
    aln = aln.subset(in_cds)
    stats["reads_assigned"] = aln.count_reads()

    unique, classes, counts = equivalence_classes(aln.read, aln.tx, len(anno.tx))
    stats.update(reads_unique=int(unique.sum()), reads_multi=int(counts.sum()), equivalence_classes=len(counts))
    alpha = run_em(unique, classes, counts, anno.cds_len.astype(float), tol, max_iter, stats)

    has_reads = (unique > 0) | (np.diff(classes.T.tocsr().indptr) > 0)
    ties = tie_groups(unique, classes)
    stats.update(orfs=len(anno.tx), orfs_with_reads=int(has_reads.sum()), tie_groups=len(ties),
                 orfs_in_ties=sum(len(g) for g in ties))

    length = anno.cds_len
    density = alpha / length
    quant = pd.DataFrame({
        "Name": anno.tx,
        "Length": length,
        "EffectiveLength": length,
        "ritpm": np.where(has_reads, density / density.sum() * 1e6, np.nan),
        "NumReads": np.where(has_reads, alpha, np.nan),
    })
    write_tsv(quant, f"{out_prefix}.quant.tsv", na_rep="NA")
    write_tsv(offsets_df, f"{out_prefix}.offsets.tsv", na_rep="NA")
    write_tsv(pd.DataFrame([(anno.tx[t], anno.tx[g[0]]) for g in ties for t in g], columns=["Name", "tie_group"]),
              f"{out_prefix}.ties.tsv")
    write_tsv(pd.DataFrame({
        "read": np.array(aln.read_names, dtype=object)[aln.read],
        "Name": np.array(anno.tx, dtype=object)[aln.tx],
        "psite": psite,
        "length": aln.length,
    }), f"{out_prefix}.psites.tsv")
    write_tsv(qc, f"{out_prefix}.qc.tsv", na_rep="NA")
    write_stats(stats, f"{out_prefix}.stats.tsv")
    return quant, offsets_df, stats
