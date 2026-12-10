"""Frame evidence along an ORF: the codon lead score, from `pitstop orfs` outputs. Two votes: the frame model
(frame_model="length", the default; at the end) and the count vote ("codon", next).

Votes. Every codon of an ORF but its start codon votes, from the P-sites of the score lengths in its
3 nt (codons.tsv, summed over libraries; each alignment counts 1). It leads when more of them are in
the ORF's frame than in either other frame. A peak is one codon, so one vote at most.

Null: the ORF is not translated. Each of a codon's 3 positions is weighted by its expected reads from
the EM: the ORF's own density as background, which has no frame, plus, inside the host CDS, the CDS's
density x 3 pi_l(the position's frame in the CDS). This gives the frame probabilities q; across lengths
and libraries they are mixed by their reads in the codon. A codon's reads clump: two reads of a codon
share a nucleotide far more often than independent reads would. So p_i = P(lead) is the larger of the
two extremes, all reads in one clump (q0) and independent reads (multinomial, exact for the codon's
read count). Outside the CDS that is 1/3: with exchangeable frames, no clumping makes a lead more
likely. leads ~ Poisson-binomial(p_i):
z = (leads - sum p_i) / sqrt(sum p_i (1 - p_i)), p = its upper tail, q = BH over the ORFs scored.
min_p is the p if every codon with reads led: how far the ORF's length and reads let it go.

Frame model (frame_model="length", the default). A codon votes from the P-sites of
every length with a frame in its library (inspect's classes clean and two frames, from frames.tsv), each by
its library's frame profile s_bl (frame_weights). Frame g of the codon has the log-likelihood
sum log s_bl((k - g) mod 3) over its P-sites (k: the P-site's nt in the codon). The codon votes when its
best frame is RATIO times as likely as the second or more, and leads when that frame is 0. A codon that does
not vote is left out (not a vote, its reads not counted). Null, P(lead | vote): outside the host CDS, an
untranslated ORF's codon has exchangeable frames (its P-sites moved by one nt, in a circle, are as likely),
and the move changes the best frame by one but not the ratio, so it is 1/3 for any clumping and any mix of
lengths. Inside the host CDS (one of the codon's 3 nt in it) the CDS's frame breaks that symmetry: each
P-site is on nt k with the null share q above, and P(lead | vote) is the larger of the two extremes, one
clump and independent P-sites (`inside_null`). leads, z, p, q and min_p as above.

Decoys: each ORF shifted by +1 and +2 nt, scored the same way with the ORF's density as background.
A shifted copy is left out where it overlaps the host CDS in the CDS's frame.
"""
import itertools
import logging

import numpy as np
import pandas as pd
from scipy import special, stats

from . import orfs as orfs_mod
from .inspect import CLEAN, MIN_SHARE, two_frames
from .starts import MIN_FRAME
from .tables import write_stats, write_tsv

log = logging.getLogger(__name__)

# score lengths: frame-0 share at least this in every library (B.2)
MIN_FRAME0 = 0.9
FRAME_MODELS = ("length", "codon")   # the first is the default
# the frame model: a codon votes when its best frame is this many times as likely as the second or more. One P-site
# of a clean length (top share CLEAN or more) always votes; one of a two-frame length (second share MIXED = 0.5 of
# the top or more: a ratio of 2 or less) never does, two on the nt of its pair do
RATIO = CLEAN / (1 - CLEAN)
LOG_RATIO = np.log(RATIO)
# the frame model's null inside the host CDS: independent P-sites are exact up to this many P-sites in a codon (3^N
# cases), a normal approximation above
N_EXACT = 8
# the frame model's rows: one per library, length and P-site nt of a codon. inside: one of the codon's nt in the
# host CDS; q: the null share of each nt of the codon; lw: the length's log frame profile log s_bl
MODEL_COLUMNS = ["shift", "orf", "codon", "frame", "n", "lib", "length", "inside", "q0", "q1", "q2", "lw0", "lw1",
                 "lw2"]
COLUMNS = ["codons", "codons_with_reads", "reads", "in_frame_share", "leads", "expected", "z", "p", "min_p"]
# per-ORF sums and their value for an ORF without votes (None: NA)
EMPTY = {"codons_with_reads": 0, "reads": 0, "in_frame": 0, "leads": 0, "expected": 0.0, "z": None, "p": 1.0,
         "min_p": 1.0}


def lead_probability(n, q):
    """P(c0 > max(c1, c2)) for n reads, multinomial over the frames with probabilities q."""
    k0 = np.arange(1, n + 1)
    m = n - k0
    r = q[1] / (q[1] + q[2]) if q[1] + q[2] > 0 else 0.0
    lo, hi = np.maximum(m - k0 + 1, 0), np.minimum(m, k0 - 1)   # c1 in [lo, hi] keeps c0 ahead of both
    ahead = np.where(hi >= lo, stats.binom.cdf(hi, m, r) - stats.binom.cdf(lo - 1, m, r), 0.0)
    return float((stats.binom.pmf(k0, n, q[0]) * ahead).sum())


def upper_tail(p, k):
    """P(X >= k), X the sum of independent Bernoulli(p)."""
    dist = np.ones(1)
    for x in p:
        dist = np.r_[dist * (1 - x), 0.0] + np.r_[0.0, dist * x]
    return min(float(dist[k:].sum()), 1.0)


def score_lengths(frames):
    """Lengths whose frame-0 share is >= MIN_FRAME0 in every library."""
    ok = set.intersection(*(set(f.loc[f["frame0"] >= MIN_FRAME0, "length"]) for f in frames))
    return sorted(int(x) for x in ok)


def model_lengths(frames):
    """The frame model's lengths in one library: inspect's classes clean and two frames, from frames.tsv (MIN_FRAME
    interior P-sites or more and MIN_SHARE of them, then a top share CLEAN or more, or two frames)."""
    n = np.nan_to_num(frames[["frame0", "frame1", "frame2"]].to_numpy()) * frames["reads"].to_numpy()[:, None]
    reads = n.sum(axis=1)
    enough = (reads >= MIN_FRAME) & (reads >= MIN_SHARE * reads.sum())
    clean = n.max(axis=1) >= CLEAN * reads
    return [int(x) for x in frames.loc[enough & (clean | two_frames(n)), "length"]]


def normal_orthant(h, k, rho):
    """P(X >= h, Y >= k) for a standard bivariate normal with correlation rho (Owen's T: no random numbers)."""
    x, y = np.where(h == 0, -1e-300, -h), np.where(k == 0, -1e-300, -k)   # P(X <= x, Y <= y), x and y not 0
    rho = np.clip(rho, -1 + 1e-12, 1 - 1e-12)
    r = np.sqrt(1 - rho ** 2)
    with np.errstate(over="ignore", divide="ignore"):
        t = special.owens_t(x, (y - rho * x) / (x * r)) + special.owens_t(y, (x - rho * y) / (y * r))
    p = 0.5 * (special.ndtr(x) + special.ndtr(y)) - t - 0.5 * (x * y < 0)
    return np.clip(p, 0.0, 1.0)


def inside_null(groups):
    """P(lead | vote) under the null of the frame model's codons inside the host CDS: the larger of two extremes.
    groups: one row per codon (the first 3 index levels) and library x length, sorted by codon, with n (P-sites),
    q0-q2 (the null share of each nt) and lw0-lw2 (the log frame profile).
    One clump: all P-sites on nt k, with their mean share of k. Frame g has the log-likelihood S((k - g) mod 3),
    S = sum n lw, so the clump votes on every nt or on none, and leads on nt argmax S only.
    Independent P-sites: each on nt k with its share; exact for N_EXACT P-sites or fewer, else a normal
    approximation of LL(0) - LL(1) and LL(0) - LL(2). 1/3 if neither extreme can vote."""
    cid, codons = pd.factorize(groups.index.droplevel(list(range(3, groups.index.nlevels))))
    size = len(codons)
    n = groups["n"].to_numpy()
    q = groups[["q0", "q1", "q2"]].to_numpy()
    lw = groups[["lw0", "lw1", "lw2"]].to_numpy()

    def per_codon(x):
        return np.stack([np.bincount(cid, x[:, i], size) for i in range(x.shape[1])], axis=1)

    total = np.bincount(cid, n, size)
    s = per_codon(n[:, None] * lw)
    top = -np.sort(-s, axis=1)
    clump_votes = top[:, 0] - top[:, 1] >= LOG_RATIO
    clump = np.where(clump_votes, per_codon(n[:, None] * q)[np.arange(size), s.argmax(axis=1)] / total, 0.0)

    lead, vote = np.zeros(size), np.zeros(size)
    site = np.repeat(np.arange(len(n)), n.astype(np.int64))           # each P-site's row in groups
    first = np.r_[0, np.cumsum(total.astype(np.int64))[:-1]]          # each codon's first P-site
    for m in range(1, N_EXACT + 1):
        cases = np.array(list(itertools.product(range(3), repeat=m)))  # the nt of each P-site
        todo = np.flatnonzero(total == m)
        for chunk in np.array_split(todo, -(-len(todo) * 3 ** m // 4_000_000)) if len(todo) else []:
            rows = site[first[chunk, None] + np.arange(m)]
            ll, p = np.zeros((len(chunk), len(cases), 3)), np.ones((len(chunk), len(cases)))
            for i in range(m):
                p *= q[rows[:, i]][:, cases[:, i]]
                for g in range(3):
                    ll[:, :, g] += lw[rows[:, i]][:, (cases[:, i] - g) % 3]
            top = -np.sort(-ll, axis=2)
            votes = top[:, :, 0] - top[:, :, 1] >= LOG_RATIO
            vote[chunk] = (p * votes).sum(axis=1)
            lead[chunk] = (p * (votes & (ll.argmax(axis=2) == 0))).sum(axis=1)
    big = total > N_EXACT
    if big.any():
        k = np.arange(3)
        d = np.stack([lw[:, k] - lw[:, (k - 1) % 3], lw[:, k] - lw[:, (k - 2) % 3]], axis=2)  # LL(0) - LL(1), (2)
        mean = (q[:, :, None] * d).sum(axis=1)
        second = (q[:, :, None, None] * d[:, :, :, None] * d[:, :, None, :]).sum(axis=1)
        mu = per_codon(n[:, None] * mean)[big]
        cov = per_codon(n[:, None] * (second - mean[:, :, None] * mean[:, None, :]).reshape(-1, 4))[big]
        v1, v2, c12 = cov[:, 0], cov[:, 3], cov[:, 1]
        regions = [   # frame g leads: (mean, variance) of its two margins U and V, and their covariance
            (mu[:, 0], v1, mu[:, 1], v2, c12),
            (-mu[:, 0], v1, mu[:, 1] - mu[:, 0], v1 + v2 - 2 * c12, v1 - c12),
            (-mu[:, 1], v2, mu[:, 0] - mu[:, 1], v1 + v2 - 2 * c12, v2 - c12)]
        p = []
        for mu_u, v_u, mu_v, v_v, c_uv in regions:
            sd_u, sd_v = np.sqrt(np.maximum(v_u, 1e-12)), np.sqrt(np.maximum(v_v, 1e-12))
            p.append(normal_orthant((LOG_RATIO - mu_u) / sd_u, (LOG_RATIO - mu_v) / sd_v, c_uv / (sd_u * sd_v)))
        lead[big], vote[big] = p[0], p[0] + p[1] + p[2]
    indep = np.where(vote > 1e-9, lead / np.where(vote > 1e-9, vote, 1), 0.0)
    return pd.Series(np.where(clump_votes | (vote > 1e-9), np.maximum(clump, indep), 1 / 3), index=codons)


def model_votes(rows):
    """The frame model's votes per (shift, ORF, codon), from rows of MODEL_COLUMNS: only the codons that vote, with
    their P(lead | vote) under the null (1/3 outside the host CDS)."""
    v = pd.DataFrame(np.concatenate(rows) if rows else np.zeros((0, len(MODEL_COLUMNS))), columns=MODEL_COLUMNS)
    for col in ("shift", "orf", "codon", "frame", "lib", "length"):
        v[col] = v[col].astype(np.int64)
    lw = v[["lw0", "lw1", "lw2"]].to_numpy()
    k = v["frame"].to_numpy()
    for f in range(3):
        v[f"c{f}"] = v["n"] * (k == f)
        v[f"ll{f}"] = v["n"] * lw[np.arange(len(v)), (k - f) % 3]
    key = ["shift", "orf", "codon"]
    g = v.groupby(key)[["c0", "c1", "c2", "ll0", "ll1", "ll2", "inside"]].sum()
    ll = g[["ll0", "ll1", "ll2"]].to_numpy()
    top = -np.sort(-ll, axis=1)
    votes = top[:, 0] - top[:, 1] >= LOG_RATIO
    g = g[votes].assign(lead=ll[votes].argmax(axis=1) == 0, p_lead=1 / 3)
    g["reads"] = g[["c0", "c1", "c2"]].sum(axis=1)
    inside = g.index[g["inside"] > 0]
    if len(inside):
        rows = v[pd.MultiIndex.from_frame(v[key]).isin(inside)]
        groups = rows.groupby(key + ["lib", "length"]).agg(
            n=("n", "sum"), **{c: (c, "first") for c in ("q0", "q1", "q2", "lw0", "lw1", "lw2")})
        g.loc[inside, "p_lead"] = inside_null(groups).reindex(inside).to_numpy()
    return g[["c0", "c1", "c2", "reads", "lead", "p_lead"]]


def read_library(prefix):
    dtype = {"ORF_id": str, "Name": str}
    return (pd.read_csv(f"{prefix}.codons.tsv", sep="\t", dtype=dtype),
            pd.read_csv(f"{prefix}.orfs.tsv", sep="\t", dtype=dtype),
            pd.read_csv(f"{prefix}.frames.tsv", sep="\t"))


def score(libraries, lengths, frame_model="length"):
    """libraries: (codons, orfs, frames) per library, from the same ORF table. lengths: the score lengths (with
    frame_model "length": a limit on the model's lengths, None or empty for no limit). Returns the scores of the ORFs
    (all but the annotated CDSs), those of their decoys, and stats."""
    if frame_model not in FRAME_MODELS:
        raise ValueError(f"frame_model must be one of {FRAME_MODELS}")
    first = libraries[0][1]
    is_orf = first["type"].isin(orfs_mod.ORF_TYPES)
    for _, o, _ in libraries[1:]:
        if not o.loc[o["type"].isin(orfs_mod.ORF_TYPES), ["ORF_id", "Name", "start", "end"]].reset_index(
                drop=True).equals(first.loc[is_orf, ["ORF_id", "Name", "start", "end"]].reset_index(drop=True)):
            raise ValueError("the libraries' orfs.tsv list different ORFs")
    targets = first[is_orf & (first["type"] != "CDS")][["ORF_id", "Name", "type", "start", "end"]].reset_index(drop=True)
    cds = first[first["type"] == "CDS"].set_index("Name")
    s, e = targets["start"].to_numpy(), targets["end"].to_numpy()
    cs = targets["Name"].map(cds["start"]).fillna(-1).to_numpy(np.int64)
    ce = targets["Name"].map(cds["end"]).fillna(-1).to_numpy(np.int64)
    n_codons = (e - s) // 3
    index = pd.Series(np.arange(len(targets)), index=targets["ORF_id"])

    rows = []   # per library, shift and P-site position: (shift, ORF, codon, frame, reads, q0, q1, q2); the frame
    #             model's rows: MODEL_COLUMNS
    in_model = {}     # the frame model's lengths: libraries per length
    for b, (codons, o, frames) in enumerate(libraries):
        density = (o["NumReads"].fillna(0) / o["Length"]).set_axis(o["ORF_id"])
        d_orf = density[targets["ORF_id"]].to_numpy()
        d_cds = targets["Name"].map(cds["ORF_id"]).map(density).fillna(0).to_numpy()
        w = orfs_mod.frame_weights(frames)
        lo = int(frames["length"].iloc[0])
        use = lengths
        if frame_model == "length":
            use = [x for x in model_lengths(frames) if not lengths or x in lengths]
            for x in use:
                in_model[x] = in_model.get(x, 0) + 1
        c = codons[codons["length"].isin(use)]
        n = c[["frame0", "frame1", "frame2"]].to_numpy().ravel()
        t = np.repeat(index[c["ORF_id"]].to_numpy(), 3)[n > 0]
        rel = (3 * np.repeat(c["codon"].to_numpy(), 3) + np.tile(np.arange(3), len(c)))[n > 0]
        length = np.repeat(c["length"].to_numpy(), 3)[n > 0]
        n = n[n > 0]
        for shift in range(3):
            j, f = np.divmod(rel - shift, 3)
            m = (rel >= shift) & (j >= 1) & (j < n_codons[t])
            tm, jm = t[m], j[m]
            pos = (s[tm] + shift + 3 * jm)[:, None] + np.arange(3)
            in_cds = (pos >= cs[tm, None]) & (pos < ce[tm, None])
            expect = d_orf[tm, None] + d_cds[tm, None] * w[length[m, None] - lo, (pos - cs[tm, None]) % 3] * in_cds
            total = expect.sum(axis=1, keepdims=True)
            q = np.where(total > 0, expect / np.where(total > 0, total, 1), 1 / 3)
            row = [np.full(m.sum(), shift), tm, jm, f[m], n[m]]
            if frame_model == "length":
                row += [np.full(m.sum(), b), length[m], in_cds.any(axis=1), q, np.log(w[length[m] - lo])]
            else:
                row += [q]
            rows.append(np.column_stack(row))
    if frame_model == "length":
        per_codon = model_votes(rows)
    else:
        r = pd.DataFrame(np.concatenate(rows) if rows else np.zeros((0, 8)),
                         columns=["shift", "orf", "codon", "frame", "n", "q0", "q1", "q2"])
        for col in ("shift", "orf", "codon", "frame"):
            r[col] = r[col].astype(np.int64)
        for f in range(3):
            r[f"c{f}"] = r["n"] * (r["frame"] == f)
            r[f"q{f}"] *= r["n"]                 # mixed by reads when summed
        per_codon = r.groupby(["shift", "orf", "codon"])[["c0", "c1", "c2", "q0", "q1", "q2"]].sum()
        c = per_codon[["c0", "c1", "c2"]].to_numpy()
        q = per_codon[["q0", "q1", "q2"]].to_numpy()
        reads = c.sum(axis=1)
        per_codon["reads"] = reads
        per_codon["lead"] = c[:, 0] > c[:, 1:].max(axis=1)
        per_codon["p_lead"] = [max(y[0] / x, lead_probability(int(round(x)), y / x)) for x, y in zip(reads, q)]

    def summary(g):
        p = g["p_lead"].to_numpy()
        leads = int(g["lead"].sum())
        var = (p * (1 - p)).sum()
        return pd.Series({"codons_with_reads": len(g), "reads": g["reads"].sum(), "in_frame": g["c0"].sum(),
                          "leads": leads, "expected": p.sum(),
                          "z": (leads - p.sum()) / np.sqrt(var) if var > 0 else np.nan,
                          "p": upper_tail(p, leads), "min_p": p.prod()})

    per_orf = (per_codon.groupby(["shift", "orf"]).apply(summary) if len(per_codon) else
               pd.DataFrame(columns=list(EMPTY), index=pd.MultiIndex.from_tuples([], names=["shift", "orf"])))

    out = []
    for shift in range(3):
        keep = np.ones(len(targets), dtype=bool)
        if shift:   # leave out a shifted copy that overlaps the host CDS in its frame
            keep = ~((cs >= 0) & (s + shift < ce) & (e + shift > cs) & ((s + shift - cs) % 3 == 0))
        tab = targets[keep].assign(start=s[keep] + shift, end=e[keep] + shift, shift=shift, codons=n_codons[keep] - 1)
        got = per_orf.reindex(pd.MultiIndex.from_arrays([np.full(keep.sum(), shift), np.flatnonzero(keep)]))
        got = got.astype(float).fillna({k: v for k, v in EMPTY.items() if v is not None})
        for col, default in EMPTY.items():
            tab[col] = got[col].to_numpy() if default is None else got[col].to_numpy().astype(type(default))
        with np.errstate(invalid="ignore"):
            tab["in_frame_share"] = tab.pop("in_frame") / tab["reads"]
        out.append(tab)
    scores = out[0].drop(columns="shift")[["ORF_id", "Name", "type", "start", "end"] + COLUMNS]
    scores["q"] = stats.false_discovery_control(scores["p"].to_numpy()) if len(scores) else []
    decoys = pd.concat(out[1:], ignore_index=True)[["ORF_id", "Name", "type", "start", "end", "shift"] + COLUMNS]
    st = {"libraries": len(libraries), "frame_lengths": ",".join(map(str, lengths)) if lengths else "NA",
          "orfs_scored": len(scores),
          "decoys_scored": len(decoys), "decoys_left_out_cds_frame": 2 * len(targets) - len(decoys)}
    if frame_model == "length":   # the model's lengths, each with the number of libraries it is in
        st["frame_model"] = frame_model
        st["model_lengths"] = ",".join(f"{x}:{in_model[x]}" for x in sorted(in_model))
    return scores, decoys, st


def run(prefixes, out_prefix, frame_lengths=None, frame_model="length"):
    libraries = [read_library(p) for p in prefixes]
    if frame_lengths is not None:
        lengths = list(range(frame_lengths[0], frame_lengths[1] + 1))
    elif frame_model == "length":   # the model's lengths need no cut
        lengths = None
    else:
        lengths = score_lengths([f for _, _, f in libraries])
        if not lengths:
            raise ValueError(f"no read length has a frame-0 share >= {MIN_FRAME0} in every library; "
                             "choose them with --frame-lengths")
    for _, _, f in libraries:
        if lengths and not set(lengths) <= set(f["length"]):
            raise ValueError(f"score lengths {lengths} are not all in the read length window of `pitstop orfs`")
    log.info("score lengths: %s", lengths if lengths else "those of the frame model")
    scores, decoys, st = score(libraries, lengths, frame_model)
    log.info("%s", st)
    write_tsv(scores, f"{out_prefix}.scores.tsv", na_rep="NA")
    write_tsv(decoys, f"{out_prefix}.decoys.tsv", na_rep="NA")
    write_stats(st, f"{out_prefix}.score_stats.tsv")
    return scores, decoys, st
