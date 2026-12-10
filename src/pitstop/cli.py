import argparse
import logging

from . import __version__, inspect, orfs, repair, score, starts
from .quant import quantify


def read_lengths(spec):
    try:
        lo, hi = (int(x) for x in spec.split("-"))
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected LO-HI, got {spec!r}")
    if lo > hi:
        raise argparse.ArgumentTypeError(f"LO > HI in {spec!r}")
    return lo, hi


def codons(spec):
    out = tuple(c.strip().upper() for c in spec.split(","))
    if not out or any(len(c) != 3 or set(c) - set("ACGT") for c in out):
        raise argparse.ArgumentTypeError(f"expected codons such as ATG,CTG, got {spec!r}")
    return out


def add_shared(sp, outputs):
    sp.add_argument("--bam", required=True, help="transcriptome alignments (reference names = transcript ids)")
    sp.add_argument("--gtf", required=True)
    sp.add_argument("--fasta", required=True, help="genome FASTA of the GTF")
    sp.add_argument("--read-lengths", required=True, type=read_lengths, metavar="LO-HI")
    sp.add_argument("--out-prefix", required=True, help=f"writes <prefix>.{outputs}")
    sp.add_argument("--offsets", help="use this offsets.tsv instead of estimating offsets from the BAM")
    sp.add_argument("--min-offset-support", type=float, default=30,
                    help="reads covering the first nt of a start codon or of a last sense codon (1/n for a read "
                         "with n alignments) needed to give a read length offsets")
    sp.add_argument("--tol", type=float, default=1e-3,
                    help="EM stops when one step moves no expected count by this many reads")
    sp.add_argument("--max-iter", type=int, default=100_000,
                    help="give up after this many EM steps (3 per SQUAREM cycle)")


def main(argv=None):
    p = argparse.ArgumentParser(prog="pitstop")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)
    i = sub.add_parser("inspect", help="read QC of one library: the read lengths and their frames, regions, read ends "
                                       "and complexity; flags, the read lengths to use, and an HTML report")
    i.add_argument("--bam", required=True, help="transcriptome alignments (reference names = transcript ids)")
    i.add_argument("--gtf", required=True)
    i.add_argument("--fasta", required=True, help="genome FASTA of the GTF")
    i.add_argument("--out-prefix", required=True,
                   help="writes <prefix>.inspect.html, .summary.tsv, .lengths.tsv, .anchors.tsv, .ends.tsv, "
                        ".complexity.tsv")
    r = sub.add_parser("repair", help="clip the untemplated 5' nt: a new BAM in which the extra 5' nucleotides that "
                                      "do not match the transcript are soft clips, and a table of the reads it changed")
    r.add_argument("--bam", required=True, help="transcriptome alignments (reference names = transcript ids)")
    r.add_argument("--gtf", required=True)
    r.add_argument("--fasta", required=True, help="genome FASTA of the GTF")
    r.add_argument("--out-prefix", required=True,
                   help="writes <prefix>.bam (and <prefix>.bam.bai if the input is sorted by coordinate), "
                        "<prefix>.repair.tsv")
    q = sub.add_parser("quant", help="P-site offsets and CDS quantification from a transcriptome BAM")
    add_shared(q, "quant.tsv, .offsets.tsv, .ties.tsv, .stats.tsv, .psites.tsv, .qc.tsv")
    q.add_argument("--qc-read-lengths", type=read_lengths, metavar="LO-HI",
                   help="read lengths that get offsets and a qc.tsv region (default: --read-lengths; must contain "
                        "them). Only --read-lengths are counted")
    o = sub.add_parser("orfs", help="reads per ORF in its reading frame (one P-site offset per read length), "
                                    "and outside the ORFs per transcript")
    add_shared(o, "orfs.tsv, .frames.tsv, .codons.tsv, .offsets.tsv, .ties.tsv, .stats.tsv, "
                  ".psites.tsv (every P-site)")
    o.add_argument("--orfs", help="ORF table, TSV with columns ORF_id Name start end (0-based transcript "
                                  "coordinates: start = first nt of the start codon, end = one past the last "
                                  "sense codon). The annotated CDSs are added")
    s = sub.add_parser("score", help="frame evidence per ORF (codon lead), pooled over `pitstop orfs` runs")
    s.add_argument("--orfs-prefix", nargs="+", required=True, metavar="PREFIX",
                   help="out prefixes of `pitstop orfs` runs with the same ORF table; their codons are summed")
    s.add_argument("--out-prefix", required=True, help="writes <prefix>.scores.tsv, .decoys.tsv, .score_stats.tsv")
    s.add_argument("--frame-lengths", type=read_lengths, metavar="LO-HI",
                   help="read lengths that vote (default: those with a frame in the library, clean or two frames; "
                        f"with --frame-model codon: those with a frame-0 share >= {score.MIN_FRAME0} in every library)")
    s.add_argument("--frame-model", choices=score.FRAME_MODELS, default=score.FRAME_MODELS[0],
                   help="length (default): a codon votes from the P-sites of every read length with a frame, each by "
                        "its frame profile, when one frame is 7/3 times as likely as the others or more. codon: a "
                        "codon leads with more P-sites in the ORF's frame than in either other frame")
    t = sub.add_parser("starts", help="start evidence: harringtonine P-sites against matched elongation P-sites, "
                                      "from `pitstop orfs` runs")
    t.add_argument("--libraries", required=True,
                   help="TSV with columns pool, harringtonine, elongation: out prefixes of `pitstop orfs` runs, one "
                        "row per replicate (a harringtonine library and its matched elongation library)")
    t.add_argument("--gtf", required=True)
    t.add_argument("--fasta", required=True, help="genome FASTA of the GTF")
    which = t.add_mutually_exclusive_group(required=True)
    which.add_argument("--orfs", help="ORF table (TSV with columns ORF_id Name start): its starts are tested, and the "
                                      "annotated starts")
    which.add_argument("--scan", action="store_true",
                       help="test every start codon (ATG and its near-cognates) with harringtonine reads, call starts "
                            "and write their ORFs (<prefix>.start_orfs.tsv) and the catalogue: their uORFs and uoORFs "
                            "and the annotated CDSs (<prefix>.catalogue.tsv)")
    t.add_argument("--out-prefix", required=True,
                   help="writes <prefix>.starts.html (the report), .starts.tsv, .lengths.tsv, .profiles.tsv, "
                        ".libraries.tsv, .kernel.tsv, .factors.tsv, .start_codons.tsv, .false_calls.tsv, "
                        ".starts_stats.tsv")
    t.add_argument("--start-lengths", type=read_lengths, metavar="LO-HI",
                   help="read lengths that count (default: those that pass the QC in --length-window: their P-sites "
                        "peak within 2 nt of the annotated starts in every harringtonine library, and have a clear "
                        "frame in every library; see <prefix>.lengths.tsv)")
    t.add_argument("--length-window", type=read_lengths, metavar="LO-HI", default=starts.WINDOW,
                   help="the read lengths the QC chooses the start lengths from (default "
                        f"{starts.WINDOW[0]}-{starts.WINDOW[1]}: an 80S footprint is about 28 nt)")
    t.add_argument("--start-codons", type=codons, metavar="CODON,...",
                   help=f"with --scan: the start codons to test (default {','.join(starts.START_CODONS)}). The "
                        "annotated starts are tested whatever their codon")
    t.add_argument("--fdr", type=float, default=starts.FDR,
                   help="the BH cut: the scan calls the starts with q below it, and starts_stats.tsv counts them")
    t.add_argument("--max-false-share", type=float, default=starts.MAX_FALSE_SHARE,
                   help="drop the calls of each class and bin of expected reads whose false share, estimated from the "
                        f"null windows (<prefix>.false_calls.tsv), is above this (default {starts.MAX_FALSE_SHARE:g}; "
                        "1 keeps every call)")
    a = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    if a.command == "inspect":
        inspect.run(a.bam, a.gtf, a.fasta, a.out_prefix)
    elif a.command == "repair":
        repair.run(a.bam, a.gtf, a.fasta, a.out_prefix)
    elif a.command == "quant":
        quantify(a.bam, a.gtf, a.fasta, a.read_lengths, a.out_prefix, offsets_path=a.offsets,
                 min_support=a.min_offset_support, tol=a.tol, max_iter=a.max_iter, qc_lengths=a.qc_read_lengths)
    elif a.command == "orfs":
        orfs.run(a.bam, a.gtf, a.fasta, a.read_lengths, a.out_prefix, orfs_path=a.orfs, offsets_path=a.offsets,
                 min_support=a.min_offset_support, tol=a.tol, max_iter=a.max_iter)
    elif a.command == "score":
        score.run(a.orfs_prefix, a.out_prefix, frame_lengths=a.frame_lengths, frame_model=a.frame_model)
    else:
        starts.run(a.libraries, a.gtf, a.fasta, a.out_prefix, orfs_path=a.orfs, scan=a.scan,
                   start_lengths=a.start_lengths, start_codons=a.start_codons, fdr=a.fdr, window=a.length_window,
                   max_false_share=a.max_false_share)


if __name__ == "__main__":
    main()
