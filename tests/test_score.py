import filecmp
import itertools

import numpy as np
import pandas as pd
import pytest
from scipy import integrate, stats

from pitstop import orfs, score

from synth import make_orf_dataset

WINDOW = (28, 30)


def test_lead_probability_exact():
    rng = np.random.default_rng(0)
    for n in range(1, 7):
        for q in [np.full(3, 1 / 3), rng.dirichlet(np.ones(3)), np.array([0.9, 0.1, 0.0])]:
            brute = sum(np.prod(q[list(fs)]) for fs in itertools.product(range(3), repeat=n)
                        if fs.count(0) > max(fs.count(1), fs.count(2)))
            assert score.lead_probability(n, q) == pytest.approx(brute, abs=1e-12), (n, q)


def test_upper_tail_exact():
    p = np.array([0.1, 0.5, 0.33, 0.9, 0.02])
    for k in range(7):
        brute = sum(np.prod(np.where(x, p, 1 - p)) for x in itertools.product([0, 1], repeat=p.size) if sum(x) >= k)
        assert score.upper_tail(p, k) == pytest.approx(brute, abs=1e-12), k


@pytest.fixture(scope="module")
def scored(tmp_path_factory):
    # background runs under the ORFs too, so the untranslated candidate has reads in random frames
    d = tmp_path_factory.mktemp("scoresynth")
    data = make_orf_dataset(d, background_under_orfs=True)
    orfs.run(str(data["bam"]), str(data["gtf"]), str(data["fasta"]), WINDOW, str(d / "s"), orfs_path=str(data["orfs"]))
    scores, decoys, stats = score.run([str(d / "s")], str(d / "out"), frame_lengths=WINDOW, frame_model="codon")
    return dict(dir=d, scores=scores.set_index("ORF_id"), decoys=decoys, stats=stats)


def test_synthetic_calls(scored):
    # synthetic truth: translated ORFs are called; the untranslated candidate, the CUG with a start peak only
    # and U4 (untranslated, but the CDS start peak spills into it) are not. Over seeds 2-11, the
    # untranslated three had q >= 0.34, U1_uORF and N1_ORF q <= 4.2e-5, U5_uoORF q <= 0.0063. The
    # uoORFs U2 and U3 are not called reliably (q 4e-4-0.88): their 19 5' UTR codons lead ~2/3 of the
    # time (synthetic frame-0 share ~0.6), and in the CDS its reads outvote theirs. U5, with 49 5' UTR
    # codons and twice the reads, is a uoORF the score can call
    q = scored["scores"]["q"]
    for i in ("U1_uORF", "N1_ORF", "U5_uoORF"):
        assert q[i] < 0.05, i
    for i in ("U1_cand", "U1_CUG", "U4_uoORF"):
        assert q[i] > 0.05, i
    assert scored["scores"].at["U1_CUG", "codons"] == 10       # its start codon, the peak, has no vote
    # decoys: translated ORFs' are not called; U2, U4 and U5 (frame 1) lose +2, U3 (frame 2) +1: in the CDS's frame
    d = scored["decoys"]
    assert (d.loc[d["ORF_id"].isin(["U1_uORF", "U2_uoORF", "U3_uoORF", "U5_uoORF", "N1_ORF"]), "p"] > 0.05).all()
    assert set(zip(d["ORF_id"], d["shift"])).isdisjoint({("U2_uoORF", 2), ("U3_uoORF", 1), ("U4_uoORF", 2),
                                                         ("U5_uoORF", 2)})
    assert scored["stats"]["decoys_left_out_cds_frame"] == 4


def test_pooled_and_deterministic(scored):
    d = scored["dir"]
    score.run([str(d / "s")], str(d / "again"), frame_lengths=WINDOW, frame_model="codon")
    for suffix in ("scores.tsv", "decoys.tsv", "score_stats.tsv"):
        assert filecmp.cmp(d / f"out.{suffix}", d / f"again.{suffix}", shallow=False), suffix
    # a library pooled with itself: twice the reads, the same leads
    twice, _, _ = score.run([str(d / "s")] * 2, str(d / "twice"), frame_lengths=WINDOW, frame_model="codon")
    twice = twice.set_index("ORF_id")
    assert (twice["reads"] == 2 * scored["scores"]["reads"]).all()
    assert (twice["leads"] == scored["scores"]["leads"]).all()


def test_one_vote_per_codon():
    # a codon's reads clump on real data, so outside a CDS a codon leads with P = 1/3 however many
    # reads it has: 2 reads in frame 0 do not count as P = 1/9, as independent reads would
    o = pd.DataFrame({"ORF_id": ["T:CDS", "T_u"], "Name": "T", "type": ["CDS", "uORF"], "start": [90, 0],
                      "end": [390, 30], "Length": [300, 30], "NumReads": [1000.0, 20.0]})
    frames = pd.DataFrame({"length": [28], "offset": [12], "reads": [1000.0], "frame0": [0.9], "frame1": [0.05],
                           "frame2": [0.05]})
    codons = pd.DataFrame([(j, 2, 0, 0) for j in range(1, 10)], columns=["codon", "frame0", "frame1", "frame2"]).assign(
        ORF_id="T_u", length=28)
    s, _, _ = score.score([(codons, o, frames)], [28], "codon")
    assert s.at[0, "leads"] == 9 and s.at[0, "expected"] == pytest.approx(3)
    assert s.at[0, "p"] == pytest.approx(3.0 ** -9) and s.at[0, "min_p"] == pytest.approx(3.0 ** -9)


def test_null_follows_host_cds():
    # an untranslated in-frame extension of a CDS: its 100 codons in the CDS lead, as the CDS's
    # reads do. The null mixes in the CDS's frame profile, so it is not called; with a flat 1/3
    # null (no CDS reads) it would be
    o = pd.DataFrame({"ORF_id": ["T:CDS", "T_ext"], "Name": "T", "type": ["CDS", "other"], "start": [90, 30],
                      "end": 390, "Length": [300, 360], "NumReads": [1000.0, 50.0]})
    frames = pd.DataFrame({"length": [28], "offset": [12], "reads": [1000.0], "frame0": [0.9], "frame1": [0.05],
                           "frame2": [0.05]})
    upstream = [(j, *np.eye(3, dtype=int)[j % 3]) for j in range(1, 20)]     # background, one read per codon
    in_cds = [(j, 9, 1, 0) for j in range(20, 120)]
    codons = pd.DataFrame(upstream + in_cds, columns=["codon", "frame0", "frame1", "frame2"]).assign(
        ORF_id="T_ext", length=28)
    with_cds, _, _ = score.score([(codons, o, frames)], [28], "codon")
    assert with_cds.at[0, "leads"] == 106 and with_cds.at[0, "p"] > 0.3
    flat, _, _ = score.score([(codons, o.assign(NumReads=[np.nan, 50.0]), frames)], [28], "codon")
    assert flat.at[0, "p"] < 1e-10


# --- the frame model (frame_model="length")
# 28 and 29 nt in two frames (P-sites in frames 0 and 1 of the ORF), 30 nt without a frame: no length passes MIN_FRAME0
TWO_GROUPS = {28: [(12, .5), (11, .45), (13, .05)], 29: [(12, .5), (11, .45), (13, .05)],
              30: [(12, .4), (11, .3), (13, .3)]}


def frames_table(rows):
    return pd.DataFrame(rows, columns=["length", "reads", "frame0", "frame1", "frame2"]).assign(offset=12)


def test_model_lengths():
    f = frames_table([(26, 1000, .5, .2, .3),      # no frame
                      (27, 1000, .5, .45, .05),    # two frames
                      (28, 1000, .9, .05, .05),    # clean
                      (29, 50, .9, .05, .05)])     # few reads
    assert score.model_lengths(f) == [27, 28]


def test_model_vote():
    # one uORF per case, 5 codons with the same P-sites (length, nt) each. 27 nt has two frames (pair: nt 0 and 1),
    # 28 nt is clean, 26 nt has no frame. T_in: a uoORF whose codons 2-5 are in the host CDS: they vote the same way,
    # with the CDS's frame in the null
    cases = {"clean": [(28, 0)], "two": [(27, 0)], "pair": [(27, 0), (27, 1)], "pair_off": [(27, 1), (27, 2)],
             "none": [(26, 0)], "tie": [(28, 0), (28, 1)], "in": [(27, 0), (27, 1)]}
    ids = [f"T_{k}" for k in cases]
    o = pd.DataFrame({"ORF_id": ["T:CDS"] + ids, "Name": "T", "type": ["CDS"] + ["uORF"] * 6 + ["uoORF"],
                      "start": [300] + [0] * 6 + [292], "end": [600] + [21] * 6 + [313], "Length": [300] + [21] * 7,
                      "NumReads": [1000.0] + [10.0] * 7})
    frames = frames_table([(26, 1000, .5, .2, .3), (27, 1000, .5, .45, .05), (28, 1000, .9, .05, .05)])
    codons = pd.DataFrame([(f"T_{k}", j, length, *np.eye(3, dtype=int)[nt]) for k, reads in cases.items()
                           for j in range(1, 6) for length, nt in reads],
                          columns=["ORF_id", "codon", "length", "frame0", "frame1", "frame2"])
    codons = codons.groupby(["ORF_id", "codon", "length"], as_index=False).sum()
    s, _, st = score.score([(codons, o, frames)], None, "length")
    s = s.set_index("ORF_id")
    votes = {"clean": 5, "two": 0, "pair": 5, "pair_off": 5, "none": 0, "tie": 0, "in": 5}
    leads = {"clean": 5, "two": 0, "pair": 5, "pair_off": 0, "none": 0, "tie": 0, "in": 5}
    for k in cases:
        assert s.at[f"T_{k}", "codons_with_reads"] == votes[k], k
        assert s.at[f"T_{k}", "leads"] == leads[k], k
    assert s.at["T_pair", "expected"] == pytest.approx(5 / 3)
    assert st["frame_model"] == "length" and st["model_lengths"] == "27:1,28:1" and st["frame_lengths"] == "NA"
    # T_in: one clump of the pair cannot vote; independent P-sites vote frame 0 on nt (0, 1), frame 1 on (1, 2), frame 2
    # on (0, 2). Codon 1 is outside the CDS, codon 2 has nt 2 in it, codons 3-5 have nt 0, 1, 2 in CDS frames 1, 2, 0
    w, p = orfs.frame_weights(frames)[1], []
    for j in range(1, 6):
        pos = 292 + 3 * j + np.arange(3)
        q = 10 / 21 + 1000 / 300 * w[(pos - 300) % 3] * (pos >= 300)
        q /= q.sum()
        p.append(q[0] * q[1] / (q[0] * q[1] + q[1] * q[2] + q[0] * q[2]))
    assert p[0] == pytest.approx(1 / 3) and max(p[2:]) < 0.2
    assert s.at["T_in", "expected"] == pytest.approx(sum(p))
    # a limit on the model's lengths
    s, _, st = score.score([(codons, o, frames)], [28], "length")
    assert st["model_lengths"] == "28:1" and s.set_index("ORF_id").at["T_pair", "codons_with_reads"] == 0
    # the count vote: a tie is a vote without a lead
    c, _, st = score.score([(codons, o, frames)], [28], "codon")
    assert c.set_index("ORF_id").at["T_tie", "codons_with_reads"] == 5 and "frame_model" not in st


def test_model_null_exchangeable():
    # an untranslated codon outside a CDS: its P-sites moved by one nt (in a circle) are as likely. The move moves the
    # best frame by one and keeps the ratio to the second, so of the three moves of a P-site set all vote or none,
    # and one leads: P(lead | vote) = 1/3. Every set of 1-4 P-sites of three lengths
    frames = frames_table([(26, 1000, .62, .3, .08), (27, 1000, .5, .45, .05), (28, 1000, .8, .15, .05)])
    logw = np.log(orfs.frame_weights(frames))
    rows, sets = [], 0
    for n in range(1, 5):
        for psites in itertools.product(itertools.product(range(3), range(3)), repeat=n):
            for move in range(3):
                for li, k in psites:
                    rows.append((0, 0, 3 * sets + move, (k + move) % 3, 1, 0, 26 + li, 0, *[1 / 3] * 3, *logw[li]))
            sets += 1
    v = score.model_votes([np.array(rows, dtype=float)])
    of = v.index.get_level_values("codon").to_numpy() // 3
    votes = np.bincount(of, minlength=sets)
    assert set(votes) == {0, 3}
    assert (np.bincount(of, weights=v["lead"].to_numpy(dtype=float), minlength=sets) == votes / 3).all()


def test_normal_orthant():
    for h, k, rho in [(0.3, -0.5, 0.4), (0.0, 1.0, -0.7), (1.2, 1.2, 0.999999), (-2.0, 0.5, -0.95), (0.0, 0.0, 0.0)]:
        brute = integrate.quad(lambda x: stats.norm.pdf(x) * stats.norm.sf((k - rho * x) / np.sqrt(1 - rho ** 2)),
                               h, np.inf)[0]
        assert score.normal_orthant(np.array(h), np.array(k), np.array(rho)) == pytest.approx(brute, abs=1e-9)


def null_groups(codons):
    """inside_null's input: per codon a list of groups (n, q, lw)."""
    rows = [(0, 0, c, 0, j, n, *q, *lw) for c, gs in enumerate(codons) for j, (n, q, lw) in enumerate(gs)]
    return pd.DataFrame(rows, columns=["shift", "orf", "codon", "lib", "length", "n", "q0", "q1", "q2", "lw0", "lw1",
                                       "lw2"]).set_index(["shift", "orf", "codon", "lib", "length"])


def test_inside_null():
    # against every placement of the P-sites: one clump (all on nt k, with the mean share of k) and independent
    # P-sites, the larger of P(lead | vote)
    clean, two = np.log([2.4, 0.36, 0.24]), np.log([1.5, 1.35, 0.15])
    rng = np.random.default_rng(1)
    codons = [[(int(rng.integers(1, 3)), rng.dirichlet(np.ones(3)), [clean, two][int(rng.integers(2))])
               for _ in range(rng.integers(1, 4))] for _ in range(30)]

    def brute(gs):
        out = []
        for psites in ([(q, lw) for n, q, lw in gs for _ in range(n)],                      # independent
                       None):                                                                # one clump
            lead = vote = 0.0
            places = (itertools.product(range(3), repeat=len(psites)) if psites else range(3))
            for x in places:
                if psites:
                    p = np.prod([q[k] for (q, _), k in zip(psites, x)])
                    ll = [sum(lw[(k - g) % 3] for (_, lw), k in zip(psites, x)) for g in range(3)]
                else:
                    p = sum(n * q[x] for n, q, _ in gs) / sum(n for n, _, _ in gs)
                    ll = [sum(n * lw[(x - g) % 3] for n, _, lw in gs) for g in range(3)]
                top = sorted(ll, reverse=True)
                if top[0] - top[1] >= score.LOG_RATIO:
                    vote += p
                    lead += p * (np.argmax(ll) == 0)
            out.append(lead / vote if vote > 1e-9 else -1)
        return max(out) if max(out) >= 0 else 1 / 3

    got = score.inside_null(null_groups(codons)).to_numpy()
    assert got == pytest.approx([brute(gs) for gs in codons], abs=1e-12)
    # exchangeable nt: 1/3, exact and with the normal approximation
    flat = np.full(3, 1 / 3)
    assert score.inside_null(null_groups([[(3, flat, clean), (2, flat, two)],
                                          [(15, flat, clean), (12, flat, two)]])).to_numpy() == pytest.approx(1 / 3)


def test_model_null_follows_host_cds():
    # as test_null_follows_host_cds, with the frame model: the in-frame extension's codons in the CDS lead, as the
    # CDS's P-sites do, and the null expects it
    o = pd.DataFrame({"ORF_id": ["T:CDS", "T_ext"], "Name": "T", "type": ["CDS", "other"], "start": [90, 30],
                      "end": 390, "Length": [300, 360], "NumReads": [1000.0, 50.0]})
    frames = frames_table([(28, 1000, .9, .05, .05)])
    upstream = [(j, *np.eye(3, dtype=int)[j % 3]) for j in range(1, 20)]
    codons = pd.DataFrame(upstream + [(j, 9, 1, 0) for j in range(20, 120)],
                          columns=["codon", "frame0", "frame1", "frame2"]).assign(ORF_id="T_ext", length=28)
    s, _, _ = score.score([(codons, o, frames)], None, "length")
    assert s.at[0, "leads"] == 106 and s.at[0, "p"] > 0.3


def test_synthetic_two_group_lengths(tmp_path):
    # no length passes MIN_FRAME0, and the frame model needs none. It counts the 28-29 nt pairs and calls the
    # translated ORFs outside a CDS; the count vote on the same lengths sees frames 0 and 1 almost tied and gives a far
    # weaker p. In the CDS: U5_uoORF is called, U4_uoORF (untranslated; the CDS start peak spills into it) is not, nor
    # are the uoORFs' decoys. Over seeds 2-11: U1_uORF and N1_ORF q <= 6.7e-6, U5_uoORF q <= 0.0078, U1_cand, U1_CUG
    # q >= 0.44, U4_uoORF q = 1, decoys p >= 0.11 (of uoORFs >= 0.73). U2 and U3 are not called reliably (q 3e-6-1)
    data = make_orf_dataset(tmp_path, background_under_orfs=True, offsets=TWO_GROUPS)
    orfs.run(str(data["bam"]), str(data["gtf"]), str(data["fasta"]), WINDOW, str(tmp_path / "s"),
             orfs_path=str(data["orfs"]))
    lib = score.read_library(str(tmp_path / "s"))
    assert score.score_lengths([lib[2]]) == []
    m, md, st = score.run([str(tmp_path / "s")], str(tmp_path / "m"), frame_model="length")
    c, _, _ = score.score([lib], [28, 29], "codon")
    m, c = m.set_index("ORF_id"), c.set_index("ORF_id")
    assert st["model_lengths"] == "28:1,29:1"
    for i in ("U1_uORF", "N1_ORF"):
        assert m.at[i, "q"] < 0.05 and m.at[i, "p"] < c.at[i, "p"] / 100, i
    assert m.at["U5_uoORF", "q"] < 0.05
    for i in ("U1_cand", "U1_CUG", "U4_uoORF"):
        assert m.at[i, "q"] > 0.05, i
    assert (md.loc[md["ORF_id"].isin(["U1_uORF", "N1_ORF"]) | (md["type"] == "uoORF"), "p"] > 0.05).all()
