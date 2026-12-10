# ORF counting and frame scores

`pitstop orfs` and `pitstop score` count reads on ORFs other than the
annotated CDS — upstream ORFs (uORFs), ORFs overlapping the CDS out of frame
(uoORFs), and others — and turn those counts into evidence of translation.
Where `quant` only has to decide *which* CDS a read belongs to, these commands
also have to decide *whether* a read's reading frame agrees with the ORF it
sits on, since a footprint can overlap an ORF's span without ever being made
by a ribosome reading it.

## Background

**uORFs and uoORFs.** An upstream ORF (uORF) starts in a transcript's 5′
UTR; about half of human and mouse transcripts have at least one
([Calvo et al. 2009](#references)). Ribosomes scan the 5′ UTR from the 5′ end
and start at the first suitable start codon, so a ribosome that translates a
uORF reaches the CDS only if it resumes scanning after the uORF's stop and
starts again (reinitiates). Many do not, and uORF translation usually
represses the CDS ([Calvo et al. 2009; Johnstone et al. 2016; Hinnebusch et
al. 2016](#references)). A uORF that ends inside the CDS, out of frame with it
— an upstream overlapping ORF, or **uoORF** — goes further: its ribosomes pass
the CDS start codon, so they cannot start the CDS. ATF4 shows how cells use
this. Ribosomes that leave its short uORF1 normally reinitiate at uORF2, a
uoORF, and miss the ATF4 start; under stress, phosphorylation of eIF2 delays
reinitiation, and ribosomes scan past uORF2's start to reinitiate at the CDS
([Vattem and Wek 2004](#references)). The share of ribosomes on a uORF, against
its CDS, is thus a quantity of interest in its own right, and it can change
between conditions.

**Start codons and other ORFs.** Many uORFs start on a near-cognate codon —
CUG, GUG or UUG — rather than AUG ([Ingolia et al. 2009, 2011](#references)),
so pitstop takes start codons as given and does not check them. Besides
uORFs and uoORFs, a catalogue can hold ORFs on transcripts with no annotated
CDS, ORFs downstream of or inside the CDS, and in-frame N-terminal extensions
of it; pitstop types all of these `other` ([step 1](#1-the-orf-table)).

**Ribo-seq and the reading frame.** Ribosome profiling (Ribo-seq) sequences
the stretch of mRNA, about 30 nt, that each ribosome protects from nuclease:
its footprint ([Ingolia et al. 2009](#references)). A footprint's P-site, found
from its 5′ end and a length-dependent offset
([Method, step 3](method.md#3-p-site-offsets)), is the first nt of the codon
the ribosome is reading, and a translating ribosome moves one codon, 3 nt, at
a time. Thus the P-sites of a translated ORF fall in that ORF's frame, codon
after codon: a 3-nt periodicity, which is the signal that ORF callers test
([Calviello et al. 2016; Erhard et al. 2018; Xiao et al. 2018](#references)).

**Reads in an ORF's span are not enough.** Not every footprint inside a short
ORF comes from a ribosome translating it. Ribosomes that start or pause at one
codon without going on make a peak; an ORF that overlaps a CDS collects the
CDS's footprints, mostly in the CDS's frame; and the 5′ UTR carries a
background of reads with no frame. Only P-sites in the ORF's own frame, over
many of its codons, show that ribosomes elongate through it.

<figure markdown="span">
  ![Three tracks of P-sites per nt on the same ORF: in-frame P-sites codon after codon; one tall peak at the start codon and scattered reads after it; scattered reads with no frame](img/frame_signal.svg)
  <figcaption>P-sites per nt on one ORF (made-up counts). <b>Translated</b>: P-sites on the
  first nt of codon after codon — the ORF's frame. <b>A peak, no elongation</b>: ribosomes
  start or stall on one codon and do not go on in this frame. <b>Background</b>: reads with no
  frame. A count of the reads in the span cannot tell these apart; the frame can.</figcaption>
</figure>

A real case, from libraries of a human cell line: one CUG in the 5′ UTR of a
highly expressed mRNA holds as many P-sites as the mRNA's AUG start codon, so
a span count makes the ORF that starts at this CUG look well translated. But
only 2.9-4.1% of the reads after the CUG are in that ORF's frame — the rest
follow the CDS, which the ORF overlaps — and harringtonine, which holds ribosomes at start
codons ([Ingolia et al. 2011](#references)), raises the AUG peak but not the
CUG's: with it, the AUG has 11-18x the CUG's P-sites, without it about as
many ([A peak is not a uORF](#a-peak-is-not-a-uorf)).

**What pitstop does and does not do.** pitstop does not find ORFs. It takes a
catalogue (`--orfs`) — from an ORF caller such as RiboTaper
([Calviello et al. 2016](#references)), PRICE
([Erhard et al. 2018](#references)), RiboCode ([Xiao et al. 2018](#references)),
ORFquant ([Calviello et al. 2020](#references)) or RiboTIE
([Clauwaert et al. 2025](#references)), or from a scan for start codons — and
for every ORF in it counts the reads with their frame (`orfs`) and scores the
frame evidence, pooled over libraries (`score`). These two commands do not
test where ribosomes start: start sites need Ribo-seq with an initiation
inhibitor, such as harringtonine ([Ingolia et al. 2011](#references)) or
lactimidomycin ([Lee et al. 2012](#references)), and `pitstop starts` tests
them and makes a catalogue from them ([Start sites](starts.md)). A call of
`score` says that ribosomes elongate in the ORF's frame, not that they start
at its start codon.

## At a glance

```mermaid
flowchart TB
    orftab[/"ORF table (--orfs) + annotated CDSs"/] --> types["1 · ORF table: checks and types"]
    gtf[/"GTF + genome FASTA"/] --> types
    types --> comps["2 · Outside components"]
    bam[/"transcriptome BAM"/] --> off["3 · Frame-true P-sites: one offset per length"]
    types --> off
    off --> profile["frame profile per length"]
    profile --> em["4 · EM with a frame term"]
    comps --> em
    em --> orfsout[/"orfs.tsv · frames.tsv · codons.tsv · …"/]
    orfsout --> scorestep["5 · Codon lead score (pitstop score)"]
    scorestep --> scoresout[/"scores.tsv · decoys.tsv"/]
```

| Problem | What pitstop does |
|---|---|
| A footprint's P-site offset depends on its length and phase; snapping every phase onto the CDS (as `quant` does) erases any other reading frame a read might be in. | Uses one offset per read length (the untrimmed phase), so every P-site keeps the frame it was sequenced in ([step 3](#3-frame-true-p-sites-and-the-frame-profile)). |
| A footprint that merely overlaps an ORF's span was not necessarily made by a ribosome translating it. | Counts a codon as evidence only if ribosomes keep landing in that ORF's own reading frame ([step 5](#5-the-codon-lead-score)). |
| ORFs overlap: a uoORF sits over a CDS's start out of frame; several candidates can share a stop. | Splits shared reads by an EM with a frame term: where two ORFs put a read in different frames, as a uoORF and its CDS do, it goes by frame as well as by density ([step 4](#4-em-with-a-frame-term)). ORFs that share a stop share a frame, so their reads go by density alone ([Known limits](#known-limits)). |
| Short ORFs, and ORFs with few reads, cannot tell translated from not. | Reports `min_p`: the best score the ORF's length and read depth could ever reach, next to its actual score ([Reading the results](#reading-the-results)). |
| Some read lengths put a ribosome's P-sites on two neighbouring nt (two frames), so a count splits a translated codon between two frames. | Scores each codon by the likelihood of each frame, from each length's frame profile: the pair counts for one frame ([step 5](#5-the-codon-lead-score)). |
| A host CDS's own off-frame "noise" can look like translation in an ORF that overlaps it. | Where they overlap, the null adds the host CDS's reads, spread over the frames by the frame profile of all CDSs, instead of assuming an even 1/3 ([step 5](#5-the-codon-lead-score)). |

## 1. The ORF table

`--orfs` is the catalogue of ORFs to count; pitstop does not find ORFs
([Background](#background)). It is a TSV with `ORF_id Name start end`, in
the same transcript-coordinate convention as the annotated CDS (`start` =
first nt of the start codon, `end` = one past the last sense codon; the stop
codon is never included). The annotated CDSs are added under
`<transcript>:CDS` unless the table already lists the same span: such a row
is that CDS, so it gets type `CDS` and keeps its own `ORF_id`, and like
every annotated CDS it is not scored.

A row is dropped (and counted in `stats.tsv`) if its transcript is not in the
GTF, its length is not a positive multiple of 3, it runs off the transcript, or
no stop codon follows it. The start codon itself is **not** checked — non-ATG
starts, and starts made by a variant, are kept as given. The stop codon is
read from the genome FASTA, so a stop made by a variant counts as no stop
([Known limits](#known-limits)).

Each ORF's `type` comes from its coordinates against that transcript's
annotated CDS:

<figure markdown="span">
  ![A transcript with a uORF in the 5′ UTR, a uoORF overlapping the CDS out of frame, and an "other" ORF on a transcript with no CDS](img/orf_types.svg)
  <figcaption><b>uORF</b>: ends at or before the CDS start, in any frame. <b>uoORF</b>: starts
  upstream of the CDS and is out of frame with it. <b>other</b>: anything else, including an ORF on
  a transcript with no annotated CDS, or an in-frame N-terminal extension of one. Positions in no
  ORF form the <b>outside components</b> (gray): 5′ UTR, 3′ UTR, or the whole transcript.</figcaption>
</figure>

Rows can share a stop: each longer one is then an in-frame N-terminal
extension of the shorter. These nested ORFs keep their own rows, and the EM
splits the reads they share ([Known limits](#known-limits)).

## 2. Outside components

Every position of a transcript that is in no ORF belongs to exactly one
**outside component**, so every read with a P-site is counted somewhere:
`<transcript>:5UTR` (5′ of the annotated CDS), `<transcript>:3UTR` (3′ of
it, its stop codon included), or `<transcript>:transcript` if it has no
annotated CDS at all. Empty components (no free positions) are left out.
Outside components carry no frame term ([step 4](#4-em-with-a-frame-term)).

They exist because a read can fit the CDS of one transcript and the UTR of
another, or a transcript without a CDS, such as a pseudogene. Without outside
components such a read has only the CDS to go to and counts for it in full.
With them, the CDS and the outside component compete by density, as two CDSs
do in `quant`. In the [worked example](#worked-example), P1 is a transcript
without a CDS that holds 240 nt of U1's CDS, and 2,919 reads fit both:
`quant` gives U1's CDS 6,090 reads, against 5,984 drawn from it; `orfs` gives
it 6,010, and P1 127, against 153. This is also why `orfs`' CDS counts differ a
little from `quant`'s; for CDS counts, use `quant`
([Typical workflow](#typical-workflow)). A 5′ UTR's `NumReads` over its
`Length` is the read density around its transcript's uORFs, e.g. a reference
for them.

Only transcripts of the GTF are counted. Alignments to BAM references that are
not in the GTF are dropped before any other step, so the run is the same as on
a BAM without those references, up to rounding ([Determinism](#determinism)):
a read that also aligns to a GTF transcript
counts there, a read with no other alignment is lost. To leave transcripts out
of a run, leave them out of the GTF. `stats.tsv` counts what was dropped
(`refs_not_in_gtf`, `alignments_dropped_ref_not_in_gtf`,
`reads_dropped_ref_not_in_gtf`).

## 3. Frame-true P-sites and the frame profile

`quant`'s offsets snap every alignment onto a codon of its CDS, by design
([Method, step 3](method.md#3-p-site-offsets)): that is right for counting a
CDS, but it throws away any other reading frame a read might carry. Here each
read length instead gets **one** offset: the *phase-0* offset of `quant`'s
window, i.e. the offset of the untrimmed phase (a multiple of 3, and the
largest phase at almost every length). The P-site is 5′ end + this offset, on
every GTF transcript the read aligns to, UTRs and transcripts without a CDS
included ([step 2](#2-outside-components)). A read length without offsets has
no P-sites, so its reads are not counted, as in `quant`. Nor is an alignment
whose P-site lands past its transcript's end, which a long 3′ soft clip can
cause (`alignments_psite_off_transcript` in `stats.tsv`).

**Where off-frame reads come from.** Footprints of one length do not all start
on the same nucleotide of a codon: trimming leaves a nucleotide more or less
at the 5′ end, and the opposite at the 3′ end (the phases of
[Method, step 3](method.md#offsets-phases-and-the-codon-frame)). With one
offset per length, a CDS footprint trimmed one nucleotide more at the 5′ end
(phase 1) puts its P-site one nucleotide downstream, in frame 1 of the CDS;
one trimmed a nucleotide less (phase 2) puts it one nucleotide upstream, in
frame 2. `quant` gives each phase its own offset and so moves these P-sites
back to frame 0; `orfs` leaves them where they fall. Thus even a CDS,
translated in frame 0 only, has reads in its frames 1 and 2: its frame
bleed. In 6 human libraries, 90-95% of the 27-28 nt reads inside CDSs were
in frame 0, but only 41-81% at the other lengths of 18-30 nt.

<figure markdown="span">
  ![Three 29 nt footprints of ribosomes on one codon, with their 5′ ends on codon nt 0, 1 and 2: quant's offsets 12, 11 and 13 put all three P-sites on nt 0 of the codon; orfs' offset 12 puts them in frames 0, 1 and 2](img/offframe.svg)
  <figcaption>Three 29 nt footprints of ribosomes on one codon, trimmed differently at the 5′ end
  (phases 0, 1, 2). <code>quant</code> gives each phase its own offset (12, 11, 13), so all three
  P-sites land on nt 0 of the codon, in the CDS frame. <code>orfs</code> gives the read length one
  offset, phase 0's (12): the phase-1 footprint puts its P-site in frame 1, the phase-2 footprint
  in frame 2.</figcaption>
</figure>

How often a read length's P-sites, placed this way, land in frame 0/1/2 of a
CDS is that length's **frame profile**, $\pi_l(f)$. It is measured from reads
at least 15 nt inside a CDS at both ends (no start or stop peaks), weighted
1/(number of alignments), over every annotated CDS, and written to
`frames.tsv`: `length offset reads frame0 frame1 frame2`. The EM
([step 4](#4-em-with-a-frame-term)) and the score's null
([step 5](#5-the-codon-lead-score)) use these shares with one pseudo-read per
frame, $\pi_l(f) = (n_f + 1)/(n + 3)$ for $n$ interior reads: no frame then
has probability 0, and a length without interior reads gets 1/3 in each frame,
i.e. no frame information.

Frames in `frames.tsv` are the CDS's. In `codons.tsv` and in the score they
are the ORF's own, counted from its start codon, so frame 0 is the ORF's
reading frame. For a uoORF in frame 1 of its CDS, the CDS's frame-0 reads
are in the uoORF's frame 2.

!!! tip "Reusing offsets"
    As with `quant`, `--offsets <prefix>.offsets.tsv` reuses another run's
    table. Comparisons across libraries should use one shared table, since the
    phase-0 offset of the shorter read lengths can otherwise differ between
    libraries ([Typical workflow](#typical-workflow)).

## 4. EM with a frame term

Reads are assigned to components — ORFs and outside components — by
equivalence class and split by EM, exactly as in `quant`
([Method, steps 5–6](method.md#5-equivalence-classes)), but with a frame term
in the model. For a P-site in ORF $k$'s codons, with $\phi = (\text{P-site} -
\texttt{start}_k) \bmod 3$:

$$
P(\text{read} \mid k) = \frac{3\,\pi_{l}(\phi)}{L_k}, \qquad
P(\text{read} \mid \text{outside component}) = \frac{1}{L}
$$

The factor of 3 gives the frame term a mean of 1 over the three frames,
$\tfrac{1}{3}\sum_f 3\,\pi_l(f) = 1$, so a read length with no frame
information ($\pi_l$ flat at 1/3) reduces to `quant`'s plain $1/L_k$. When
every component a read is compatible with is an ORF that puts it in the same
frame, the frame terms cancel and this is exactly `quant`'s model: nested ORFs
split their shared reads by density alone ([Known limits](#known-limits)).
The term matters where ORFs disagree on frame, e.g. a uoORF sharing reads
with its host CDS, and against outside components, which have no frame
term: there a read in an ORF's frame 0 leans toward the ORF, an off-frame
read toward the outside component. Components that no read's frame or
density tells apart are listed in `ties.tsv`, as in `quant`
([Method, Ties](method.md#ties)).

A numeric example: a read length with $\pi_l = (0.9, 0.07, 0.03)$, and a
uoORF in frame 1 of its CDS, at the same density as the CDS. A read in the
CDS's frame 0 is in the uoORF's frame 2: its weights are $3 \cdot 0.9 = 2.7$
for the CDS and $3 \cdot 0.03 = 0.09$ for the uoORF, so the uoORF gets 3% of
it. A read in the uoORF's frame 0 is in the CDS's frame 1: 2.7 for the uoORF
and 0.21 for the CDS, so the uoORF gets 93%. To take a read in the CDS's
frame 0, the uoORF has to be much denser: at 10 times the CDS's density it
gets 25%.

**Try it.** A uoORF in frame 1 of its CDS, as U4 in the
[worked example](#worked-example) but with round lengths, so the numbers
differ from U4's: its own part upstream of the CDS (90 nt),
the overlap (90 nt) and the CDS's own part (180 nt). Set the two densities,
the frame-0 share $\pi_0$ (the rest split evenly between frames 1 and 2), and
how many reads of the CDS's start peak fall in the uoORF's own part. The EM
sees the reads per region, and the overlap's reads by frame:

<div class="rk-widget" id="em-explorer-frame"><noscript>This interactive example needs JavaScript.</noscript></div>

*Things to try:* with no start-peak reads, the frame term changes nothing:
density alone splits the overlap right. With the defaults (the uoORF not
translated, 40 start-peak reads), density alone gives the uoORF 71 reads;
the frame term returns most of the overlap's reads to the CDS and leaves 49,
the 40 start-peak reads and most of the CDS's frame-1 reads
([Known limits](#known-limits)). Move $\pi_0$ toward 1/3, and the frame term
fades.

## 5. The codon lead score

`pitstop orfs` writes `codons.tsv`: P-sites per codon of every ORF but the
annotated CDSs (the annotated CDSs are assumed translated), by length and
frame. `pitstop score` sums the `codons.tsv` of one or more `orfs` runs — e.g.
replicate libraries — and scores the pool, so per-library scores are calls
with one `--orfs-prefix`. The runs must share one ORF table: if their
`orfs.tsv` list different ORFs, `score` stops with an error.

<figure markdown="span">
  ![Seven codons of an ORF after its start codon, their P-sites split by frame: four lead, two do not, one has no reads](img/codon_lead.svg)
  <figcaption>Every codon but the start codon casts one vote at most. With one read length that has
  a clean frame, a codon votes when one frame holds more of its P-sites than either other frame, and
  it <b>leads</b> when that frame is the ORF's own. A codon with no reads does not vote. A peak is one
  codon, so it is one vote at most, however many reads it holds. Codons are numbered as in
  <code>codons.tsv</code>: codon 0, the start codon, is not shown.</figcaption>
</figure>

- **Why the start codon does not vote.** Ribosomes that initiate make a peak
  at the start codon whether or not they go on to elongate, as at the 5′ UTR
  CUG in the [Background](#background). The codons after it ask only whether
  ribosomes elongate in the ORF's frame.
- **Which lengths vote.** In each library, every read length with a frame
  in its `frames.tsv`, by the classes of `inspect`
  ([Usage, `inspect`](usage.md#read-qc-inspect)): a clean frame (a top-frame
  share of 0.7 or more) or two frames (the second frame has half of the top
  frame or more, the third 0.15 or less), from 100 interior P-sites or more
  and 0.3% of them or more. A length with no frame gives no vote. The
  lengths can differ between libraries: `score_stats.tsv` lists each with the
  number of libraries in which it votes. `--frame-lengths LO-HI` limits them
  to a range.
- **The vote.** Each read length $l$ of library $b$ has its frame profile
  $s_{bl}$: the shares of `frames.tsv`, with one pseudo-read per frame
  ([step 3](#3-frame-true-p-sites-and-the-frame-profile)). Frame $g$ of a
  codon gets the log-likelihood
  $$
  \ell(g) = \sum_{\text{P-sites}} \log s_{bl}\big((k - g) \bmod 3\big),
  $$
  with $k$ the P-site's nt in the codon (0, 1, 2) and $b$, $l$ its library
  and length. The codon votes when its most likely frame is at least 7/3
  times as likely as the second, and it **leads** when that frame is the
  ORF's frame 0. A codon that does not vote is not counted.
- **Why 7/3.** It is 0.7 / 0.3, the cut of a clean frame: one P-site of a
  clean length always votes, for the frame its profile puts it in. A length
  with two frames, e.g. $s = (0.5, 0.45, 0.05)$, puts the P-sites of a
  translated codon on two nt, and one P-site cannot tell its two frames
  apart (0.5 against 0.45): it does not vote. Two P-sites on the two nt of
  the pair make frame 0 nine times as likely as either other
  ($0.5 \cdot 0.45$ against $0.45 \cdot 0.05$ and $0.05 \cdot 0.5$): they vote.
  A count would split them between two frames. With one clean length, the
  vote is a count: the frame with more P-sites, and a tie does not vote.
- **The null outside a CDS.** For a codon that is not translated and not
  in a CDS, the three frames are exchangeable: its P-sites moved by one nt,
  in a circle, are as likely as the P-sites themselves. The move changes the
  most likely frame by one, but not its ratio to the second. So a codon that
  votes leads with probability exactly 1/3, whatever the mix of lengths and
  libraries, and however its reads clump.
- **The null inside a CDS.** Inside the host CDS (one of the codon's 3 nt
  in it), the CDS's frame breaks this symmetry. Each of the codon's 3 nt is
  weighted by its expected reads from the EM: the ORF's own density as a
  frame-less background, plus the CDS's density times $3\,\pi_l(\phi)$,
  with $\phi$ that nt's frame in the CDS — the same frame term the EM uses.
  This gives each P-site null shares $q$ over the 3 nt, per read length and
  library. The lead probability $p_i$, P(lead | vote), is then the larger of
  two extremes. **One clump**: all of the codon's P-sites are on one nt,
  chosen with their mean null share; a clump votes on every nt or on none,
  and leads on one nt only, so $p_i$ is that nt's mean share. **Independent
  P-sites**: each on its own nt; exact for 8 P-sites or fewer, a normal
  approximation above.
- **Why the ORF's own density is the background.** The null is "this ORF is
  not translated": its reads, at the density observed, then come from
  sources with no frame. Thus depth alone does not make a call; only the
  frames do.
- **The null inside a CDS, in numbers.** A uoORF in frame 1 of its CDS, a
  read length with $\pi_l = (0.9, 0.07, 0.03)$, and the uoORF as dense as the
  CDS ($d$). The uoORF's frames 0, 1, 2 are the CDS's frames 1, 2, 0, so they
  get $d(1 + 3 \cdot 0.07) = 1.21d$, $d(1 + 3 \cdot 0.03) = 1.09d$ and
  $d(1 + 3 \cdot 0.9) = 3.7d$: $q = (0.20, 0.18, 0.62)$. A clump of this
  length leads on nt 0 only, so a lead in the uoORF's frame has a null
  probability of 0.20 or more, not 1/3: it is stronger evidence than
  outside the CDS.
- **Why one vote per codon.** A codon's reads do not arrive independently:
  two footprints of a codon share a nucleotide far more often than
  independent draws would. In 6 human libraries, at codons with 2 reads,
  both reads were in one frame in 80% of the 5′ UTR codons and 75% of the
  3′ UTR codons, against 33% for independent reads; reads with one alignment
  clumped as much or more. A null that takes a codon's reads as independent
  is then anti-conservative. One vote per codon, with its lead probability
  given the vote, does not depend on how the reads clump outside a CDS; and
  inside one, the clump is one of the two extremes.
- **The statistic.** With $\text{leads} = \sum_i \mathbb{1}[\text{codon } i
  \text{ leads}]$:
  $$
  z = \frac{\text{leads} - \sum_i p_i}{\sqrt{\sum_i p_i(1 - p_i)}}
  $$
  `p` is the exact Poisson-binomial upper tail of $\text{leads}$ given the
  $p_i$ (not a normal approximation); `q` is Benjamini-Hochberg over the ORFs
  scored. `min_p` is the smallest `p` the ORF could reach if every codon that
  has reads had led — how far its length and depth let it go, regardless of
  what was actually observed. A short ORF, or one with few reads, can have a
  large `min_p` even when every vote it got was a lead.
- **Decoys.** Each ORF shifted by +1 and +2 nt, scored the same way with the
  ORF's own density as background, for null calibration. A shifted copy that
  overlaps the host CDS in the CDS's own frame is left out, since there it
  would read the CDS's translated codons. Every uoORF loses exactly one of its
  two copies this way (the shift that puts it in the CDS's frame), as does an
  out-of-frame ORF inside a CDS; a uORF's copies never do.
- **The count vote.** `--frame-model codon` counts instead: a codon leads
  when more of its P-sites of the score lengths are in the ORF's frame than
  in either other frame, and every codon with reads votes, a tie included.
  The score lengths are those with a frame-0 share of 0.9 or more in every
  library, or `--frame-lengths`; if no length passes in every library,
  `score` stops. Its $p_i$ is the larger of $q_0$ (one clump) and the
  multinomial P(lead) for the codon's reads (independent reads). On the
  same data, the frame model calls more ORFs
  ([Which read lengths](#which-read-lengths)).

**Try it.** One simulated ORF, scored as `score` scores it, with one read
length of frame profile $(\pi_0, (1 - \pi_0)/2, (1 - \pi_0)/2)$. Reads come
in clumps on one nucleotide, so all reads of a clump share a codon and a
frame; a translated ORF puts a clump in its frame 0 with probability
$\pi_0$.
Background reads have no frame. The last codons can lie inside a host CDS,
whose reads follow the CDS's frame. The same settings give the same draw;
*new draw* changes it.

<div class="rk-widget" id="score-explorer"><noscript>This interactive example needs JavaScript.</noscript></div>

*Things to try:* with the defaults (15 voting codons, 20 reads in clumps of
2), about 8 codons get reads and about 7 of them vote, and `p` reaches the
cut in about half the draws, as real windows of that size and depth do
([Power at uORF depth](#power-at-uorf-depth)); *new draw* shows the spread.
Untick *translated*: a third of the votes lead, as the null expects; a codon
whose clumps tie does not vote. Set $\pi_0$ below 0.7: the length has no
frame, and the frame model gives it no vote. Choose the *count vote*: every
codon with reads votes, and a tie is a vote that cannot lead. Set 5 voting
codons: at any depth, `min_p` is at least $3^{-5} = 0.0041$. Put 15 codons
inside a host CDS: its reads fall in the ORF's off-frames, and there the
null expects fewer leads.

## 6. Outputs

Each file is written as `<prefix>.<name>`:

| File | Content |
|---|---|
| `orfs.tsv` | `ORF_id Name type start end start_codon Length NumReads`, one row per ORF and outside component, sorted by `Name`, `start`, `end`. `NA` where no read is compatible. For an outside component, `type` is `5UTR`, `3UTR` or `transcript`, `start`–`end` is its whole region, `Length` counts only its positions in no ORF (the length the EM uses), and `start_codon` is `NA`. |
| `offsets.tsv` | The same table as `quant`'s ([Method, step 3](method.md#3-p-site-offsets)): on the same BAM and read lengths, the two commands give the same offsets, and either one's `--offsets` accepts it. `orfs` uses only each length's phase-0 offset. |
| `frames.tsv` | Per read length: `offset` (the phase-0 offset), `reads`, `frame0 frame1 frame2`. |
| `codons.tsv` | `ORF_id codon length frame0 frame1 frame2`: P-sites per codon, length and frame, for every ORF but the annotated CDSs — `score`'s input. `codon` counts from 0, the start codon, up to and including the stop codon, which the decoys reach into. Frames are relative to the ORF's start, not to the CDS as in `frames.tsv`. Only codons and lengths with P-sites have a row. Each alignment counts 1: a read that aligns to several transcripts counts once on each, not 1/(number of alignments). |
| `ties.tsv`, `stats.tsv` | As for `quant`, but over every ORF and outside component; `ties.tsv` has `ORF_id tie_group` instead of `Name tie_group`. |
| `psites.tsv` | `read Name psite length`, one row per alignment with a P-site — every alignment in the length window on a GTF transcript, not only those assigned to a CDS. |
| `scores.tsv` | One row per scored ORF: `ORF_id Name type start end codons codons_with_reads reads in_frame_share leads expected z p min_p q`. |
| `decoys.tsv` | The same columns plus `shift` (1 or 2 nt), without `q`. `ORF_id`, `Name` and `type` are the original ORF's; `start` and `end` are the shifted copy's. |
| `score_stats.tsv` | `libraries`, `frame_lengths` (the limit of `--frame-lengths`, `NA` without one; with `--frame-model codon`, the score lengths), `orfs_scored`, `decoys_scored`, `decoys_left_out_cds_frame` (the shifted copies left out in the CDS's frame, see [Decoys](#5-the-codon-lead-score)), and with the frame model `frame_model` and `model_lengths`: each read length that votes, with the number of libraries in which it does (`27:6`). |

The columns of `scores.tsv`:

- `codons`: the voting codons, i.e. the ORF's codons without its start codon
  (the stop codon is never part of an ORF).
- `codons_with_reads`: the votes: the voting codons whose P-sites vote
  ([step 5](#5-the-codon-lead-score)). A codon with P-sites that do not vote
  is not counted. With `--frame-model codon`: the voting codons with at
  least one P-site of the score lengths.
- `reads`: the P-sites of the votes, summed over the libraries.
- `in_frame_share`: the share of `reads` in the ORF's frame; `NA` without
  reads.
- `leads`: the votes that lead. `expected`: $\sum_i p_i$, the leads expected
  under the null.
- `z`, `p`, `min_p`: as in [step 5](#5-the-codon-lead-score). An ORF without
  votes has `z` = `NA`, `p` = 1 and `min_p` = 1.
- `q`: Benjamini-Hochberg over every row, ORFs without votes included.

## Reading the results

A cut on `q`, e.g. 0.05, gives the calls. Benjamini-Hochberg turns it into a
**p cut**: the largest `p` among the ORFs with `q` below the q cut. (If no ORF
is called, the p cut that a single call would need is the q cut divided by
`orfs_scored`.) With the p cut, `min_p` sorts every ORF into one of three
groups:

| Group | Rule | Meaning |
|---|---|---|
| called | `q` below the q cut | Ribosomes elongate in the ORF's frame. |
| not called | `p` above the p cut, `min_p` at or below it | The ORF had enough votes to pass, but too few of them led. |
| cannot be called | `min_p` above the p cut | Too few codons with reads: the ORF would not pass even if every one led. |

**"Not called" does not mean "not translated".** Translated codons lead in
nearly every vote: 0.84-0.96 of the votes in CDS windows downsampled to uORF
depth ([Power at uORF depth](#power-at-uorf-depth)). What limits the calls is
how many codons vote. With a median of 3 P-sites in the votes of a uORF,
2,787 of a catalogue of 3,383 uORFs (82%) could not be called in 6
libraries; with a median of 12, in a pool of 15 libraries, 1,932 (57%)
([Calls and depth](#calls-and-depth)). Report all three groups, not "called"
against the rest.

**The best `p` an ORF can reach.** Outside a CDS overlap every vote has
$p_i = 1/3$, so `min_p` is $3^{-k}$ for $k$ codons with reads. An ORF has at
most `codons` votes, one fewer than its codons:

| Codons with reads ($k$) | 3 | 4 | 5 | 6 | 9 |
|---|---:|---:|---:|---:|---:|
| `min_p` | 0.037 | 0.012 | 0.0041 | 0.0014 | 5.1e-5 |

At q < 0.05, the p cut was 0.0023 in the 6 libraries and 0.0076 in the 15: 6
and 5 votes, all leading. An ORF of 5 codons or fewer could not be called in
either, however deep the libraries. Reads clump, so $n$ reads cover fewer than
$n$ codons: in 15-codon CDS windows, 20 reads covered a median of 8 codons
([Power at uORF depth](#power-at-uorf-depth)). Inside a CDS overlap $p_i$ is
not 1/3, and `min_p` is higher or lower.

**A call is about the frame, not the start.** It says that ribosomes elongate
in the ORF's frame over its voting codons, not where they start
([Background](#background)). Two ORFs that share a stop share a frame and the
codons of the shorter one, so the longer one can be called on those codons
alone: the score cannot tell which start ribosomes use.

**`leads` and `in_frame_share`.** `in_frame_share` counts reads; `leads` counts
codons. One peak in the ORF's frame can give a high in-frame share, but it is
one vote. The call uses only the leads; the in-frame share describes the ORF.

**`z` and `p`.** Call and rank by `p` or `q`: `p` is exact. `z` is the lead
excess in standard deviations, a scale to read, and with few votes its normal
tail is far from `p`. An ORF whose 5 votes all lead has `z` = 3.2 (normal tail
0.0008) but `p` = 0.0041.

**Decoys.** `decoys.tsv` checks the null on the data themselves. At the p cut,
the empirical FDR is (decoys with `p` at or below the cut / `decoys_scored`) /
(ORFs with `p` at or below the cut / `orfs_scored`), both totals from
`score_stats.tsv`. Decoys of translated ORFs are not null samples: only one
frame of a codon can lead, a translated ORF takes it, and its shifted copies
seldom lead. Thus the empirical FDR is conservative when many ORFs are
translated, and the decoys of the ORFs not called make the better null set.
A decoy can also read a translated frame that is not in the catalogue. At
q < 0.05: 17 of 7,675 decoys passed the cut in the 6 libraries, 66 of 7,675 in
the 15 (empirical FDR 0.045 and 0.055; [Is the null
calibrated?](#is-the-null-calibrated)).

**Pooling.** `score` sums the libraries before it scores them. A pool gives
more codons with reads, up to the ORF's `codons`, and a translated codon with
more reads leads more often, but no pool gives an ORF more votes than it has
codons. With 15 libraries instead of 6, uORF calls went from 121 to 465
([Calls and depth](#calls-and-depth)).

## Typical workflow

For a comparison of two conditions with several libraries each:

```bash
# one library without --offsets: its offsets.tsv becomes the shared table
pitstop orfs --bam ctrl_1.bam --gtf annotation.gtf --fasta genome.fa \
    --read-lengths 18-30 --orfs candidates.tsv --out-prefix out/ctrl_1
# every other library with the same GTF, ORF table and offsets
for s in ctrl_2 ctrl_3 treat_1 treat_2 treat_3; do
    pitstop orfs --bam $s.bam --gtf annotation.gtf --fasta genome.fa \
        --read-lengths 18-30 --orfs candidates.tsv \
        --offsets out/ctrl_1.offsets.tsv --out-prefix out/$s
done
# one score over every library, both conditions
pitstop score --orfs-prefix out/ctrl_{1,2,3} out/treat_{1,2,3} --out-prefix out/all
```

1. **One GTF, one ORF table and one offsets table for every library.**
   `score` needs the same ORF rows in every run, and the annotated CDSs come
   from the GTF. To leave transcripts out of some libraries only, remove their
   alignments from those libraries' BAMs, not the transcripts from the GTF:
   the other transcripts get the same counts either way, up to rounding
   ([step 2](#2-outside-components), [Determinism](#determinism)), and the
   ORF rows stay the same. The
   phase-0 offset of short read lengths can differ between libraries (from 3
   to 12 nt at 18-24 nt, in 6 libraries of one experiment). Different
   offsets move reads across the ends of short ORFs differently in each
   library: a difference between conditions that is not biological. Take the
   table from one library, e.g. the deepest, as above.
2. **Check each library's `frames.tsv` and `stats.tsv`.** With a shared table,
   `offset` is the same in every library; `frame0 frame1 frame2` show how
   sharp each length's frame is. `score` uses, in each library, the lengths
   with a frame (clean or two frames), so a length can vote in some
   libraries only; `score_stats.tsv` lists them (`model_lengths`).
   `stats.tsv` counts what each step dropped.
3. **Score once, over every library of the comparison, both conditions.**
   The calls then do not depend on the condition labels. Scoring one
   condition and testing its calls between conditions would favour ORFs with
   more reads in that condition. A larger pool also gives more calls
   ([Reading the results](#reading-the-results)).
4. **Counts for the tests.** `NumReads` in each library's `orfs.tsv` are the
   counts for a differential test between conditions, e.g. of a uORF's reads
   relative to its CDS's. They count every read length in `--read-lengths` that
   has an offset, not only the lengths that vote. `scores.tsv` sorts the ORFs into
   called, not called and cannot be called ([Reading the
   results](#reading-the-results)); sum nested ORFs first ([Known
   limits](#known-limits)).
5. **CDS counts.** `orfs.tsv` has the annotated CDSs too, but by design their
   counts differ a little from `quant`'s: outside components and the frame
   term move some reads between a CDS and the components around it. In 6
   human libraries, for CDSs with at least 10 reads, the median
   log2(`orfs` / `quant`) was 0, the 99th percentile of its absolute value
   0.12-0.14, and the totals were 0.2-0.3% lower. For CDS quantification, use
   `quant`.

On 15 human libraries, `orfs` took 20-72 s and at most 2.5 GB per library,
and `score` 13-17 s and 0.6-1.1 GB for 6-15 libraries.

## Known limits

- **Nested ORFs.** ORFs with the same stop (the same `Name` and `end`) are in
  the same frame: each longer one is an in-frame N-terminal extension of the
  shorter. On their shared codons the frame terms cancel
  ([step 4](#4-em-with-a-frame-term)), so the EM splits the shared reads by
  density alone, and often one ORF of the group gets all of them. The score
  can call the longer ORF on the shared codons alone
  ([Reading the results](#reading-the-results)). Sum the counts of a group, or
  report it as one unit. In a real catalogue of 4,292 ORFs from a start scan,
  387 ORFs are in 188 such groups; against a count that gives the shared reads
  to every ORF of a group, the nested uORFs kept 0.54 of their reads, the
  other uORFs 0.93
  ([What each counting rule changes](#what-each-counting-rule-changes)).
- **A CDS start peak spills into an overlapping uoORF.** Reads of the CDS's
  start-codon peak that put their P-site 1-2 nt upstream of the start codon
  land in the uoORF's part upstream of the CDS, where the uoORF is the only
  component. The EM counts them for the uoORF, and the frame term returns only
  some of them ([worked example](#worked-example), U4). The score gives the
  peak one vote, so it does not call such a uoORF, but its count holds part of
  the peak.
- **Inside a CDS, the null is anti-conservative in the far tail.** The null
  uses each read length's frame profile over all CDSs
  ([step 5](#5-the-codon-lead-score)), and CDSs differ in how many of their
  reads fall in their off-frames. This concerns uoORFs and other ORFs inside
  a CDS, at small `p`. On real data, in 10-codon windows in the off-frames
  of CDSs, p ≤ 0.001 came up 3.2-4.5x as often as expected (p ≤ 0.05:
  0.93-1.14x; [Is the null calibrated?](#is-the-null-calibrated)). Part of
  the excess can be translation in the off-frames.
- **uoORFs that stop after the CDS stop.** A uoORF starts upstream of the CDS,
  out of frame, and ends in the CDS or after it
  ([step 1](#1-the-orf-table)). One that ends after the CDS stop contains the
  whole CDS, which is often a sign that the annotated CDS stops too early.
  Find them by their `end` against the `end` of their transcript's CDS row in
  `orfs.tsv`, and check them before a uORF analysis. Of the 909 uoORFs of the
  [real-data ORF table](#the-data), 2 stop after the CDS stop. Both contain a
  short annotated CDS (29 and 86 codons), and both were called in the 15
  libraries.
- **Starts and stops made by a variant.** The start codon is not checked
  ([step 1](#1-the-orf-table)), so an ORF whose start codon comes from a
  variant in the sample is kept. The stop codon is checked against the genome
  FASTA, so an ORF whose stop codon comes from a variant is dropped
  (`orfs_dropped_no_stop` in `stats.tsv`).
- **Short ORFs.** Outside a CDS overlap, an ORF of 5 codons or fewer has at
  most 4 votes, so its `min_p` is at least 0.012: it cannot reach p < 0.01 at
  any depth ([Reading the results](#reading-the-results)).
- **Transcript ends.** A P-site is seen only if its whole footprint lies on
  the transcript, so a transcript's first nt, up to the offset, and its last
  few codons get fewer P-sites than its middle. The EM uses each component's
  full length, so a 5′ UTR, a 3′ UTR or an ORF near a transcript end gets a
  density a little too low.

## Worked example

pitstop's ORF tests (`tests/synth.py`, `make_orf_dataset`) build five
transcripts with CDSs, each carrying ORFs that exercise one design decision:

- **U1**: a 21-codon ATG uORF with its own reads, an untranslated 16-codon ATG
  candidate with none, and an 11-codon CTG ORF with reads on its start codon
  only (a peak, not a translated ORF) — all upstream of U1's CDS.
- **U2** and **U3**: a translated 50-codon uoORF overlapping their CDS's start,
  in frame 1 and frame 2 respectively.
- **U4**: the same arrangement as U2, but the uoORF itself is **not**
  translated — only its host CDS's start-codon peak is.
- **U5**: a translated 80-codon uoORF with a longer run upstream of the CDS.
- **N1**: a 26-codon translated ORF on a transcript with no annotated CDS
  ("other").
- **P1**: a transcript with no CDS that happens to share 240 nt of sequence
  with U1's CDS (pseudogene-like).

<figure markdown="span">
  ![The seven synthetic transcripts to scale: U1 with a translated uORF, an untranslated candidate and a CTG ORF with reads on its start codon, then its CDS; U2-U5 with a uoORF over their CDS start; N1 with an ORF and no CDS; P1, with no CDS, holding 240 nt of U1's CDS](img/orf_dataset.svg)
  <figcaption>The worked example's transcripts, to scale, with the reads drawn from each ORF in the
  counts run. A dashed ORF is not translated. P1 has no CDS; the outlined 240 nt are the same as
  the bracketed part of U1's CDS, so reads there fit both.</figcaption>
</figure>

**Counts** (`pitstop orfs`, truth vs. `NumReads`):

| ORF | type | truth | got |
|---|---|---:|---:|
| U1's uORF | uORF | 396 | 396.0 |
| U1's CTG peak | uORF | 93 | 93.0 |
| U1's untranslated candidate | uORF | — (no reads) | `NA` |
| U1's CDS | CDS | 5,984 | 6,009.6 |
| N1's ORF | other | 297 | 298.0 |

The uoORF/CDS pairs split their shared reads by frame as well as by density:
U2's uoORF and its CDS recover their combined truth within 0.3%, and their
share of it within 2 percentage points; U3's (frame 2) do the same. U4's
untranslated uoORF is not free of reads, though. Its CDS's start-codon peak
holds footprints 1-2 nt long at the 5′ end, which put their P-site 1-2 nt
upstream of the CDS start: in the uoORF's 5′ UTR part, where the uoORF is the
only component. With that density, the EM takes the uoORF for translated and
gives it a share of the overlap as well — 129 reads in all by density alone.
The frame term returns about a quarter of them to the CDS, leaving 99, but not
the rest: the peak reads have nowhere else to go, and the CDS's reads in its
frame 1 are in the uoORF's frame 0. This is a known limit of the model, not a
bug; the score below still does not call U4's uoORF.

**Scores** (`pitstop score`, pooled over one library, with background reads
also landing inside every ORF span — a harder setting than the counts example
above, needed to check that an untranslated candidate does not get a free
pass). The synthetic reads have a weak frame — frame-0 shares of 0.48-0.67 at
28-30 nt — so no length has a frame, and the frame model gives no vote. This
run uses the count vote, `--frame-model codon --frame-lengths 28-30`:

| ORF | type | voting codons | reads | leads | expected | q | called? |
|---|---|---:|---:|---:|---:|---:|---|
| U1's uORF | uORF | 20 | 389 | 19 | 6.7 | 9.4e-8 | yes |
| N1's ORF | other | 25 | 303 | 20 | 8.3 | 9.1e-6 | yes |
| U5's uoORF | uoORF | 79 | 1,145 | 40 | 23.2 | 1.3e-4 | yes |
| U1's untranslated candidate | uORF | 15 | 15 | 0 | 2.7 | 1.0 | no |
| U1's CTG peak | uORF | 10 | 16 | 2 | 2.7 | 1.0 | no |
| U4's uoORF (untranslated) | uoORF | 49 | 616 | 5 | 10.2 | 1.0 | no |
| U2's uoORF | uoORF | 49 | 772 | 17 | 12.9 | 0.19 | no |
| U3's uoORF | uoORF | 49 | 798 | 20 | 14.6 | 0.13 | no |

<figure markdown="span">
  ![Score-length P-sites per codon and frame for U1's uORF, U1's CTG ORF and U4's uoORF: the uORF's frame-0 bars lead in 19 of 20 codons; the CTG ORF has a peak on its start codon and few reads after it; U4's uoORF has the CDS's start peak at codon 19 and, inside the CDS, mostly off-frame bars](img/codon_tracks.svg)
  <figcaption>Score-length P-sites (28-30 nt) per codon of three ORFs of the score run, by frame of
  the ORF. U1's uORF: almost every codon leads. U1's CTG ORF: the peak is on its start codon, which
  does not vote, and the codons after it have 0-2 reads. U4's uoORF: codon 19 holds the CDS's start
  peak, and inside the CDS the CDS's own reads fall in the uoORF's frame 2 and outvote its frame 0.
  Bars are cut at 20 reads; above a cut codon, its reads in frames 0/1/2.</figcaption>
</figure>

U1's uORF, N1's ORF and U5's uoORF are called; the untranslated candidate, the
CTG start-only peak and U4's uoORF are not. U2's and U3's uoORFs are
translated, and their `min_p` (the best `p` their 49 voting codons could reach
if every one led) is tiny — 1e-29 and 1e-26 — but their actual `p` is 0.12 and
0.065 (`q` 0.19 and 0.13): at this depth, with a host CDS that outvotes them, not enough of their
codons actually lead. `min_p` is how pitstop reports that gap between
"could be called" and "was called", instead of leaving it silent.

**Two frames.** The same data with the reads of 28-29 nt in two frames
(0.47-0.49, 0.43-0.45 and 0.08 of their P-sites in frames 0, 1, 2; 30 nt with
no frame), scored with the frame model (the default) and with the count vote
on 28-29 nt:

| ORF | type | votes | leads | expected | q | q, count vote |
|---|---|---:|---:|---:|---:|---:|
| U1's uORF | uORF | 20 | 20 | 6.7 | 2.3e-9 | 0.42 |
| N1's ORF | other | 22 | 20 | 7.3 | 1.2e-7 | 0.74 |
| U5's uoORF | uoORF | 64 | 39 | 22.6 | 6.2e-5 | 0.42 |
| U1's untranslated candidate | uORF | 1 | 0 | 0.3 | 1.0 | 1.0 |
| U1's CTG peak | uORF | 0 | 0 | 0 | 1.0 | 0.42 |
| U4's uoORF (untranslated) | uoORF | 31 | 0 | 7.5 | 1.0 | 1.0 |
| U2's uoORF | uoORF | 40 | 16 | 13.9 | 0.46 | 8.6e-4 |
| U3's uoORF | uoORF | 42 | 14 | 9.3 | 0.12 | 0.95 |

A translated codon's P-sites are now on two nt, so a count splits them
between frames 0 and 1, and frame 0 seldom leads: the count vote calls only
U2's uoORF. The frame model counts each pair for frame 0. It calls U1's
uORF, N1's ORF and U5's uoORF, and none of the untranslated ORFs.

## Validation on real data

What `orfs` and `score` do on real Ribo-seq libraries, as numbers. The data
are not shipped with pitstop; the numbers come from its validation runs.

### The data

- **15 libraries** of a human cell line: five pools of 3 replicates from
  four experiments (one experiment in two conditions), on a transcriptome
  with one transcript per gene (12,519 with a CDS). Read lengths 18-34 nt.
- **6 libraries**: the two conditions of one experiment, 3 replicates each.
  The frame model votes with 19-21 and 26-29 nt (29 nt in 5 of the 6):
  0.79-0.84 of the reads in CDS interiors, against 0.48-0.56 at 27-28 nt. In
  the 15, it votes with 19-30 nt, each length in 2-15 of the libraries:
  0.62-0.89 of the reads ([Which read lengths](#which-read-lengths)).
- **The catalogue**: the start scan of [Start sites](starts.md), on the 15
  harringtonine libraries matched to the 15, at the start lengths 26-29 nt
  (`--start-lengths 26-29`): 4,291 ORFs, 3,383 uORFs and 908
  uoORFs, with start codons ATG 1,722, CTG 1,005, GTG 441, AGG 257, ACG
  217, TTG 198, AAG 173, ATT 111, ATC 93 and ATA 74, and a median length of
  51 nt. Added to it: the ORF that starts at the 5′ UTR CUG of [A peak is not
  a uORF](#a-peak-is-not-a-uorf), a uoORF, so 909 uoORFs in all. 387 of the
  ORFs are in 188 nested groups ([Known limits](#known-limits)).

### Is the null calibrated?

Windows of 10 codons where no catalogue ORF is, scored as an ORF there would
be (6 libraries pooled): in 5′ UTRs, in 3′ UTRs, and in the two off-frames of
CDSs. Observed / expected windows at two `p` cuts (for 5′ UTRs and 3′ UTRs,
the range over the three frames of a window), for the frame model and for
the count vote at 27-28 nt ([step 5](#5-the-codon-lead-score)):

| Windows | Vote | p ≤ 0.05 | p ≤ 0.001 |
|---|---|---:|---:|
| 5′ UTRs | frame model | 282-316 / 112 | 7-8 / 0.1 |
| | count vote | 158-170 / 62-64 | 1-6 / < 0.1 |
| 3′ UTRs | frame model | 346-731 / 212-213 | 15-59 / 0.3 |
| | count vote | 183-457 / 120-123 | 3-37 / 0.1 |
| CDS frame +1 | frame model | 6,037 / 6,517 | 240 / 74 |
| | count vote | 5,294 / 3,991 | 264 / 64 |
| CDS frame +2 | frame model | 8,120 / 7,140 | 373 / 82 |
| | count vote | 9,091 / 8,022 | 291 / 83 |

The frame model has more votes in every set, and so more expected calls.
Outside a CDS its null is exact when the three frames are exchangeable
([step 5](#5-the-codon-lead-score)), and its excess at p ≤ 0.05 is about
that of the count vote (2.7x against 2.6x in 5′ UTRs). 5′ UTRs and 3′ UTRs
are not clean null sets: they hold translated ORFs that are not in the
catalogue, and 3′ UTRs have a frame bias of unknown cause (at codons with 1
read, 0.31 / 0.36 / 0.34 of the reads in the CDS's frames 0 / 1 / 2, against
0.34 / 0.32 / 0.34 in 5′ UTRs). This check cannot tell how much of their
excess is translation. In CDS off-frames, the null uses each length's frame
profile over all CDSs, and CDSs differ ([Known limits](#known-limits)).

The decoys have the same far tail. Of the 5,895 decoys with votes in the 6
libraries, 104 had p ≤ 0.05 (98.7 expected), 32 had p ≤ 0.01 (10.8) and 13
had p ≤ 0.001 (0.7); of the 6,833 in the 15 libraries, 181 (149.6), 77
(18.7) and 23 (1.4). A decoy of a translated ORF seldom leads
([Reading the results](#reading-the-results)). But few ORFs of this
catalogue are called, so most of its decoys fall on the same 5′ UTRs and
CDS off-frames as the null windows, and some read a translated frame that
is not in the catalogue. At the q < 0.05 cut, 17 of 7,675 decoys passed in
the 6 libraries and 66 in the 15: an empirical FDR of 0.045 and 0.055, near
the level of the q cut.

### Power at uORF depth

How many reads does a translated uORF need to be called? Windows of 6-50
codons, each a vote, in the reading frame of annotated CDSs, which are
translated, were cut to 5-320 reads by drawing reads without replacement (so
the clumps stay; each read keeps its library and length), and scored as
uORFs against the p cut of the 6 libraries (0.0023). The share of windows
called:

<figure markdown="span">
  ![Heatmap of the share of CDS windows called, by voting codons (6-50) and reads (5-320): 0 at 5 reads, rising with both; about 0.5 at 15 codons and 20 reads, 0.8 or more from 20 codons and 40 reads](img/power.svg)
</figure>

??? note "The numbers"

    | Voting codons \ reads | 5 | 10 | 20 | 40 | 80 | 160 | 320 |
    |---|---:|---:|---:|---:|---:|---:|---:|
    | 6 | 0 | 0.02 | 0.10 | 0.28 | 0.43 | 0.59 | 0.69 |
    | 10 | 0 | 0.10 | 0.36 | 0.59 | 0.75 | 0.82 | 0.89 |
    | 15 | 0 | 0.20 | 0.48 | 0.78 | 0.90 | 0.96 | 0.99 |
    | 20 | 0 | 0.25 | 0.60 | 0.82 | 0.94 | 0.98 | 1.00 |
    | 30 | 0 | 0.31 | 0.74 | 0.92 | 0.99 | 0.99 | 1.00 |
    | 50 | 0 | 0.41 | 0.80 | 0.96 | 0.99 | 0.99 | 1.00 |

A uORF with 15 voting codons needs about 20 reads to be called half the time;
80% needs about 20 codons and 40 reads, or 15 codons and 80. At every size
and depth, 0.84-0.96 of the votes lead, so the limit is the number of votes:
20 reads give a median of 8 votes in 15 codons, and 6 votes that all lead
are needed.

Applied to the catalogue, a uORF's **power** is the share of CDS windows with
its codons and reads that are called. 2,787 of the 3,383 uORFs cannot be
called at all (`min_p` above the cut), and if every uORF were translated as
CDSs are, 525 calls would be expected; 121 were made. Of the 293 uORFs with
a power of at least 0.8, 92 were called. The 201 others had fewer leading
votes (a median of 0.50 of the votes, against 0.84) and a lower in-frame
share (0.43 against 0.80).

### Calls and depth

The same catalogue, scored on the 6 libraries and on the 15:

| | 6 libraries | 15 libraries |
|---|---:|---:|
| p cut (largest `p` with q < 0.05) | 0.0023 | 0.0076 |
| Votes needed, all leading | 6 | 5 |
| uORFs with no votes (of 3,383) | 770 | 323 |
| P-sites in the votes of a uORF, median | 3 | 12 |
| uORFs that cannot be called | 2,787 | 1,932 |
| uORFs called | 121 | 465 |
| uoORFs called (of 909) | 90 | 202 |
| Decoys at the cut (of 7,675) | 17 | 66 |
| Empirical FDR at the cut | 0.045 | 0.055 |

With 2.5 times the libraries, the score called 3.8 times the uORFs and 2.2
times the uoORFs, and the decoys stayed near the level of the q cut. 202 of
the 211 calls of the 6 libraries were also calls of the 15; the other 9 had
a median `q` of 0.16 there.

### Which read lengths

The frame-0 share per read length (`frames.tsv`), lowest and highest over
the 6 libraries:

| nt | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lowest | 0.59 | 0.75 | 0.85 | 0.73 | 0.66 | 0.65 | 0.62 | 0.47 | 0.71 | 0.90 | 0.91 | 0.64 | 0.44 | 0.38 | 0.38 | 0.33 | 0.35 |
| highest | 0.63 | 0.82 | 0.90 | 0.78 | 0.69 | 0.68 | 0.65 | 0.55 | 0.75 | 0.93 | 0.94 | 0.76 | 0.56 | 0.46 | 0.43 | 0.39 | 0.38 |

27-28 nt hold 56% of the reads in the 15 libraries; the lengths of the
frame model, 81%. On the 15 libraries, the frame model against the same
model limited to 27-28 nt and against the count vote at 27-28 nt:

| Vote | P-sites in the votes of a uORF, median | uORF calls | uoORF calls | Calls lost / new against the frame model | Decoys at the cut |
|---|---:|---:|---:|---:|---:|
| frame model | 12 | 465 | 202 | - | 66 |
| frame model, `--frame-lengths 27-28` | 8 | 427 | 196 | 124 / 80 | 56 |
| count vote, 27-28 nt | 9 | 333 | 160 | 209 / 35 | 40 |

Most of the gain over the count vote comes at the same lengths (333 to 427
uORF calls), where the two votes differ mainly in ties: a codon whose
P-sites tie does not vote, where the count vote gives it a vote that cannot
lead. The other lengths add reads mostly to codons
that already vote (a median of 4 votes per uORF in all three), and change
about a fifth of the calls. The decoys at the cut go up with the calls:
an empirical FDR of 0.055, against 0.045 for the count vote.

### Start evidence is not frame evidence

Every uORF of this catalogue starts at a codon where harringtonine holds more
ribosomes than the elongation libraries predict ([Start sites](starts.md)).
Few of them have a frame that the score accepts, even with the power to be
called (6 libraries):

| uORF power | uORFs | Called |
|---|---:|---:|
| below 0.2 | 2,627 | 2 |
| 0.2-0.5 | 234 | 6 |
| 0.5-0.8 | 229 | 21 |
| 0.8 or more | 293 | 92 (31%) |

If these uORFs were translated as CDSs are, 80% or more of the last row would
be called. The 201 not called have reads, but fewer than half of them in the
uORF's frame (median in-frame share 0.43, against 0.80 in the called). Part
of the gap can be false start calls, which the scan estimates to be more
frequent among deep 5′ UTR starts (26%, 95% interval 7-64%;
[Start sites](starts.md#reading-the-results)). A start call says that
ribosomes start at the codon; a call of `score` says that they elongate in
the ORF's frame over many codons. One does not imply the other
([Background](#background)).

### A peak is not a uORF

The 5′ UTR of a highly expressed mRNA has a CUG, made by a variant of this
cell line, that holds 70-73% of the 5′ UTR's P-sites. In the elongation
libraries, nt 0 of the CUG has as many P-sites as nt 0 of the mRNA's AUG
start codon (520 and 542 in one condition, 52 and 62 in the other). The
start scan does not test it, because the reference genome has CUC there.

- **Counts.** `orfs` counts the peak for the ORF that starts at the CUG: 860
  reads over the 6 libraries, 0.5-1.4% of the CDS's reads per library. A
  count alone makes this ORF look translated.
- **Frame.** Only 2.9% of the P-sites in the ORF's votes are in its frame
  (4.1% in the 15 libraries); the rest follow the CDS, which the ORF
  overlaps. `p` is 0.89 in the 6 libraries and 0.95 in the 15, `q` 1 in
  both: not called.
- **Start.** Harringtonine raises the AUG peak but not the CUG's: with it,
  the AUG has 11-18 times the CUG's P-sites (5,450 against 502, and 843
  against 47). So the CUG peak is not a usual start peak.

### What each counting rule changes

Against a simple **span count**: every alignment of 20-40 nt (soft clips
included), on either strand and with any CIGAR, counts 1 at a P-site 12 nt
from its 5′ end, in any frame; a uoORF counts only upstream of the CDS start,
and a 5′ UTR is counted without the catalogue ORFs. One rule changes per
step, toward `orfs`. Totals over the 6 libraries, relative to the span count:

| Step | uORF | uoORF | CDS | 5′ UTR |
|---|---:|---:|---:|---:|
| Span count | 1 | 1 | 1 | 1 |
| Without antisense alignments | 1 | 1 | 1 | 1 |
| Without the other alignments `orfs` drops ([Method, step 2](method.md#2-reads)) | 1 | 1 | 1 | 1 |
| Footprints of 18-34 nt | 1.017 | 1.016 | 1.023 | 1.026 |
| One offset per read length | 1.016 | 1.037 | 1.023 | 1.055 |
| One count per read: 1 / its alignments | 0.977 | 1.033 | 0.983 | 0.957 |
| uoORFs over their whole span | 0.977 | 6.111 | 0.983 | 0.957 |
| `orfs`: the EM with the frame term | 0.844 | 1.192 | 0.983 | 0.940 |

- **Antisense and other dropped alignments**: these BAMs hold only sense
  alignments without clips, so the two steps change nothing here. With other
  aligners they can; `stats.tsv` counts what `orfs` drops.
- **Footprints of 18-34 nt** add 1.6-2.6%: more reads of 18-19 nt come in
  than reads of 35-40 nt go out.
- **The offsets** changed few counts: of the 1,315 uORFs with at least 10
  reads, none moved by more than 0.5 in log2.
- **One count per read** removed 3.8% of the CDS total and 9.3% of the
  5′ UTR total; the EM step left the CDS total unchanged.
- **uoORFs** got 5.9 times the reads over their whole span; the EM and the
  frame term then left 20% of that to them.
- **uORFs** lost most in the EM step, and the nested ones most of all
  ([Known limits](#known-limits)): in that step, nested uORFs kept 0.54 of
  their reads, the others 0.93.

## Determinism

As for `quant`: no random numbers anywhere, ties go to the smallest tie-break,
and a rerun — of `orfs` or of `score` — gives byte-identical output. Pooling a
library with itself in `score` doubles `reads` and leaves `leads` unchanged. On
real data, a rerun of `orfs` (one library) and of `score` (the 6 libraries) was
byte-identical, and `quant`'s outputs were the same before and after `orfs`
and `score` were added. Time and memory: [Typical workflow](#typical-workflow).

As in `quant`, inputs that should give the same counts but are not the same
files can move counts a little, most of all between near-identical ORFs
or CDSs ([Method, Determinism](method.md#determinism)). On real data:

- Removing some transcripts' alignments from a BAM, which changes the order
  of the other reads, moved counts by 0.032 reads or less.
- Taking the 650 transcripts without reads in the 6 libraries out of the
  GTF moved 1 of 271,320 rows by more than 0.5 reads, by 0.50 reads.
  `p` in the pooled `scores.tsv` moved by 2.2e-6 or less.

Compare such runs with a tolerance, not byte for byte.

## References

- Calviello L, Mukherjee N, Wyler E, Zauber H, Hirsekorn A, Selbach M,
  Landthaler M, Obermayer B, Ohler U (2016). Detecting actively translated open
  reading frames in ribosome profiling data. *Nature Methods* 13(2):165-170.
  [doi:10.1038/nmeth.3688](https://doi.org/10.1038/nmeth.3688)
- Calviello L, Hirsekorn A, Ohler U (2020). Quantification of translation
  uncovers the functions of the alternative transcriptome. *Nature Structural &
  Molecular Biology* 27(8):717-725.
  [doi:10.1038/s41594-020-0450-4](https://doi.org/10.1038/s41594-020-0450-4)
- Calvo SE, Pagliarini DJ, Mootha VK (2009). Upstream open reading frames cause
  widespread reduction of protein expression and are polymorphic among humans.
  *PNAS* 106(18):7507-7512.
  [doi:10.1073/pnas.0810916106](https://doi.org/10.1073/pnas.0810916106)
- Clauwaert J, McVey Z, Gupta R, Yannuzzi I, Basrur V, Nesvizhskii AI,
  Menschaert G, Prensner JR (2025). Deep learning to decode sites of RNA
  translation in normal and cancerous tissues. *Nature Communications*
  16:1275.
  [doi:10.1038/s41467-025-56543-0](https://doi.org/10.1038/s41467-025-56543-0)
- Erhard F, Halenius A, Zimmermann C, L'Hernault A, Kowalewski DJ, Weekes MP,
  Stevanovic S, Zimmer R, Dölken L (2018). Improved Ribo-seq enables
  identification of cryptic translation events. *Nature Methods*
  15(5):363-366. [doi:10.1038/nmeth.4631](https://doi.org/10.1038/nmeth.4631)
- Hinnebusch AG, Ivanov IP, Sonenberg N (2016). Translational control by
  5′-untranslated regions of eukaryotic mRNAs. *Science* 352(6292):1413-1416.
  [doi:10.1126/science.aad9868](https://doi.org/10.1126/science.aad9868)
- Ingolia NT, Ghaemmaghami S, Newman JRS, Weissman JS (2009). Genome-wide
  analysis in vivo of translation with nucleotide resolution using ribosome
  profiling. *Science* 324(5924):218-223.
  [doi:10.1126/science.1168978](https://doi.org/10.1126/science.1168978)
- Ingolia NT, Lareau LF, Weissman JS (2011). Ribosome profiling of mouse
  embryonic stem cells reveals the complexity and dynamics of mammalian
  proteomes. *Cell* 147(4):789-802.
  [doi:10.1016/j.cell.2011.10.002](https://doi.org/10.1016/j.cell.2011.10.002)
- Johnstone TG, Bazzini AA, Giraldez AJ (2016). Upstream ORFs are prevalent
  translational repressors in vertebrates. *EMBO Journal* 35(7):706-723.
  [doi:10.15252/embj.201592759](https://doi.org/10.15252/embj.201592759)
- Lee S, Liu B, Lee S, Huang SX, Shen B, Qian SB (2012). Global mapping of
  translation initiation sites in mammalian cells at single-nucleotide
  resolution. *PNAS* 109(37):E2424-E2432.
  [doi:10.1073/pnas.1207846109](https://doi.org/10.1073/pnas.1207846109)
- Vattem KM, Wek RC (2004). Reinitiation involving upstream ORFs regulates ATF4
  mRNA translation in mammalian cells. *PNAS* 101(31):11269-11274.
  [doi:10.1073/pnas.0400541101](https://doi.org/10.1073/pnas.0400541101)
- Xiao Z, Huang R, Xing X, Chen Y, Deng H, Yang X (2018). De novo annotation and
  characterization of the translatome with ribosome profiling data. *Nucleic
  Acids Research* 46(10):e61.
  [doi:10.1093/nar/gky179](https://doi.org/10.1093/nar/gky179)
