# Public data for validation: can the paper stand without our own reads?

Written 2026-12-31. Searched because the manuscript may be resubmitted with **no
in-house data at all**, which would retire decisions **D4** (deposit the D6331 ONT run)
and **D7** (deposit the Borrelia LOD) by making them unnecessary, and would answer
reviewer item 3 (circularity) from material anyone can download.

It also asks for **range**: every dataset the tool has been scored against so far is a
pathogen panel on a metagenomic library. A reviewer is entitled to ask whether the
model generalises beyond that.

## The binding constraint is probe sequences, not reads

Capture reads are abundant: 866,760 SRA runs carry `Hybrid Selection` as their library
selection, 24,080 of those on metagenomic sources. Probe **sequences** are the scarce
half, which is why **D2** (the TELSeq panel is not public) is flagged in the roadmap as
the largest risk. Every candidate below is graded on that first.

Three grades are used:

| grade | meaning |
|---|---|
| **A** | Probe FASTA published as such. Download and run. |
| **B** | Probe *footprint* published (a BED over a public reference). Sequences recoverable by tiling the footprint; individual probe boundaries are not. |
| **C** | Probes not public. Unusable without author contact, exactly like TELSeq. |

---

## Tier 1 — CATCH / PRJNA431306. Grade A, and it is a near-exact replica of our own design

Metsky, Siddle et al. 2019 (*Nat Biotechnol* 37:160–168, DOI 10.1038/s41587-018-0006-x),
software and probes at `github.com/broadinstitute/catch` (MIT).

**Probes: verified by download, not by reading a data-availability statement.** All 11
designs are in `probe-designs/` under Git LFS; the pointer files are 131–133 bytes, so
`raw.githubusercontent.com` returns the pointer and `media.githubusercontent.com` returns
the object. Fetched and counted on 2026-12-31:

| panel | probes | length | unique seqs | 20 nt adapters |
|---|---:|---:|---:|---|
| `V-All.201606` | 349,998 | 75 | 349,757 | no |
| `V-All.250k.201810` | 249,999 | 75 | 249,934 | no |
| `V-All.350k.201810` | 349,999 | 75 | 349,822 | no |
| `V-All.700k.201810` | 699,999 | 75 | 699,604 | no |
| `V-WAfr.201506` | 89,990 | 140 | 89,886 | **yes** |
| `V-ZC.201602` | 12,342 | 140 | 12,314 | **yes** |
| `V-MM.201603` | 12,438 | 140 | 12,426 | **yes** |
| `V-Flu.6k.201810` | 11,998 | 140 | 11,998 | **yes** |
| `V-Flu.45k.201810` | 89,696 | 140 | 89,634 | **yes** |
| `V-Respiratory.100k.202001` | 99,814 | 75 | 99,806 | no |

> **The adapters are a trap and they are real.** The README says five panels carry 20 nt
> PCR adapters on both ends; confirmed empirically for `V-WAfr`, where two adapter pairs
> account for 24,177 and 20,818 probes each and their reverse complements. The records
> are 140 nt = 20 + **100** + 20. Feeding them to `baitbench` unmodified scores 40 nt of
> adapter that never hybridises to the target, and because `--melting-window 10` takes
> the *least stable* 10 bp window, an adapter end would likely become that window and
> dominate every ΔG in the panel. **Trim 20 nt from each end** of `V-WAfr`, `V-ZC`,
> `V-MM` and both `V-Flu` sets. `V-All` and `V-Respiratory` are clean 75-mers with no
> adapters and need no preprocessing.

**Reads: 135 runs, 45 samples, every sample paired.** Library names encode the design
with no ambiguity — `{SAMPLE}.no_capture`, `{SAMPLE}.capture_with_V-All`,
`.capture_with_V-WAfr`, `.capture_with_V-ZC`, `.capture_with_V-MM`. Parsed from runinfo:

| arms present | samples |
|---|---:|
| `no_capture` + `V-All` + `V-WAfr` | 35 |
| `no_capture` + `V-All` + `V-ZC` | 6 (ZIKV) |
| `no_capture` + `V-All` + `V-MM` | 4 (MuV) |

45 `no_capture` runs (library selection `cDNA`) + 90 captured runs (`Hybrid Selection`),
all Illumina paired-end, MiSeq and HiSeq 2500, 76.0 M spots / 22.2 Gbp / **10.3 GiB**
total. Samples: 8 known-infection viruses (DENV, GBVC, HCV, HIV-1, IAV, LASV, MuV, ZIKV)
across 30 patient and environmental samples, plus 15 uncharacterised pools (5 mosquito,
5 Nigeria plasma, 5 Sierra Leone plasma).

**Why this matters more than its size.** It is [`parameterisation.md`](parameterisation.md) B0b's design,
independently, in public: a measured un-enriched arm as the input, per-sample enrichment
factor as the objective, input and target from different libraries. The reviewer-item-3
argument stops depending on PRJNA1081843 having happened to include a negative control,
and starts resting on a published design that was built to be compared that way. The
preprint's own words, per a fetch of the bioRxiv full text: *"Pre-capture libraries for
all samples were also sequenced to allow for comparison of enrichment by capture."*

### It already contains the capacity contrast

Each sample was captured with **two panels differing up to 28× in complexity**, from the
same library. Reported median enrichment ratios (bioRxiv v1, per-sample values said to be
in Supplementary Table 3 — **these numbers came via a page summariser and are not yet
verified against the published paper**):

| contrast | panel complexity | per-species design density | reported ratio |
|---|---|---|---|
| `V-WAfr` ÷ `V-All` | 3.9× smaller | 2.0× denser | 1.01× (Q1 0.93, Q3 1.34) |
| `V-MM`/`V-ZC` ÷ `V-All` | 28× smaller | 3.1× denser | 2.26× (Q1 1.69, Q3 3.36) |

> **Withdrawn 2026-12-31 as a capacity or panel-size test, after reading the methods.**
> The two panel families are not the same kind of molecule. `V-All` is 75 nt
> biotinylated **ssDNA** (Roche SeqCap EZ array); `V-WAfr`, `V-ZC` and `V-MM` are 100 nt
> biotinylated **ssRNA** (CustomArray oligos → T7 in vitro transcription). Capture with
> one forms DNA:DNA duplexes, with the other RNA:DNA hybrids, which are more stable.
> BaitBench has only SantaLucia DNA:DNA parameters, so it under-predicts the RNA panels
> by construction — and that is the direction the data depart in. Panel size, chemistry,
> probe length and synthesis platform all covary, so **nothing about bait concentration
> or panel size can be inferred from this contrast**, and the paper reports no probe mass
> per reaction, so per-probe concentration cannot even be computed. What the contrast
> *is* good for is the first matched test of RNA:DNA probe chemistry
> ([`rna-dna-thermodynamics.md`](rna-dna-thermodynamics.md)): the same libraries captured
> with DNA and with RNA probes. The **input-load** result from this dataset is
> unaffected, being measured within a single panel.
>
> **Corrected 2026-12-31, after actually running it.** An earlier version of this
> section said the shipped fixed-`[probe]` model predicts 1.00× for both contrasts,
> "because panel size cannot affect occupancy when `[probe]` never depletes". **That is
> wrong, and the error mattered.** Panel size does not enter the model, but probe
> *density per target* does, through `1 - Π(1 - θ)` — and the narrow panels tile their
> own targets far more densely. Run against the deposited genomes at 65 °C, the model
> predicts **1.58× for ZIKV** (`V-ZC` ÷ `V-All`) and **4.01× for MuV** (`V-MM` ÷
> `V-All`), geometric mean 2.52× against a reported median of 2.26×. So the model
> already produces a panel effect of about the right size with no capacity term at all.
> The live question is not "does a panel effect exist" but whether the *residual* after
> conditioning on density still needs bait depletion. See
> `BaitBench_validation/results/predicted_efficiency__t65_f250_seed-extend.tsv`.

**The confound, stated plainly.** Panel complexity and per-target tiling density covary
across these panels, and the 2.26× could be denser tiling rather than less dilute bait.
The first run above says density alone accounts for most of it, which makes separating
the two the whole job rather than a caveat on it. The contrast is usable because the
public FASTAs let probes-per-target be computed *exactly* for every panel and target, so
the analysis can condition on density instead of assuming it away. A pure complexity axis would need the `V-All` 250k/350k/700k ladder —
three sizes over identical targets and input data, which is exactly the experiment, but
no public reads appear to use them.

### It also reports the high-input saturation directly

Per the same fetch, Supplementary Fig. 5 shows *"enrichment using capture was lower when
the starting concentration in the sample was high"*, the highest-viral-content samples
showing lower enrichment with `V-All`. That is the capacity term as an published
observation in someone else's data — worth far more in a paper than our own
re-derivation. **Verify against the published supplement before citing.**

### Bonus: it settles reviewer item 5 for `catch-lite` as well

Phase 4 wants the reimplementations validated. These are the *actual published outputs*
of the tool `catch-lite` reimplements, so the check becomes "does `catch-lite` reproduce
the published panel", not "does it behave plausibly". The design inputs are recoverable
too: 369 input FASTAs at pinned commit `323b639` under `hybseldesign/datasets/data`
(removed from current master; current CATCH takes `download:TAXID` instead, which will
not reproduce a 2016 design because the sequence databases have grown since).

**Cost.** 10.3 GiB download, one panel trim, no new code.

---

## Tier 2 — Human exome, GIAB. Grade B, and this is the range argument

The different domain, and the one a reviewer outside pathogen genomics will recognise.

**Reads, verified on the FTP.** `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/`,
no login, no embargo:

- `data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome/` — Nextera Rapid Capture Expanded
  Exome, HiSeq 2500. Per its README: *"NIST7035 and NIST7086 are 2 vials of NA12878 DNA,
  a library was made from each, each library was sequenced on 2 lanes"* — so two
  biological replicates × two lanes, with BAMs and the target BED shipped alongside.
- `data/NA12878/Nebraska_NA12878_HG001_TruSeq_Exome/` and `data/NA12878/ion_exome/` — two
  further kits on the same sample.
- `data/NA12878/NIST_NA12878_HG001_HiSeq_300x/` — **300× PCR-free WGS of the same
  sample.** This is the un-enriched arm, at a depth no capture experiment's negative
  control will ever match.

So human exome gives the B0b design again — measured input, enrichment as the objective
— with the input arm at 300× and **three capture chemistries** to contrast.

**Probes are grade B.** The shipped
`nexterarapidcapture_expandedexome_targetedregions.bed.gz` holds 201,071 intervals over
62.1 Mb, mean 309 bp: these are gene-named *target* regions, not bait boundaries. Roche
publishes a genuine footprint — its KAPA HyperExome pages state the *"capture targets BED
file shows the capture probe footprint"*, hg38 and hg19, downloadable without login —
and Twist and IDT publish BEDs per panel (IDT quotes 415,115 probes over 34 Mb of target
and 39 Mb of probe space for xGen Exome v2, so its two files differ as needed). None of
these give individual probe sequences.

**What grade B costs you, exactly.** Tiling a footprint at the kit's probe length
recovers probe *space* but not probe *phase*: the real tiling offsets are unknown, so
per-probe ΔG carries a positional error, while aggregate probe density per target is
right. That makes exome a strong test of **Part 3** (within-target coverage, GC) and of
the input-response terms, and a weak test of per-probe placement.

**And the deeper limitation, which is also the opportunity.** Exome baits are synthesised
from the reference, so against a reference-matched sample nearly every duplex is a
perfect match: ΔG varies with GC and length, essentially not with mismatches. Exome
therefore cannot test the mismatch machinery at all — but it isolates the GC and
uniformity behaviour from it, at n ≈ 200,000 targets, against Picard `CollectHsMetrics`
numbers the field already quotes. [`coverage-uniformity-metrics.md`](coverage-uniformity-metrics.md) says a simulated
fold-80 must not ship as an absolute number; this is the dataset that could either
earn that number or confirm the restriction, on the exact statistic Picard defines.

---

## Tier 3 — Phylogenomic UCE capture. Grade A, and it has a divergence axis nothing else has

The complement to exome: where exome has no mismatches, UCE capture is *all* mismatch.

**Probes.** `Tetrapods-UCE-5Kv1` (5,472 baits, 5,060 loci) and `Tetrapods-UCE-2.5Kv1`
(2,560 baits, 2,386 loci) are on figshare as synthesis-ready FASTA; Faircloth et al. 2012
(*Syst Biol*) deposited `all-probes.fasta` (~865 KB) on Dryad (`10.5061/dryad.64dv0tg1`);
`ultraconserved.org` indexes the sets. Taxon-specific sets exist for Hymenoptera,
Hemiptera and Hexacorallia. Hundreds of public SRA studies use them.

**The axis.** Capture recovery falls with phylogenetic distance from the taxa the baits
were designed on, repeatedly and quantitatively: the wasp-based Hymenoptera set
*"captured decreasing numbers of loci with increasing phylogenetic distance"*, dropping
to 341 loci in one highly divergent species; the ant-specific redesign shows *"success
decreasing at increasing phylogenetic distances"*; a hemipteran set reports missing data
correlating with divergence from the design taxa. That is a per-locus mismatch
dose-response spanning tens to hundreds of millions of years — orders of magnitude more
divergence than any viral panel reaches, with the bait sequence known exactly and the
captured genome often assembled.

This is the sharpest available test of the TNN model's core claim, and the one that most
clearly is not a pathogen-panel result.

**Caveats.** Usually no un-enriched arm, so the objective is per-locus recovery rather
than enrichment factor, and locus recovery confounds capture with assembly and with
reference bias. GC's effect on UCE recovery appears **not to have been analysed** in this
literature — baits are GC-filtered at design time (30–70%) and locus GC is reported
(16.7–78.2% in one Coreinae study) but not regressed on recovery. If BaitBench predicts
it, that is a new result rather than a reproduction.

---

## Leads worth an hour, not yet worth a plan

- **`PRJNA1544158` — a 4-decade input titration, grade C for now.** *Giardia duodenalis*
  capture-enrichment, USDA-ARS, 8 runs, library names `WB0.001ng` / `WB0.01ng` /
  `WB0.1ng` / `WB1ng` plus mixtures `WB+Dhall`, `WB+G2M`, `WB+Dhall+G2M`. A 1000× input
  series *and* a mock-composition series in the same project. No publication found, so
  probe availability is unknown; the panel is presumably tiled against public *Giardia*
  references, which would make it grade B. **This is the only public input titration with
  capture I found, so it is worth the email.**
- **Other paired designs.** `no_capture` as a library name appears in 37 further runs
  across `PRJEB65987`, `PRJNA636606`, `PRJNA1029318`, `PRJNA1417931`, `PRJNA1053297` —
  unexamined.
- **Ancient DNA** is where the loss term lives: inputs into the femtogram range, duplicate
  rates that make `--library-molecules` the dominant term. One aDNA study reports the
  on-target:off-target ratio *falling from 62.2 to 21.6 at low endogenous content* — the
  low-input loss, in the opposite direction to CATCH's high-input saturation. Both terms
  are thus visible in published data, in different fields. Probe status unchecked.
- **`PRJEB43765`** — 26 human runs matching "dilution series" + hybrid selection,
  unexamined.

---

## What is *not* out there

**Nobody has published the bait titration.** [`unmodelled-capture-terms.md`](unmodelled-capture-terms.md) recommends
capture at 1×, ¼× and ¹⁄₁₆× bait as the cheapest decisive test of the capacity term, and
the search did not find it. The closest is a plant phylogenomics cost-reduction study
that diluted myBaits 3:1 with water and reported the saving but **not** the enrichment at
each dilution. The recommendation therefore stands as genuinely new work, and the finding
is itself citable: the field dilutes baits to save money without measuring what it costs.

The vendor literature is the nearest thing to an anchor, and it describes the capacity
term without modelling it. The myBaits manual: *"Pooling multiple libraries per
enrichment reaction is not recommended"*; pool only libraries of *"comparable anticipated
bait-genome sequence identity, DNA quality, and starting amount"*; and if the complexity
curve *"has plateaued"*, more library per capture reaction may be needed. Unequal input
across a shared bait pool distorting yield is bait competition, stated as a protocol
warning.

---

## Which dataset answers which claim

| claim | CATCH | GIAB exome | UCE | status if public-only |
|---|---|---|---|---|
| Reviewer item 3: input measured, not assumed | ✅ 45 paired | ✅ 300× WGS arm | ✗ | **answered twice over** |
| Relative capture between loci/organisms | ✅ | ✅ (n≈200k) | ✅ | **answered, 3 domains** |
| Mismatch tolerance / divergent targets | ✅ viral | ✗ perfect-match | ✅✅ deep divergence | **answered** |
| Capacity at high input (Part 1) | ✅ 28× panel contrast + Supp Fig 5 | partial | ✗ | **answered** |
| Loss at low input (Part 2) | ✗ | ✗ | ✗ | **gap** — needs *Giardia* or aDNA |
| Within-target coverage / fold-80 (Part 3) | partial | ✅✅ vs Picard | partial | **answered** |
| LOD titration (D7's figure) | ✗ | ✗ | ✗ | **gap** — the Borrelia series has no public twin |
| Reviewer item 5: `catch-lite` validated | ✅ published panels | — | — | **answered** |

Two gaps remain, and both are the same gap: **no public input titration with public
probes**. `PRJNA1544158` is the one candidate. If its probes are obtainable, the paper
needs none of our reads. If they are not, **D7 flips from "recommend yes" to "required"**
— the Borrelia LOD becomes the only titration in the paper and must be deposited.

## Suggested order

1. **Pull CATCH and reproduce B0b on it.** 10.3 GiB, probes verified, trim the adapters
   where the table says to. If the enrichment prediction holds on 45 public samples with
   nothing fitted, that single result carries reviewer items 2, 3 and 5.
2. **Verify the two Supplementary Table 3 ratios and Supplementary Fig. 5** against the
   published paper, not the preprint summary. Three numbers in this document depend on a
   page summariser and must not reach a manuscript unchecked.
3. **Email the `PRJNA1544158` submitters for the probe set.** One email decides whether
   the titration claims can be public.
4. **GIAB exome for Part 3.** Nextera target BED plus 300× WGS; take fold-80 against
   Picard on the same BAMs.
5. **UCE for the divergence axis**, if the paper wants a third domain. Highest novelty,
   most assembly work, and the only one where a positive GC result would be new.

## Two things to be careful about

**Do not let "public" quietly become "reconstructed".** Tiling a vendor footprint is a
defensible method and an indefensible silence. Every grade-B panel in a manuscript needs
the reconstruction stated in the methods, because a reviewer who has ever ordered a panel
knows the probe sequences are not published and will ask where ours came from. **D2** was
opened for exactly this reason; grade B is the same compromise, applied more honestly.

**Watch for the length covariate before celebrating.** In the `V-WAfr` ÷ `V-All` contrast
the two panels differ in probe length as well as size — 100 nt effective against 75 nt —
and the reported ratio is 1.01×. Whole-duplex ΔG predicts a large difference there;
`--melting-window 10` predicts almost none, because the least-stable 10 bp window barely
moves with length. That makes the contrast a clean, free test of the melting-window
formulation against the whole-duplex alternative that [`parameterisation.md`](parameterisation.md) rejected on
in-house data. It would be an easy result to claim too quickly: check the per-sample
values and whether `V-WAfr`'s greater tiling density offsets a real length effect, rather
than reading 1.01× as confirmation.
