# Three unmodelled terms: capacity, low-input loss, within-target shape

Written 2026-12-30, after `parameterisation.md` A5/A6 and the WNV split-library dive
(`MTEC_runs/2026_12_18_ILL/dive_2026_12_30_sim/`). For whoever picks up the modelling
work next, and for planning the bench work that two of the three need.

Everything here is about terms the capture model **does not have**, as distinct from
`parameterisation.md`, which is about whether the terms it does have are correctly
scaled. The two documents reach the same place from opposite directions: no setting of
`f`, `p_ns`, `[probe]` or `--melting-window` can produce these behaviours, because every
one of those is a scalar applied to every placement alike.

## The three

1. **No capacity at high input.** `[probe]` is a fixed constant that never depletes, so
   occupancy cannot fall as target abundance rises. Real dose-response compresses at the
   top of a titration.
2. **No loss at low input.** Both measured series steepen below ~4,000 copies/µL. A
   pre-capture molecule count (`parameterisation.md` C) does *not* produce this: Poisson
   sampling is unbiased, it adds variance, not bias.
3. **No within-target coverage structure.** `--melting-window 10` generates the entire
   simulated profile along a target (CV 0.42; at window 0 it is flat to CV 0.01). Right
   magnitude against a real 0.27–0.41, uncorrelated with the real positions (r ≈ 0).

## New evidence since A6: the *P. knowlesi* series shows the same curve

A6 rested on one experiment. It does not any more. `MTEC_runs/2026_11_12_ILL` is a
7-point *P. knowlesi* LOD series in *An. farauti* TNA, 3 replicates, copies/µL recorded
in `Meta.xlsx` — a different organism, panel, host and chemistry from the WNV pair.
Recomputed here from `mapped/all_tagged.sorted.bam`, restricted to the panel's 51.7 kb
footprint, as Lander–Waterman complexity so sequencing depth is divided out:

| series | per-decade slope, top | middle | bottom | overall | curvature F(1,9) |
|---|---|---|---|---|---|
| WNV / IDT 16 h | 0.62 ± 0.11 | 0.99 ± 0.10 | 1.57 ± 0.07 | 1.05 ± 0.07 | **58.5** |
| WNV / Illumina 16 h | 0.65 ± 0.19 | 0.75 ± 0.16 | 0.92 ± 0.13 | 0.77 ± 0.05 | 1.4 |
| *P. knowlesi* | 0.44 ± 0.09 | 0.56 ± 0.07 | 0.88 ± 0.05 | 0.62 ± 0.07 | **17.3** |

5% critical value is 5.12. Errors are from the three replicates. A model with no capacity
and no loss predicts 1.00 in every cell.

Two corrections to how A6 states this:

- **The Illumina arm's curvature is not significant** once replicate spread is accounted
  for (F = 1.4 on complexity, 5.5 on raw molecules). Its arm is compressed overall —
  slope 0.77 ± 0.05, which excludes 1.00 — but the *curvature* claim in A6's local-slope
  table rests on the IDT arm and on *P. knowlesi*, not on all three.
- **Compression is the robust half, steepening the weaker half.** Every series is
  sub-linear at the top. Only the IDT arm exceeds slope 1.0 at the bottom, and its
  bottom point is 2–3 molecules per replicate, i.e. at the floor.

### Which functional form the existing data can already distinguish

Fitted to the three series, log-space, molecules against copies/µL. `capacity` is
`y = k·c/(1 + c/C)`; `loss` is `y = k·(c − L)`:

| series | linear | capacity | fixed loss | capacity + loss |
|---|---|---|---|---|
| WNV / IDT | 1.76x | 1.72x | 1.47x | **1.02x** |
| WNV / Illumina | 1.84x | **1.20x** | 1.84x | 1.20x |
| *P. knowlesi* | 2.77x | **1.23x** | 2.77x | 1.23x |

**A one-parameter capacity term is most of the fix.** It takes two of the three series
from 1.8–2.8x to ~1.2x, and the loss term adds nothing to either (fitted `L` collapses to
~0). Only the IDT arm wants a loss term, and it is the arm whose bottom point is at the
detection floor, which is exactly where a loss term and a censored observation are
indistinguishable.

**Read these fits as model selection, not calibration.** Four points and up to three
parameters leaves 1–2 degrees of freedom; the fitted `C` (1.2–8.4 × 10⁵ copies/µL) is
in units of a spike concentration whose volume into the library is unknown, so it is not
yet a physical quantity. What the table supports is "add capacity first", nothing more.

---

## Part 1 — Capacity at high input

### Option 1A: finite bait, solved per reference set (recommended)

Make the free probe concentration depend on how much target is competing for it. The
minimal version keeps the existing Langmuir form and replaces `[probe]` with
`[probe]_free`, solved once per run from a mass balance:

```
[probe]_free = [probe]_total − Σ_i (bound_i)
bound_i      = w_i · M_i([probe]_free)        (retention mass, as now)
```

One scalar fixed point, solved by the same bisection `--solve-concentration` already
uses, and `[probe]_total` becomes the new `--probe-concentration`-shaped knob.

**What it buys.** Compression emerges rather than being imposed, and it is automatically
*shared*: a second abundant target depletes the baits for the first, which is the
behaviour a panel-level capacity has to have.

**Limitations, and they are not small:**

- **It breaks composition-independence.** B0b's result — that predicted enrichment is
  retention mass per base divided by one common scalar, so relative predictions are
  completely independent of the input composition — holds *because* `[probe]` is a
  constant. Under 1A, an organism's efficiency depends on what else is in the tube. That
  is physically right and costs us the cleanest answer we have to reviewer item 3
  (circularity): the enrichment prediction would no longer be independent of the input
  weights. **This is the main argument for keeping it behind a flag.**
- `fragments.retention.tsv`'s `efficiency` column stops being a property of the panel and
  becomes a property of panel × sample. Anything that caches or reuses it across runs
  (including `enrichment.py`'s fast path) needs re-reading.
- The fixed point may not be unique or stable when occupancy is near a cliff; needs a
  convergence guard and a warning rather than silent non-convergence.

**Cost.** Moderate. The solver exists, the mass function exists. The work is the fixed
point, the plumbing of `[probe]_free` into `score_placements`, and re-running the gates.

### Option 1B: per-probe capacity

Give each probe a finite number of binding sites rather than pooling bait mass across the
panel. More physical for the "one bait species is exhausted by one abundant target"
case, and it localises the effect to the probes actually competing.

**Limitation:** it predicts almost nothing different from 1A for the datasets we have,
all of which are one dominant target against a non-binding background — and it needs a
per-probe molar amount nobody has measured. **Not recommended first.** Revisit only if a
multi-target run shows one target compressing while another does not.

### Option 1C: an empirical compression exponent

`y ∝ c^α` with `α < 1` from the fitted slope. One parameter, trivial to implement.

**Limitation:** it is a curve fit with no mechanism, it cannot produce sharing between
targets, and `α` is not transferable — it came out 0.62, 0.77 and 1.05 on three series.
**Recommended only as a null model** to measure 1A against, in the same role
`--simulate-mode simple` plays for the thermodynamic model.

### What existing data can settle, with no bench work

- **A free, direct test of *shared* capacity already exists.** `2026_09_09_ILL_WNV` ran
  the same WNV LOD libraries against **two panels** — the full human-arbo panel (`_HA`)
  and the WNV-only panel (`_WNV`), 2 replicates each, both sequenced in the same run. A
  shared-bait-mass model predicts the big panel delivers less WNV capture per copy at
  high input than the small one, converging at low input; a per-probe model (1B) predicts
  no panel effect at all, since the WNV baits are the same baits. **This separates 1A
  from 1B using data already on disk.** Mapped BAMs are in that run's `mapped/`.
- **The same contrast exists in public data, 45 paired samples deep.** CATCH /
  `PRJNA431306` captured each of 45 libraries with **two panels differing up to 28x in
  complexity**, probe FASTA published for all of them, and the paper reports the
  resulting enrichment ratios (1.01x at a 3.9x size difference, 2.26x at 28x).
  **Withdrawn 2026-12-31 as a capacity test.** The two panel families are different
  molecules: `V-All` is 75 nt biotinylated ssDNA from a Roche array, while `V-WAfr`,
  `V-ZC` and `V-MM` are 100 nt biotinylated ssRNA from T7 transcription. Panel size,
  probe chemistry, probe length and synthesis platform all change together, and BaitBench
  scores the RNA probes with DNA:DNA parameters, so it under-predicts them by
  construction. No panel-size or bait-concentration inference survives that. The
  **input-load** result from the same dataset does survive, because it is measured within
  a single panel. Its Supplementary Fig. 5 also reports enrichment falling at high input
  directly. See
  [`public-validation-data.md`](public-validation-data.md) — if the paper is to rest on
  public data, run 1A against that before `2026_09_09_ILL_WNV`. **The in-house
  `2026_09_09_ILL_WNV` contrast is now the more valuable of the two for 1A**, precisely
  because the `_HA` and `_WNV` panels share their WNV baits -- same molecules, same
  chemistry, same length -- which is the clean comparison PRJNA431306 turns out not to
  offer.
- **A second protocol pair at a second set of input levels.** `MTEC_probes/WN_LOD`
  holds an `HB`-vs-`ILL` contrast over a 6-point series, with per-sample host input mass
  in `Sample_info.tsv` — so total competing nucleic acid is known, which is the
  denominator a capacity term needs.
- **An independent input quantification for the August WNV series.** Sheet 2 of
  `MTEC_runs/2026_08_10_ONT_WNV/Working Sheet WNV LOD 06Aug2026.xlsx` carries per-well
  qPCR Cq values (and `-1` for no amplification). Cq is a measured input proxy that does
  not depend on the nominal dilution factor, which is the main weakness of every
  titration here.
- Fit 1A against all three series jointly and check whether one `C` serves, once
  expressed per unit host mass. If it does not, capacity is not a constant of the
  chemistry either, and that is worth knowing before the bench work is designed.

### What needs new bench work

Pinning `C` as a physical quantity — molecules of bait, not copies/µL of spike — needs
the input volume and ideally an absolute input count. That is
[`wet-lab-to-pin-the-scale.md`](wet-lab-to-pin-the-scale.md) Experiments 1 and 4, both
already planned. **Capacity does not need new bench work to be *built* or to be shown to
improve the fit; it needs it to be *calibrated*.**

One genuinely new and cheap request: a **bait titration**. Same library, same input,
capture at 1x, 1/4x and 1/16x bait mass. If capacity is real, the low-bait cells
compress at lower target input. This is the single most direct test of 1A and it is one
capture's worth of bench time. It does not appear in the existing experiment list.

> **Confirmed new, 2026-12-31.** A literature search found no published bait titration
> measuring enrichment per dilution. The nearest is a plant phylogenomics cost study that
> diluted myBaits 3:1 with water and reported the saving but not the efficiency at each
> dilution. The field dilutes baits to save money without measuring what it costs, which
> makes this experiment a contribution rather than a confirmation. See
> [`public-validation-data.md`](public-validation-data.md).

---

## Part 2 — Loss at low input

### What the data actually supports

Weaker than Part 1, and the honest summary is: one arm of one experiment, at its floor.
The *P. knowlesi* series steepens at the bottom too (0.88 against 0.44 at the top), but
0.88 is still **sub**-linear — consistent with capacity relaxing, not with an extra loss.
Before building anything here, note that `2026_11_12_ILL`'s own README reads its
`PK4→PK3` step of 18.9x as approach-to-LOD; on the complexity axis used above that step
is 0.88 per decade, i.e. the apparent steepening is partly a read-count artifact that
dividing out depth removes.

### Option 2A: a fixed molecule loss per reaction

`m_effective = max(m − L, 0)`, with `L` molecules lost per reaction regardless of input.
Negligible at 4E5, dominant at 4E2.

**Limitation:** mechanism unstated. Adsorption to plasticware, carryover at the wash, or
a fixed fraction of the elution left in the tube would all look like this, and they would
behave differently under dilution of the *library* rather than the *target*.

### Option 2B: Poisson molecule counts (`parameterisation.md` C)

Replace continuous weights with copy numbers so dropout and jackpotting emerge.

**Limitation, and it is the reason this is listed second:** **it does not produce the
observed bias.** Poisson sampling is mean-preserving. It widens the replicate spread at
the bottom — which the data does show, SD(log10) 0.10–0.66 — and it makes zero-detection
possible, but the *central* slope stays at 1.00. Build it for the variance and the
dropout, not as a fix for the steepening.

### Option 2C: an efficiency floor

Make `f` depend on input, falling below some threshold.

**Not recommended.** It is `--capture-fraction` with a hidden input dependence, and A2/A5
established that this scalar is not identifiable from read data in the first place. It
would be a second unidentifiable parameter stacked on the first.

### Recommendation

**Build 2B for its real purpose (variance and dropout) and leave 2A unbuilt until an
uncaptured arm exists.** With no measurement of what went into the capture, a loss term
is fitted to the same points it is then validated on, and at the bottom of a titration
those points are 2–3 molecules.

### What needs new bench work

The decisive measurement is the **no-hybridization third arm** —
[`wet-lab-to-pin-the-scale.md`](wet-lab-to-pin-the-scale.md) Experiment 3, which the WNV
2x2 can still deliver because the 1-hour cells are hybridized but unsequenced
(`MTEC_runs/2026_12_22_ILL` holds the sample sheet; its `fastq.zip` is two empty
directories). With an input arm, the low-end deviation can be assigned to capture or to
the prep. Without it, 2A is unfalsifiable.

**Confirmed while writing this: no uncaptured library exists anywhere in `MTEC_runs`.**
`ONT_unc` in the August run is an unclassified-barcode bin, not an uncaptured library;
every `NTC`/`Negative` is a no-template control, not a no-capture control.

---

## Part 3 — Within-target coverage shape

### What is established

Real per-base profiles along WNV are reproducible (median r 0.84 within the Illumina arm,
0.68 within IDT, 0.61 across arms, 200 bp bins, ends trimmed) and **shared across two
capture chemistries** — so whatever makes them is upstream of capture. Every simulated
variant correlates at r ≈ 0, and the shipped `--melting-window 10` is the sole source of
the simulated unevenness.

### Option 3A: do not model it; fix the claim (recommended, and it is most of the value)

Label simulated coverage as capture-only and comparative. Concretely:
`coverage-uniformity-metrics.md` ships metric 1 (static tiling uniformity) and frames
metric 2 (simulated fold-80) as a panel-versus-panel ranking, never as a Picard
prediction. **No modelling, no bench work, and it prevents the specific wrong conclusion
a user would otherwise reach.**

### Option 3B: find the real driver on existing data first

Before adding any term, test whether the shape is a property of RNA targets. Everything
needed is on disk:

- **`2026_11_12_ILL/coverage/`** — mosdepth bedgraphs for all 7 *P. knowlesi* levels, a
  **DNA** target, with a 51.7 kb panel footprint and 3 replicates. If a DNA target shows
  no reproducible within-target shape, RT is implicated and BaitBench is off the hook for
  DNA panels.
- **`borrelia_LOD/real/coverage/`** — mosdepth output over 8 loci, DNA, 11 conditions.
- **The *P. knowlesi* mitochondrion is the best-conditioned case we have**: 49 probes
  end-to-end over one small DNA target, ~350x yield variation, already analysed in
  `2026_11_12_ILL/mito_analysis/`. There, **probe GC predicts per-probe yield at r =
  +0.54**, surviving adjustment for identity. On WNV, GC gave r = −0.14 — but WNV spans
  only 47–59% GC while those baits span 20–45%. **The two results are not in conflict;
  they say the GC effect is real and WNV has no GC range to see it in.** That makes
  "BaitBench's ΔG already carries GC" testable on a target where GC varies.

**This is the highest-value next step in Part 3 and it is a day of analysis, not a
capture.**

### Option 3C: a positional/structural capture term

Only worth designing once 3B says what the driver is. Candidates, in the order the
evidence would have to arrive: RNA secondary structure at the fragmentation or RT step;
a 5′/3′ positional bias from RT processivity; local GC on a target where GC varies.

**Limitation:** the first two are not capture at all. They belong in fragment generation,
not in `p_retain`, and BaitBench currently has no fragmentation-bias hook. Adding one is
a larger change than anything else in this document.

### Option 3D: retune or remove `--melting-window`

Tempting, and wrong. The window is calibrated on *between-locus* capture (Borrelia
per-locus efficiencies; the D6331 enrichment sweep), where 10 bp is a sharp optimum —
15 bp is already 40% worse on shape. Its within-target behaviour being uninformative is
not evidence against it on the axis it was fitted for. **Do not change it on the strength
of the WNV coverage result.** If anything, the right move is to document that its
within-target output is not a prediction, which is 3A.

---

## Summary: existing data vs new bench work

**Can be done now, no bench time:**

| work | data | answers |
|---|---|---|
| Panel-size contrast, HA vs WNV panel | `2026_09_09_ILL_WNV/mapped/` | shared capacity (1A) vs per-probe (1B) |
| Joint capacity fit across three series | WNV pair, *P. knowlesi*, per-host-mass | whether one `C` serves |
| Cq as an independent input axis | Aug worksheet sheet 2 | removes reliance on nominal dilution |
| DNA-target within-target coverage | `2026_11_12_ILL/coverage/`, `borrelia_LOD/real/coverage/` | is the shape RNA-specific? |
| *P. knowlesi* mito GC re-test | `2026_11_12_ILL/mito_analysis/` | does ΔG already carry GC where GC varies? |
| Implement 1A behind a flag; 1C as its null | — | does capacity improve the gates? |
| Implement 2B for variance and dropout | — | replicate spread at the low end |
| Ship 3A (relabel uniformity claims) | — | prevents a wrong user conclusion |

**Needs new bench work:**

| experiment | status | unlocks |
|---|---|---|
| No-hybridization third arm | planned, Expt 3; 1-hour cells unsequenced and available | the loss term (2A) — unfalsifiable without it |
| Bait titration (1x / ¼x / ¹⁄₁₆x bait) | **new; not in the current list** | the most direct test of capacity (1A) |
| Dual spike-in at known copy number | planned, Expt 1 | absolute `C`, and `f`/`p_ns` separately |
| Absolute input by dPCR across a titration | planned, Expt 4 | efficiency vs input, measured |

## Suggested order

1. **3A** — relabel the uniformity claims. Costs nothing and stops a wrong number
   shipping.
2. **The panel-size contrast and the DNA-target coverage check.** Both are existing-data
   analyses that change what gets built, and both are cheap.
3. **1A behind a flag, with 1C as the null**, scored on all three titrations. Keep it off
   by default until the composition-independence consequence is thought through.
4. **2B**, for variance and dropout, described as such.
5. **The bait titration**, if someone is running a capture anyway.
6. **2A** only after an uncaptured arm exists.

## Two things not to do

- **Do not fit `f` or `p_ns` to any of this.** Three independent datasets say only their
  ratio is identifiable from read data, and A6 says the ratio is not even constant within
  a protocol. A capacity term is the first thing in the model that could make an absolute
  scale identifiable from a titration's *shape*, which is a reason to build it — not a
  reason to refit the scalars first.
- **Do not present capacity as settled physics on four points per series.** The fits
  above select a functional form. They do not calibrate it, and the compression they
  describe could still be partly prep rather than capture until the input arm exists.
