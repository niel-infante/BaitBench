# Wet-lab experiments to pin the capture model's absolute scale

Written 2026-12-21, for whoever runs the bench work. Assumes familiarity with
hybridisation capture but not with the simulator.

## The problem in one paragraph

BaitBench predicts *which* organisms a probe panel enriches, and by how much relative
to each other, very well. On the Borrelia LOD dilution series it tracks the real
titration at r(log10) = +0.9993 across a 27,000-fold change in input. On the D6331 mock
community it predicts the per-organism enrichment factor at Spearman rho 0.77–0.93.
What it does **not** get right is the absolute level: predictions sit a roughly constant
**1.3–2x** above reality. We have eliminated five candidate explanations by
measurement, and the remaining one is not something more computation can fix — it is a
quantity nobody measured at the bench.

## Why more sequencing will not fix it

The model retains each DNA fragment with probability

    p_retain  ≈  p_ns  +  f × p_bound

where

- **`f`** is **specific capture efficiency** — of the fragments that a probe actually
  binds, the fraction that survives the wash and makes it into the final library.
- **`p_ns`** is **non-specific carryover** — the probability that a fragment no probe
  binds ends up in the library anyway, because washing is imperfect.
- `p_bound` is computed from the probe/target thermodynamics and is not at issue here.

Everything we currently measure from sequencing is **compositional**: per-organism read
fractions, and ratios of those fractions between the enriched and non-enriched arms.
Multiply both `f` and `p_ns` by any constant *k* and every composition and every
enrichment factor is unchanged — only the total **yield** changes, and yield has never
been measured.

So sequencing data constrains the **ratio** `f / p_ns` and says nothing about the
**scale**. Fitting harder against more read data cannot resolve it; there is a
one-parameter family of models that fit the existing data equally well. We confirmed
this empirically: sweeping the efficiency parameter across a 10-fold range changed the
bias term while leaving Spearman rho identical to four decimal places.

**What is needed is one absolute measurement**, tying simulated output to a physical
quantity rather than to another read fraction.

---

## Experiment 1 — Dual spike-in at known copy number

**The highest-value experiment. If only one gets done, do this one.**

### What to do

Add two synthetic DNA constructs to the library before hybridisation, each quantified
to known copy number (digital PCR preferred over qPCR, since it gives absolute counts
without a standard curve):

- **Spike T (targeted)** — a sequence the panel has a perfect-match probe against.
  A probe can be added to the panel for this purpose, or an existing target region
  synthesised as a construct distinguishable from the genomic copy.
- **Spike U (untargeted)** — a sequence with no homology to any probe in the panel and
  absent from every organism in the sample. Similar length and GC to Spike T, so the
  only difference is whether a probe binds it.

Both go in at a known number of molecules. Sequence as normal and count reads mapping
to each.

### What it provides

This measures `f` and `p_ns` **separately and directly**, which is exactly the
degeneracy above:

    f     ≈  (reads from Spike T / molecules of Spike T in)  ÷  (overall recovery)
    p_ns  ≈  (reads from Spike U / molecules of Spike U in)  ÷  (overall recovery)

Spike U is the cleanest measurement of carryover that exists — carryover is currently
set to a default of 0.001 that nobody has ever checked against an experiment.

### Possible outcomes

| outcome | interpretation | what changes |
|---|---|---|
| `f` ≈ 0.7 and `p_ns` ≈ 1e-3 | the current defaults are right | the offset is **not** parameterisation; it is model physics, and we look at the capture law again |
| `p_ns` markedly **below** 1e-3 | the model lets too much background through | explains over-prediction of untargeted organisms; recalibrate and the offset should shrink or vanish |
| `p_ns` markedly **above** 1e-3 | background dominates more than modelled | the enrichment ceiling is lower than we think; affects how LOD claims are stated |
| `f` much below 0.7 | capture is less efficient than assumed | the ratio shifts; may require the scale *and* the ratio to move together |
| Spike T recovery varies with input amount | capture efficiency is **not** abundance-independent | this would be the most interesting result, and the most disruptive: the model assumes separability of efficiency and abundance, which the Borrelia per-locus data supports |

### Caveats

- The spikes must be quantified accurately; dPCR beats qPCR here. A 2x error in spike
  quantification produces exactly the 2x ambiguity we are trying to remove.
- Spike U must genuinely have no probe homology. Check it computationally against the
  panel first (`baitbench xreact` will do this) rather than assuming.
- Add the spikes **before** hybridisation and after library prep, so they experience the
  capture step and nothing else.

---

## Experiment 2 — Library yield by mass balance

**The cheapest experiment, and it may already be done.**

### What to do

Quantify total DNA (Qubit, or TapeStation for a size-aware measure) at two points:

1. the prepared library immediately **before** hybridisation
2. the eluted, captured library immediately **after** the final wash, **before any
   post-capture PCR**

Yield is the ratio. The pre-amplification requirement is the part that matters: once
PCR has run, the mass reflects cycle number, not capture.

### What it provides

Total yield is precisely the scalar the model cannot constrain. The simulator already
computes and reports a predicted yield for every run (`fragments.model_stats.tsv`), and
it has never once been compared to a measured value.

### Possible outcomes

| outcome | interpretation |
|---|---|
| measured yield ≈ predicted | the scale is right; the 1.3–2x offset is shape error, not scale, and we stop looking at parameterisation |
| measured yield ≈ 2x predicted | the model under-retains overall; one global rescale likely removes most of the offset |
| measured yield ≪ predicted | the model is far too permissive; `f` and `p_ns` both need to come down |

### Caveats

- Post-capture mass is small and near the bottom of Qubit's range. A size-aware method
  or dPCR on a known locus is more reliable.
- **Check the existing records first.** Post-capture quantification is often performed
  routinely for QC and simply not recorded in a form that reached us. If those numbers
  exist for the Borrelia LOD or D6331 runs, this experiment is already done and costs
  nothing but a lookup.

---

## Experiment 3 — Split-library matched pair

**Partly done, and it changed the question. Read this before planning the rest.**

### What has already happened

`MTEC_runs/2026_12_18_ILL` and `2026_12_21_ILL` are one WNV library prep split in two and
captured with two different vendors' hyb/wash reagents (IDT and Illumina), 16 h both, on
a 4-point dilution series. So the split was done — but **both halves were captured**.
Neither went to sequencing without hybridization.

That still bought something. Because the input is identical by construction, the unknown
input composition cancels in the ratio between the arms, and the ratio is exactly the
ratio of `f / p_ns` between the two protocols. It is:

| spike (copies/µL) | Illumina / IDT |
|---|---|
| 400,000 | 0.37 |
| 40,000 | 1.00 |
| 4,000 | 2.20 |
| 400 | 4.49 |

`∝ copies^-0.36`, r² = 0.994. **The relative efficiency of two protocols is not a
constant — it moves 12-fold over three decades of input, and the two chemistries cross
near 40,000 copies/µL.** IDT is better at high input, Illumina at low input.

Working through in `MTEC_runs/2026_12_18_ILL/dive_2026_12_30_sim/`;
`improvements/parameterisation.md` A6 for what it means for the model.

### What to do next

Repeat the split with **three** arms rather than two, on one library:

1. captured with protocol A
2. captured with protocol B
3. **no hybridization at all — straight to sequencing**

Arm 3 is the one that was missing. It measures the input composition directly instead of
leaving it as the fitted scalar, which converts every enrichment number from a ratio into
an absolute.

The prep behind this was already split **four** ways — {IDT, Illumina} × {16 h, 1 h},
identical library Qubit per well in all four blocks — and **the 1-hour cells are
hybridized but not yet sequenced**. A fifth, unhybridized aliquot of that same library,
sequenced alongside them, costs one lane and makes the existing 16-hour data
retrospectively interpretable, because the input arm applies to every cell. This only
works if library remains; if not, the same design on the next prep.

### What it provides

- **The absolute scale**, by giving the denominator of the enrichment factor directly
  rather than fitting it.
- **A test of whether the input-dependence above is capture or prep.** With arm 3 in
  hand, the dose-response of the *input* library is known, and the compression seen at
  high input in both captured arms can be assigned to capture or to the prep.
- Removal of the prep-to-prep ambiguity the original version of this experiment was
  written to resolve.

### Possible outcomes

| outcome | interpretation |
|---|---|
| input arm is linear in spike, captured arms are not | the compression and the low-end loss are capture; both need model terms |
| input arm shows the same curvature | the prep, not capture, sets the dynamic range; BaitBench is being blamed for an upstream effect and `--num-fragments` needs to become a molecule count (parameterisation C) |
| enrichment from arm 3 ≈ model's `f / p_ns` at shipped defaults | the defaults are right and the residual is shape, not scale |
| enrichment markedly different | set `f / p_ns` from it, re-run the gates |

> **See also [`unmodelled-capture-terms.md`](unmodelled-capture-terms.md)**, which adds a
> sixth experiment to this list — a **bait titration** (same library and input, captured
> at 1x, ¼x and ¹⁄₁₆x bait mass). It is one capture's worth of bench time and it is the
> most direct test of the capacity term the dose-response data is asking for. It is not a
> scale experiment, which is why it is written up there rather than as Experiment 6 here,
> but it would fold into any of the captures below.

This is now the **highest-value remaining experiment after the dual spike-in**, and
cheaper than it, because the libraries and the dilution series already exist.

## Experiment 4 — Absolute input quantification across a titration

### What to do

Repeat a dilution series like the Borrelia LOD, but quantify the **input** at each
dilution by dPCR — absolute target copies going in, not a nominal dilution factor.
Sequence each and count target reads out.

### What it provides

Capture efficiency as a function of input copy number, measured rather than inferred.
This tests the model's central assumption — that efficiency and abundance are
separable — across the whole dynamic range, and it directly addresses the ~2x
over-prediction seen in the dilute conditions.

It also gives library complexity independently: with absolute input copies and a measured
duplicate rate, the number of molecules surviving capture is determined, which is the
input the simulator's amplification model wants.

### Possible outcomes

| outcome | interpretation |
|---|---|
| efficiency flat across the series | confirms separability; the 2x offset is a single constant and is correctable |
| efficiency falls at low input | molecule-level losses (adsorption, handling) that the model has no term for; would explain why the dilute end over-predicts specifically |
| efficiency rises at low input | probe excess effects at low template; would require a concentration-dependent term |

A falling efficiency at low input is the outcome I would bet on, because the
over-prediction is concentrated in the dilute conditions (~2.0x) and compresses to
~1.1x once capture saturates.

---

## Experiment 5 — Wash stringency series

### What to do

Run the same library through capture several times, varying wash temperature and salt
across a realistic range. Measure yield and on-target fraction at each setting.

### What it provides

An empirical mapping from protocol conditions to `f` and `p_ns`. At present
`--capture-fraction` is a single number the user guesses to stand in for wash
stringency, hybridisation time and elution losses combined. This would replace a guess
with a measured relationship.

### Possible outcomes

| outcome | interpretation |
|---|---|
| yield and on-target trade off smoothly | we can publish a calibration curve, and `--capture-fraction` acquires a physical meaning |
| on-target fraction insensitive to wash | carryover is set earlier in the protocol, not at the wash; changes where to look |
| strong interaction with temperature | the thermodynamic model and the efficiency parameter are not separable, which complicates the model structure |

Lowest priority of the five. It improves the tool's usability rather than resolving the
open question, and it is the most bench time.

---

## Suggested order

1. **Check existing QC records for post-capture yield** (Experiment 2) — zero bench
   time, and may answer the question outright.
2. **Dual spike-in** (Experiment 1) — the decisive measurement; everything else is
   supporting.
3. **Split-library pair, with a no-capture third arm** (Experiment 3) — half done
   already, and nearly free if folded into Experiment 1 or into the unsequenced 1-hour
   cells of the existing 2x2.
4. **Absolute titration** (Experiment 4) — if the spike-in shows efficiency varies with
   input.
5. **Wash series** (Experiment 5) — only if the tool's calibration story needs it for
   publication.

Experiments 1 and 3 can be run as a single capture: split one library, spike both halves
identically, capture one half.

## What happens on the computational side afterwards

Whichever way these come out, the model changes in one of two ways:

- **If the scale is wrong**, `f` and `p_ns` get set from measurement rather than fitted,
  the gates are re-run, and the offset should largely disappear. This is the expected
  case and it is a small change.
- **If the scale is right**, the offset is shape error in the capture law, and we go back
  to the physics — which would be a more interesting result, and a harder problem.

Either answer is publishable and both are better than the current position, which is
that we have a well-validated *relative* model with a known, unexplained, and currently
unresolvable absolute offset.
