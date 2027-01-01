# RNA-aware nearest-neighbor thermodynamics

**Status: RNA:DNA implemented and shipped 2026-12-31** (`--duplex-chemistry rna-dna`).
RNA:RNA is not implemented and is not currently needed. Read the "What it did to the
fit" section before using it on a mixed-chemistry comparison — the ranking is sound but
the cross-chemistry *scale* is not yet calibrated.

## Why

The TNN model used SantaLucia (1998) DNA-DNA parameters for every duplex. That is wrong
for any panel made by in vitro transcription of a synthesised oligo pool — which is a
large share of real panels, including three of the four CATCH designs used in
`PRJNA431306` and everything Arbor sells as myBaits.

- **RNA:DNA hybrid** (RNA probe + DNA target): Sugimoto et al. (1995) *Biochemistry*
  34(35):11211–11216. 16 asymmetric steps plus one initiation term. **Implemented.**
- **RNA-RNA**: Xia et al. (1998) *Biochemistry* 37(47):14719–14735. Not implemented;
  would only matter for an RNA probe against an un-reverse-transcribed RNA target,
  which is not how any supported protocol works.

## What is implemented

- `DuplexChemistry { DnaDna, RnaDna }` on `ThermoModel`; `ThermoModel::with_chemistry`.
  `ThermoModel::new` still yields `DnaDna`, so nothing else changed behaviour.
- Sugimoto Table 1 as `NN_TABLE_RNA_DNA`, plus `INIT_RNA_DNA` applied **once** per
  duplex (the hybrid set has no terminal AT/GC distinction, unlike DNA's two terminals).
- `--duplex-chemistry` on `simulate`, `run` and `coverage-curve`.

### Two things that were nearly wrong, and the tests that hold them

**1. The table is asymmetric, so it can be transposed silently.** DNA's table is
reverse-complement symmetric; Sugimoto's is not — `rAA/dTT` and `rUU/dAA` differ by
0.8 kcal/mol per step. A transposed table still produces negative ΔG everywhere and
never panics; it just swaps purine- and pyrimidine-rich baits. The index here is the
**RNA (probe) dinucleotide 5'→3'**, matching Biopython's documented convention for the
same table ("for RNA/DNA hybridizations seq must be the RNA sequence"). Pinned by
`rna_dna_table_is_not_transposed`, which checks against the physical fact that
purine-rich RNA forms the more stable hybrid: ΔG37 −1.01 for rAA/dTT against −0.21 for
rUU/dAA.

**2. Aligned pairs are stored in *reference* orientation.** For DNA:DNA that is
harmless and is deliberately relied on — `reverse_strand_hit_scores_like_its_forward_equivalent`
asserts a minus-strand hit scores like its forward equivalent, which is true only
because the table is RC-symmetric. Under RNA:DNA that same invariant becomes a bug:
a minus-strand RNA probe gets read as its own complement, turning a purine-rich bait
into a pyrimidine-rich one. `score_placements` now re-orients minus-strand placements
when the chemistry is `RnaDna` (`probe_orientation`), pinned by
`rna_dna_reverse_strand_scores_the_actual_probe_strand`.

> This mattered less than expected on CATCH's panels, which ship the reverse complement
> of every probe: the panel is strand-balanced, so `1 − Π(1 − θ)` picks up whichever
> orientation binds better and the error largely cancels (geometric mean efficiency
> moved 0.07 → 0.06). A single-orientation RNA panel would have been hit hard.

## Corrected along the way: hybrids are not simply "more stable"

The one-line summary everywhere, including the first draft of this document, is that
RNA:DNA hybrids are more stable than DNA:DNA. **That is wrong as a general claim** and
it propagated into three other documents before being caught.

Stability is strongly sequence-dependent and goes in *both* directions. At 65 °C /
50 mM over a 16-mer, relative to the equivalent DNA duplex:

| RNA probe | ΔΔG vs DNA:DNA |
|---|---|
| (AG)n, 100% purine | **−4.07** kcal/mol (binds more tightly) |
| (GG)n | −10.01 |
| (ACGT)n, 50% purine | +3.29 (binds less tightly) |
| (CT)n, 0% purine | +3.00 |
| (TT)n | +19.42 |

So switching a panel to `rna-dna` does not shift every probe one way; it re-ranks them
by purine content. Which way a real panel moves is an empirical question.

## What it did to the fit, on real data

Run against `PRJNA431306` (see `BaitBench_validation/`), where `V-All` is ssDNA and
`V-WAfr`/`V-ZC`/`V-MM` are ssRNA, scoring each panel with its own chemistry:

| | DNA params everywhere | correct chemistry per panel |
|---|---|---|
| Spearman ρ, all 21 pairs | +0.283 | **−0.020** |
| log10 RMSE | 11.99× | 14.89× |
| median bias | 5.4× over | 1.1× over |

**The correct chemistry made the pooled fit worse.** The diagnostic says why, and it is
not the ranking:

| subset | r(log10), DNA params | r(log10), correct chemistry |
|---|---|---|
| `V-All` only (DNA either way) | 0.438 | 0.438 |
| RNA panels only | 0.432 | **0.412** |
| all pairs pooled | 0.324 | **−0.021** |

Within either chemistry the ranking is essentially unchanged. What breaks is the
*relative scale between* the two families: Sugimoto drops the RNA panels by a geometric
mean of 6–25× against the DNA panel, so pooled they no longer lie on one line.

Two candidate causes, both plausible and neither tested:

1. **`DEFAULT_PROBE_CONCENTRATION` (e^-2) is a DNA:DNA calibration.** It was fitted on
   the Borrelia series with DNA probes. Occupancy is a logistic in `ln[probe] − ΔG/RT`,
   so a chemistry that shifts ΔG by several kcal/mol moves every probe off the part of
   the curve the constant was centred on. A per-chemistry constant is the obvious fix
   and is cheap to fit.
2. **The salt correction is DNA-derived.** Sugimoto's parameters are at 1 M NaCl and the
   Owczarzy coefficient (0.368) is a DNA number; the hybrid literature states explicitly
   that DNA salt equations do not transfer, because hybrids bind cations differently. At
   the 50 mM default this is applied over ~100 bp, so the error is not small.
   Banerjee et al. (2020) *NAR* give hybrid-specific parameters, but only at a fixed
   100 mM, so they cannot simply replace the correction.

## Re-fitting `[probe]` under RnaDna: done, and it only half works

Swept `ln[probe]` from −4 to +10, fitted on the `V-WAfr` rows with `V-All` held fixed
as the DNA anchor (`BaitBench_validation/scripts/09_refit_probe_conc.py`,
`figures/fig5_probe_refit_sweep.png`). Both curves have genuine interior optima — **and
they are in different places**:

| | `[probe]` | pooled RMSE | pooled r |
|---|---|---|---|
| DNA params on every panel | 0.135 | 11.99× | +0.324 |
| correct chemistry, DNA-fitted `[probe]` | 0.135 | 14.89× | −0.021 |
| correct chemistry, **RMSE-optimal** | **1.00** | **11.05×** | +0.140 |
| correct chemistry, **r-optimal** | **20.1** | 14.56× | **+0.464** |

Read carefully, this *falsifies* the simple version of cause (1). If a mis-centred
scale were the whole story, one value of `[probe]` would fix both the offset and the
ranking, because the only thing a scalar can do is slide every probe along the same
logistic. Instead:

- At the RMSE optimum the scale is right — better than DNA-params-everywhere, 11.05×
  against 11.99× — but the ranking barely recovers (+0.140).
- At the r optimum the ranking recovers past the DNA-params baseline (+0.464 against
  +0.324, and in line with the ~0.43 seen *within* either chemistry) but the scale is
  15× off.

So part of the damage is a mis-centred constant and part is something a scalar cannot
absorb.

### The salt correction was the obvious suspect. It is not the answer — tested and ruled out

The suspicion was reasonable on magnitude. As implemented (Owczarzy 1997,
`dS += 0.368*(n_wc-1)*ln[Na+]`) the term contributes **+3.36 kcal/mol** to a
fully-matched 10 bp melting window at the 50 mM default — the same order as the entire
DNA-vs-RNA chemistry difference it sits on top of. And the literature is clear that it
is the wrong model for hybrids: Nakano et al. (1999) report different ln[Na+] slopes per
duplex class and note the effect is not explained by the length-dependent
counterion-condensation form used here; Banerjee et al. (2020) found two RNA/DNA
duplexes with near-identical Tm at 1 M diverging at lower salt, so the hybrid slope is
*sequence*-dependent; and Owczarzy et al. (2004) showed the DNA relation itself is
nonlinear in ln[Na+] and GC-dependent, superseding the 1997 form still in the code.

All true, and none of it matters here, for a structural reason
(`scripts/11_salt_diagnostic.py`).

**1. The term is chemistry-blind, so it cancels in a DNA-vs-RNA comparison.** It depends
only on `n_wc`, not on the parameter set. Sweeping salt across both chemistries together
from 50 mM to 1 M — where the correction is identically zero — leaves the pooled
between-chemistry correlation flat at **0.072 at every salt**, and leaves the gap between
the two optima at 4–6 ln units rather than closing it.

**2. Salt and `[probe]` are very nearly the same knob.** With `--melting-window 10`,
`n_wc` is pinned near 10 for essentially every selected window, so the term reduces to
`constant x ln[Na+]` — a pure offset in `ln K`, exactly what `ln[probe]` is. Measured:

| [Na+] | salt ΔG (10 bp) | worth, in ln K | shift in optimal ln[probe] |
|---|---|---|---|
| 1 M | 0.00 | 0.00 | 0 |
| 500 mM | 0.78 | 1.15 | 1 |
| 200 mM | 1.80 | 2.68 | 2 |
| 100 mM | 2.58 | 3.84 | 3 |
| 50 mM | 3.36 | 4.99 | 4 |

The optimum tracks the salt term almost one-for-one. A chemistry-specific salt
coefficient would therefore be close to degenerate with a per-chemistry `[probe]` — the
knob that has already been shown insufficient. **Fixing the salt model would not fix
this.**

The degeneracy breaks only through variation in `n_wc`, i.e. mismatches falling inside
the worst window, and in this panel there is evidently too little of that to matter.

### What is left

Not much that is a modelling defect, which is the uncomfortable part. The remaining
candidates that are *not* degenerate with a scalar are the reused DNA internal-mismatch
table, a possibly chemistry-dependent cooperative melting length, and the fact that the
panels differ in probe length (100 nt vs 75 nt) and so in placement geometry.

But the more likely answer is that **the question is not well posed on this dataset**.
`V-All` and the focused panels differ in chemistry, probe length, synthesis platform and
an unreported bait mass per reaction, all at once (`data/metadata/panel_chemistry.tsv`).
Asking one calibration constant to reconcile four simultaneous differences was never
going to work, and the two-optima result is what that looks like. The cross-chemistry
scale is not identifiable here, and no amount of re-fitting will make it so.

**n = 21, so r = +0.46 is p ≈ 0.03.** This is a diagnostic, not a calibration.

### The prospective test: re-fitting bought nothing

`V-ZC` and `V-MM` (ZIKV, MuV) had not been measured when the fit was made, so predicted
enrichments under both constants were locked to
`BaitBench_validation/results/locked_prediction_rnadna.json` before the data existed.
Those samples have since been measured. On the 10 held-out pairs:

| | log10 RMSE |
|---|---|
| re-fitted `[probe]` = 1.00 (RMSE-optimal) | 6.24× |
| re-fitted `[probe]` = 20.1 (r-optimal) | 3.69× |
| **no re-fit at all — DNA parameters** | **3.64×** |

The constant chosen by the *same criterion that calibrated the DNA default* is the
worst of the three; the other merely ties with doing nothing. In-sample this looked
like two defensible criteria disagreeing by 15×. Out of sample it is simply no signal,
and the right reading of the in-sample result is that it was fitting noise.

**Settled: do not ship a per-chemistry `[probe]`.** Locking the prediction before the
data existed is what made that conclusion available rather than arguable.

## Recommendation

- **Use `--duplex-chemistry rna-dna` for a single-chemistry RNA panel.** Within-panel
  ranking is sound — unchanged by the chemistry switch — and is the thing the model is
  used for.
- **Do not mix chemistries in one scored comparison**, and do not read absolute scale
  across chemistries. No single `[probe]` makes them commensurable.
- **Do not ship a per-chemistry `[probe]` constant on this evidence.** It would be
  fitted on 21 points to a criterion that contradicts the other criterion.
- **Do not start on the salt model for this reason.** It is tested above and ruled out:
  chemistry-blind, and near-degenerate with `[probe]`. It is still a known-inadequate
  model (1997 linear form, DNA coefficient, superseded for DNA by Owczarzy 2004), so it
  may be worth replacing on its own merits — but it will not reconcile two chemistries.
- **Get a cleaner contrast instead.** The cross-chemistry scale needs a dataset where
  chemistry is the *only* thing that differs: the same target, same probe length, same
  bait mass, DNA bait against RNA bait. PRJNA431306 cannot supply it. Until then, treat
  `rna-dna` as a within-panel tool.

## Not done

- RNA:RNA (Xia 1998).
- Hybrid-specific internal-mismatch parameters — none are published, so the DNA
  mismatch table is reused under `RnaDna`. Documented at the call site. The alternative,
  reverting to SkipStacking for hybrids, reinstates the over-penalisation of scattered
  mismatches that table was added to fix, and would bite hardest on divergent targets —
  exactly where RNA baits are most used.
- A hybrid salt model.
