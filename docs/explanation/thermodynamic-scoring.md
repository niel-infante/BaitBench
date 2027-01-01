# Thermodynamic Scoring

BaitBench's thermodynamic simulation mode uses the SantaLucia (1998) nearest-neighbor (NN) model to compute the stability of each probe-target duplex, then converts that stability into a per-fragment capture probability. This page explains the model and how it translates to capture efficiency predictions.

---

## Why Thermodynamics?

A probe captures its target if the probe-target duplex is stable enough under the hybridization conditions. Stability is determined by:

1. **Sequence composition**: GC base pairs form three hydrogen bonds (stronger) vs AT/AU two bonds (weaker)
2. **Context effects**: the stability of each base pair depends on its neighbours (nearest-neighbor effects)
3. **Temperature**: higher temperature destabilises duplexes; mismatches are more disruptive at high temperature
4. **Salt concentration**: Na⁺ ions screen the negative phosphate backbone charges, stabilising duplexes

A simple GC-content model misses all the context effects. The SantaLucia (1998) model captures them by summing stacking energies for each adjacent base-pair step — the dominant contribution to duplex stability.

---

## The SantaLucia Nearest-Neighbor Model

The nearest-neighbor model expresses ΔG of duplex formation as:

```
ΔG°(T) = ΔH° - T × ΔS°
```

Where ΔH° and ΔS° are the enthalpy and entropy of hybridization, each computed by summing over all adjacent dinucleotide steps in the sequence:

```
ΔH° = Σ ΔH°(stacking) + ΔH°(initiation)
ΔS° = Σ ΔS°(stacking) + ΔS°(initiation)
```

SantaLucia (1998) provides a unified table of 10 unique nearest-neighbor parameters (the 16 possible dinucleotide steps reduce to 10 by symmetry). BaitBench uses these published values directly.

---

## Computing ΔG: Three Contributions

A worked example, from an aligned probe-reference pair through to the sampling weight it produces:

[![Thermodynamic scoring of a probe-reference alignment](../diagrams/paper_thermodynamic_scoring.png)](../diagrams/paper_thermodynamic_scoring.png)

*One mismatch at position 3 breaks the stacking chain, so only 5 of the 7 possible stacking steps contribute. Click to enlarge.*

### 1. Stacking terms

For each consecutive base-pair dinucleotide in the probe-target alignment (5'→3'), BaitBench looks up the stacking ΔH° and ΔS° from the SantaLucia (1998) table. Mismatched positions contribute zero stacking energy (they break the consecutive run).

This means a probe with 3 mismatches in a run of otherwise matched positions loses the stacking contributions of all bases adjacent to those mismatches, not just the mismatches themselves. Clustered mismatches are disproportionately destabilising.

### 2. Initiation terms

Two initiation penalties are added, one for the **first** Watson-Crick pair of the aligned duplex and one for the **last**. SantaLucia (1998) gives separate AT and GC initiation parameters, and BaitBench applies whichever matches each terminal pair.

Initiation is only charged when at least one stacking step exists. An isolated Watson-Crick pair flanked by mismatches cannot form a stable duplex, so paying its initiation cost would produce ΔG > 0 — implying the probe is actively repelled, which is unphysical.

### 3. Salt correction (Owczarzy et al. 1997)

The SantaLucia parameters are derived at 1 M Na⁺. For realistic hybridization buffers, BaitBench corrects the **entropy** term for the actual Na⁺ concentration:

```
ΔS([Na⁺]) = ΔS(1 M) + 0.368 × (n_wc - 1) × ln([Na⁺])
```

Where `n_wc` is the number of Watson-Crick paired positions and `[Na⁺]` is molar. At 1 M, `ln(1) = 0` and no correction applies. At lower salt the correction is negative, making ΔG less favourable — matching the physical fact that duplexes are less stable when there are fewer cations to screen the phosphate backbone. As with initiation, the correction is skipped when there is no stacking.

The three contributions are then combined at the hybridization temperature:

```
ΔG = ΔH°(stacking + initiation) - T × ΔS°(stacking + initiation + salt) / 1000
```

With T in Kelvin, ΔH° in kcal/mol, ΔS° in cal/(mol·K), and ΔG in kcal/mol. More negative = more stable.

---

## From ΔG to Occupancy

ΔG says how stable a duplex is; capture needs a *probability*. BaitBench converts one
to the other with the Langmuir isotherm for reversible binding, P + T ⇌ PT:

```
K     = [probe] · exp(-ΔG / (R × T))
theta = K / (1 + K)
```

Where:
- R = 1.987 × 10⁻³ kcal/(mol·K) (gas constant)
- T = hybridization temperature in Kelvin
- ΔG is in kcal/mol
- `[probe]` is the probe concentration, in the arbitrary units absorbed into K

`theta` is the **occupancy**: the probability that this probe is bound to this site at
equilibrium. Three properties matter, none of which a raw Boltzmann weight
`exp(-ΔG/RT)` has:

* **It is bounded in [0, 1]**, so it can be used directly as a probability. The raw
  weight is unbounded — a perfect 120-mer at 65 °C gives ΔG ≈ −92 kcal/mol and
  `exp(-ΔG/RT)` ≈ 1e59, which works as a relative weight within one probe's hit list
  but cannot be a capture probability.
* **It saturates.** A strong binder approaches `theta` = 1 and goes no further, so
  capture cannot be manufactured for an organism that has little template present.
* **It is concentration-dependent**, which is the knob `--capture-fraction` back-solves.

In the weak-binding limit (K ≪ 1), `theta` ≈ K ∝ `exp(-ΔG/RT)`, so this generalises
Boltzmann weighting rather than discarding it.

Occupancy is evaluated as a logistic in log space, `theta = 1/(1 + exp(-ln K))`,
because K itself overflows a 64-bit float for a well-matched probe.

> **Earlier versions** used `exp(-ΔG/RT)` clamped to a minimum of 1.0, on the reasoning
> that probes can enrich fragments but never deplete them. Occupancy needs no such
> clamp: it is a probability by construction, and an unfavourable ΔG simply puts
> `theta` near zero, so a bad probe contributes almost nothing instead of looking
> neutral.

---

## From Occupancy to Fragment Sampling

There are no longer two routes into `fragments.fa`. Every fragment in the library has a
single retention probability, built in three steps:

```
p_bound(f)  = 1 - prod_i (1 - theta_i)        # at least one probe holds it
p_spec(f)   = f_capture · p_bound(f)          # ... and it survives wash and elution
p_retain(f) = 1 - (1 - p_ns) · (1 - p_spec)   # ... or it was carried over anyway
```

over the probes `i` whose alignments overlap fragment `f`, where `f_capture` is
`--capture-fraction` and `p_ns` is non-specific carryover
(`--background-retention`).

Read directly: `p_bound` is the chance that at least one probe is holding the fragment
at equilibrium — a fragment escapes every probe only if each one independently fails.
A fragment overlapping no probe has `p_bound` = 0 and reduces to `p_retain` = `p_ns`.
A fragment overlapping several gets each probe's independent chance, so **probe density
compounds**: twenty probes at `theta` = 0.2 give `p_bound` = 0.99, two give 0.36.

Affinity and probe density now act on the same quantity, which they did not before.
There is no stage at which a probe is chosen uniformly, so a strong probe really does
capture more than a weak one.

> **`--capture-fraction` multiplies `p_bound`, it does not replace it.** Binding and
> recovery are separate events: a probe can hold a fragment through hybridisation and
> the fragment can still be lost at the wash or elution step. With the default
> `f_capture` = 0.5, a fragment that some probe certainly binds (`p_bound` = 1) is
> retained with probability 0.5005, not 1.0.
>
> Because `f_capture` is a single multiplier applied after `p_bound`, it scales
> specific capture uniformly and **cannot reshape relative capture between loci** —
> that comes only from probe density and ΔG. This is exactly why it is applied here
> rather than by moving the probe concentration, which would act inside the nonlinear
> Langmuir step and re-rank loci.

### How `p_bound` is actually computed

`theta` is a property of a probe *placement*; `p_bound` is a property of a fragment
*start position*. Getting from one to the other is where the remaining model choices
live.

**1. ΔG per placement, from the weakest window.** Each placement supplies its aligned
`(probe base, partner base)` columns. ΔG is taken over the **least stable window of
`--melting-window` consecutive pairs** (default 10) rather than over the whole duplex.

This is a **phenomenological compression of the ΔG range, not a mechanism**, and is
worth being precise about because the justification is easy to overstate. The problem it
solves is real and measurable: ΔG is extensive, so a 120-mer accumulates enough free
energy that a perfect duplex and an 85%-identity one differ by ~10¹⁵ in K. Occupancy is
a logistic in ln K whose transition spans about two orders of magnitude, so at
whole-duplex ΔG every probe saturates and none discriminates. Measured on a 120-mer
probe at 65 °C, `--melting-window 0` gives *identical* retention (0.5005) for 100%,
91.7% and 85% identity; at window 10 those separate to 0.0057 / 0.0023 / 0.0011.

Capping the summed length at `w` compresses the spread by roughly `w / probe_len`,
pulling the panel into the responsive part of the logistic. The supporting argument is
that `w` = 10 is a **sharp empirical optimum** — fitted on eight Borrelia loci, then
independently best on the D6331 mock community, with 15 bp already 40% worse on shape.

> **What this is not.** There is a tempting story that a long duplex frays and its
> off-rate is therefore set by its weakest local stretch, with 10 bp as a "nucleation
> length". **We have no citation for that and it should not be repeated.** The
> nucleation literature (Pörschke & Eigen 1971, and coarse-grained simulations since)
> concerns the *association* rate and puts the critical nucleus at roughly 1–3 bp, not
> 10. Poland–Scheraga theory does support long DNA melting in cooperative domains, and
> bubbles opening preferentially at weakly stacked regions — but neither establishes
> that a duplex's off-rate equals the equilibrium ΔG of its weakest 10-mer. The window
> is justified by its fit, and should be described that way.

Two consequences of taking an isolated window literally, both visible in the numbers
above:

* **The absolute values are not physical.** The least stable 10 bp window of a
  *perfectly matched* 120-mer has ΔG ≈ +1.8 kcal/mol at 65 °C / 50 mM — unfavourable,
  because an isolated 10-mer really is above its Tm at 65 °C. Occupancies are therefore
  tiny (~0.01) and only their *ranking* carries information; a locus reaches usable
  retention through `1 - Π(1 - θ)` over many overlapping probes, not through any one.
* **A fully unmatched window scores ΔG = 0, not −∞.** With no Watson-Crick pair there is
  no stacking, so initiation and the salt term are both withheld and ΔG is exactly zero
  — which ranks as *more stable* than a real matched window whenever matched windows are
  unfavourable. A 10 bp dead patch is therefore never selected as the weakest window; it
  is skipped, and the probe is penalised instead through the partially-matched windows
  straddling the patch's edges. Measured: a 120-mer with 10 contiguous mismatches scores
  θ = 0.0027 against 0.0094 for a perfect match, and the selected window is a boundary
  one at ΔG ≈ +2.6, never the dead core at 0.

Setting `--melting-window 0` uses the whole duplex. It does not remove the cliff so much
as relocate it: at 45 °C a perfect probe reaches θ = 0.80 while the same probe against a
91.7%-identity target sits at 0.0036.

**2. ΔG → `theta`**, by the Langmuir isotherm above, at the fixed `--probe-concentration`.
Occupancies below 1e-9 are dropped: they cannot move `p_retain` measurably but would
still cost two events in step 4.

**3. Which fragment starts a placement can reach.** A fragment only counts as carrying
a probe's site if it overlaps at least `--min-overlap-frac` of that site (default 0.5).
For a placement spanning `[h_start, h_end)` and a fragment length `L`, that makes the
qualifying start positions exactly

```
[h_start + min_overlap - L,  h_end - min_overlap]
```

so each placement becomes an interval of starts, not a point. This threshold stands in
for partial-duplex thermodynamics, which the model does not attempt.

**4. Combining placements at each position.** Summing over every overlapping placement
at every start would be quadratic. Instead the intervals are turned into a sorted event
list — one `+ln(1 - theta)` where an interval opens, one `-ln(1 - theta)` where it
closes — and swept once, carrying a running `sum_log`. At any position

```
p_bound = 1 - exp(sum_log)
```

Working in logs keeps the product stable over the thousands of placements a dense panel
puts on one locus. Fully saturated placements (`theta` >= 1) are counted separately, as
a running count rather than in the log sum, since `ln(0)` would poison it; if any is
present at a position, `p_bound` = 1 there.

The sweep emits runs of constant `p_retain` rather than per-position values, which is
what makes the exact integration in the next section possible.

### Why this makes composition emerge

`p_retain` is a property of a fragment, not of the library. So the expected number of
fragments retained from a reference is `abundance × retention`, and the output's
composition follows from the input's rather than being imposed on it. Two consequences
the previous model could not produce:

* **A dilution series titrates.** Halving an organism's abundance halves its reads,
  because retention is unchanged by what else is in the tube.
* **Per-locus efficiency is separable from abundance**, which is what real capture data
  shows: relative capture between loci of the same organism stays roughly constant
  across a dilution series spanning orders of magnitude, while absolute yield tracks
  input.

### Sampling without rejection

Drawing fragments by accept/reject would be hopeless at realistic enrichments: in a
library that is 99.996% off-target at `p_ns` ≈ 1e-3, roughly a thousand candidates are
discarded per keeper.

Instead, note that `p_retain` is **piecewise constant in position** — it changes only
where some probe's overlap window begins or ends. So for each reference BaitBench
decomposes positions into runs of constant `p_retain`, integrates them exactly into a
**retention mass** `M = Σ p_retain`, and samples in two stages:

1. a reference, with probability proportional to `weight × M`;
2. a start position within it, proportional to `p_retain`.

Every draw is a keeper, the cost is proportional to the number of runs rather than the
number of attempts, and the overall yield and enrichment fall out analytically instead
of being estimated by counting rejections. They are reported in
`fragments.model_stats.tsv`, and per-reference in `fragments.retention.tsv`.

Because there is no quota split, capture and carryover fragments are interleaved in
output order by construction.

### What `--capture-fraction` sets

`--capture-fraction` is a preset over `[probe]`: of the fragments carrying enough of a
probe's target site, the fraction the probes pull down. Capture efficiency is monotone
in concentration, so BaitBench inverts it by bisection once, before sampling.

It describes the panel and the protocol — **not** the output. It is deliberately
independent of library composition, because a parameter that targeted the realized
on-target fraction would make the solver compensate for added distractor, pinning
composition exactly as the old quota did.

---

## Simple Mode vs Thermodynamic Mode

In `--simulate-mode simple`, ΔG is not computed. Every placed probe is assigned the
same occupancy, so all alignments are equally likely to capture and both temperature
and sequence composition drop out. Probe *density* still matters — overlapping probes
compound as above — so simple mode is a useful null model: it shows what coverage looks
like when only "is this position covered, and by how many probes" is in play.

Measured on the minimal example, both targets come out at efficiency ≈ 0.50 in simple
mode, against 0.896 and 0.097 in thermodynamic mode. The aggregate is the same, because
`--capture-fraction` pins it; the mode decides how it is distributed across loci.

| Feature | Thermodynamic | Simple |
|---------|---------------|--------|
| Mismatch penalty | Yes — via ΔG | No |
| Temperature effect | Yes — `--hybridization-temperature` affects capture | No |
| GC content effect | Yes — high-GC probes capture more efficiently | No |
| Probe-position weighting | Occupancy from ΔG | One shared occupancy for every probe |
| Probe density effect | Yes | Yes — density is independent of ΔG |
| Use case | Realistic efficiency prediction | Coverage testing, speed |

Thermodynamic mode is more accurate; simple mode is faster and useful for understanding which positions probes cover at all, independent of efficiency.
