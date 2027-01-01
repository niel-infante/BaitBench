# BaitBench - Claude Code Guide

## Project Overview

BaitBench is a generic tool for testing probe capture efficiency via in-silico simulation. Users provide probesets, target genomes, and distractor genomes to evaluate how well probes capture intended targets while avoiding off-target sequences.

A key feature is the **sample manifest** (`--sample`), which specifies a subset of targets as the "sample" with optional weights, enabling testing of discrimination between viruses within the target panel.

**Genome mode** (`--genomes`) adds support for bacteria and other large pathogens where the sample genome differs from probe targets (e.g., full bacterial genome vs 16S gene target). Fragments are generated from full genomes, but reads are mapped back to targets for evaluation. An optional `--sample-target-map` links genome IDs to their corresponding target IDs.

## Architecture

BaitBench is a Rust CLI binary with R/ggplot2 for visualization.

### Pipeline Flow (Standard Mode)
```
targets.fa + distractors.fa + probes.fa [+ sample.tsv]
         ↓
   baitbench prepare   (combine, generate weights, write sample.txt)
         ↓
   baitbench simulate  (probes→ref align + TNN ΔG → Langmuir occupancy → per-fragment
                         retention sampling → fragments.fa + model_stats + retention.tsv)
         ↓
   baitbench sequence  (optional sampling + trim to read length → reads.fa / reads.fq)
         ↓
   baitbench filter    (optional host filtering)
         ↓
   baitbench map       (back to combined_reference.fa)
         ↓
   baitbench list      (count reads per reference)
         ↓
   baitbench metrics   (3-way TP/FP/FN/TN)
         ↓
   baitbench report    (HTML with ggplot2 figures)
```

### Pipeline Flow (Genome Mode — `--genomes`)
```
genomes.fa + targets.fa + distractors.fa [+ sample.tsv] [+ mapping.tsv]
         ↓
   baitbench prepare   (build combined_reference.fa [genomes+distractors],
                         mapping_reference.fa [targets+distractors],
                         genomes.txt, sample_target_map.txt, weights)
         ↓
   baitbench simulate  (per-fragment retention from combined_reference.fa, TNN-scored)
         ↓
   baitbench sequence  (optional sampling + trim to read length → reads.fa / reads.fq)
         ↓
   baitbench filter    (optional host filtering)
         ↓
   baitbench map       (back to mapping_reference.fa — targets+distractors)
         ↓
   baitbench list      (count reads per reference)
         ↓
   baitbench metrics   (genome-aware classification with sample-target-map)
         ↓
   baitbench identify  (optional: species-level calling from multi-target patterns)
         ↓
   baitbench report    (HTML with ggplot2 figures + optional species ID section)
```

`baitbench run` chains all steps automatically. With `--identify`, adds species-level calling.

`baitbench coverage-curve` runs the pipeline at multiple parameter combinations (CT × distractor fraction × hybridization temperature × capture fraction × num-sequences) and produces coverage depth curve plots. Use `--ct-values`, `--distractor-fraction-values`, `--hybridization-temperature-values`, `--capture-fraction-values`, and `--num-sequences-values` to sweep each dimension independently or in combination. `--distractor-fraction-values` sweeps distractor fraction directly (mutually exclusive with `--ct-values`, `--ct`, and `--distractor-fraction`).

`baitbench xreact` checks probe cross-reactivity against genomes and/or other probes (standalone, not part of the pipeline). `--aligner minimap2` (default, embedded) or `--aligner blast` (blastn-short; more sensitive to short/divergent homology, requires BLAST+ on PATH).

`baitbench panel-qc` assesses whether a target panel can discriminate between species by computing target-vs-target similarity and per-species discriminability scores (standalone, pre-experiment QC).

`baitbench identify` calls species PRESENT/ABSENT/AMBIGUOUS from multi-target detection patterns, using cross-reactivity knowledge to explain away false positives (standalone or as pipeline step via `--identify`).

`baitbench build-probes` builds a probeset from target sequences: filter high-N targets, collapse redundant targets (cd-hit-est), filter sequences shorter than probe length, construct probes (`--method tile`: sliding window with configurable overlap via `--step`; `--method catch-lite`: native Rust reimplementation of CATCH optimization-based probe design (Metsky et al. 2019) with `--catch-probe-stride`, `--catch-mismatches`, `--catch-extension`, `--catch-coverage`, `--catch-minhash-threshold`, `--catch-strand` (`forward` = CATCH-compatible coverage, the default; `both` also credits reverse-complement matches — valid for dsDNA capture only, and not comparable to CATCH panel sizes); `--method catch`: external CATCH tool (requires `catch` conda package) with `--catch-probe-stride` and `--catch-mismatches`; `--method syotti-lite`: native Rust reimplementation of Syotti greedy set-cover bait design (Alanko et al. 2022) with `--syotti-mismatches` and `--syotti-seed-len`; `--method probetools-lite`: native Rust reimplementation of ProbeTools iterative k-mer clustering probe design (Kuchinski et al. 2022) with `--pt-step`, `--pt-identity`, `--pt-coverage`, `--pt-batch-size`, `--pt-max-panel-size`, `--pt-min-depth`, `--pt-max-iterations`, `--pt-min-coverage-gain`; requires cd-hit-est), fix N bases in probes (`--no-n-in-probes`: replaces each N with T unless adjacent to T, then A/C/G), filter by GC content, filter by sequence complexity (sDUST; Morgulis et al. 2006), deduplicate (cd-hit-est). Auto-chains into `assess-probes` unless `--skip-assess` is specified. Standalone, not part of the simulation pipeline.

`baitbench tool <TOOL>` groups standalone utility tools under a single subcommand to keep the main help clean. Run `baitbench tool --help` to list available tools. Current tools: `syotti` (greedy set-cover probe design), `catch` (CATCH optimization probe design), `dustview` (sDUST masking visualization), `collapse` (cd-hit-est sequence clustering). More tools may be added here without cluttering top-level help.


`baitbench assess-probes` runs combined probe assessment: probe coverage analysis + cross-reactivity (self-homology always, against genomes if `--genomes` provided), producing a single combined HTML report. Can include build pipeline stats when chained from `build-probes`. Standalone, not part of the simulation pipeline. Individual-target coverage (minimap2 called separately for each target, eliminating probe competition) is always-on and enables gap classification (`true_gap` vs. `multimapper_gap`); skip with `--no-individual-targets` for very large panels (e.g. >10 000 targets). `--gap-min-length` controls the minimum gap size included in `*_gap_details.tsv` (defaults to median probe length). `--aligner minimap2|blast` selects the cross-reactivity step's backend (default minimap2; same tradeoff as `xreact --aligner`); coverage steps always use minimap2 regardless. `build-probes` passes its own `--aligner`/`--threads` through when it auto-chains into assess-probes.

### Key Files

| File | Purpose |
|------|---------|
| `src/main.rs` | CLI entry point, clap dispatch |
| `src/cli.rs` | Subcommand and argument definitions |
| `src/commands/run.rs` | Full pipeline orchestrator |
| `src/commands/prepare.rs` | Combines references, generates weights, writes ID lists; genome mode: two references + sample-target-map |
| `src/thermodynamics.rs` | Nearest-neighbor TNN model: `ThermoModel` struct (temp_c, na_conc_m, chemistry), `DuplexChemistry {DnaDna, RnaDna}`, `delta_g()` (stacking + internal-mismatch params + initiation terms + Owczarzy salt correction), `langmuir_occupancy()` / `ln_k_unit_conc()` / `occupancy_from_ln_k()`. DNA:DNA from SantaLucia (1998); RNA:DNA from Sugimoto (1995) via `--duplex-chemistry rna-dna`, for in-vitro-transcribed RNA baits. The hybrid table is asymmetric, so it is indexed by the RNA (probe) dinucleotide and minus-strand placements are re-oriented in `score_placements` — see `improvements/rna-dna-thermodynamics.md`. Chemistries are not on a common scale: `[probe]` and the salt correction are DNA calibrations |
| `src/commands/simulate.rs` | Probe-biased fragment simulation by per-fragment retention; back-solves probe concentration from `--capture-fraction`, writes `fragments.model_stats.tsv` and `fragments.retention.tsv`. `--probe-aligner {seed-extend,minimap2,blast}` selects how probes are placed on the reference before scoring. Default `seed-extend` is a built-in ungapped **local** seed-and-extend (`src/alignment/seed_extend.rs`) that reports partial placements — probe binding is local, and read mappers discard partial matches. On a divergent panel it places 77/228 probes vs blast 74 and minimap2 21, while being ~85x faster than blast. Not a BLAST reimplementation (no gapped extension, E-values, scoring matrices or masking). Reports the fraction of probes placed. |
| `src/sampling/thermo_sim.rs` | ProbeHit (carries ΔG), SimulateMode, load_probe_hits / _blast / probe_hits_seed_extend, the retention model (sweep_retention, build_retention_profile, build_profiles, capture_efficiency_at, solve_probe_concentration, retention_stats, sample_retention_fragments), write_retention_report, write_fragments |
| `src/commands/sequence.rs` | Simulate sequencing: dispatches `ReadSimulator` enum (perfect/art/badread; badread profiles ont/ont-2020/pacbio/**pacbio-hifi**, with `--read-identity` controlling how many errors rather than what kind — badread's default 95,99,2.5 is CLR-grade whatever the error model); `art_modern.rs` handles read renaming via SAM RNAME field; `badread.rs` via the `{ref_name},{start}-{end}` field in read descriptions (header format verified compatible with Badread v0.6.0, including multi-component/chimeric reads) and passes `--threads` when the installed Badread is >=0.6.0, warning rather than failing on older ones — Badread is Rust from v0.5.0, measured 55x single-threaded and 193x on 8 threads against the Python version; `check_reads_generated()` bails if a simulator produces 0 reads from non-empty input instead of silently passing an empty file downstream (art_modern's `--parallel` default of "all CPUs" divides `--coverage-depth` across threads/strands and can drop short-fragment output to 0 — BaitBench pins `--parallel` to `--threads` to avoid this by default) |
| `src/commands/filter.rs` | Optional host read filtering |
| `src/commands/map_reads.rs` | Map reads back to reference |
| `src/commands/generate_list.rs` | SAM parsing → per-reference counts |
| `src/commands/metrics.rs` | 3-way classification (genome-aware with --sample-target-map), TSV/JSON output |
| `src/commands/report.rs` | Invokes Rscript for HTML report |
| `src/commands/xreact.rs` | Cross-reactivity analysis (probes vs genomes, probes vs probes) |
| `src/commands/panel_qc.rs` | Target panel discriminability QC (target-vs-target similarity, species discrimination) |
| `src/commands/identify.rs` | Species-level calling from multi-target detection patterns |
| `src/target_similarity.rs` | Shared library: target similarity computation, discriminability scoring, confusion matrices |
| `src/commands/coverage_curve.rs` | Coverage curve: pipeline at multiple param combos (CT × temp × CF × NS) → depth curves |
| `src/commands/build_probes.rs` | Build probes: N filter → collapse → tile/CATCH/Syotti → N-fix (`--no-n-in-probes`) → GC filter → complexity filter (sDUST) → deduplicate; auto-chains to assess-probes |
| `src/commands/assess_probes.rs` | Combined probe assessment: orchestrates probe_coverage + individual-target coverage (always) + xreact + gap details, generates combined report |
| `src/sdust.rs` | sDUST low-complexity sequence detection (Morgulis et al. 2006) |
| `src/syotti.rs` | Syotti greedy bait design: design_probes() — k-mer hash index, seed-and-extend, greedy set-cover (Alanko et al. 2022) |
| `src/catch.rs` | Native CATCH probe design: design_probes() — tiling → MinHash dedup → greedy set cover (reimplementation of Metsky et al. 2019) |
| `src/external/cdhit.rs` | cd-hit-est wrapper: check_available, cluster |
| `src/fasta/` | FASTA parsing, writing, extract-by-ID (replaces seqtk) |
| `src/alignment/paf.rs` | PAF format parser for minimap2 output |
| `src/alignment/seed_extend.rs` | Ungapped local seed-and-extend, chunked and parallelised over chunks (`chunk_bases`, 4 Mbp) so one giant scaffold uses the whole machine and peak memory is bounded by chunk size rather than scaffold size. Extension dominates runtime (~12,000 candidate diagonals per surviving placement), so a lossless window prefilter (`count_equal_bytes`) rejects candidates that cannot meet `min_identity × min_coverage` before paying for Kadane — measured 2.4× with byte-identical output. Logs scan progress and a candidate funnel. |
| `src/alignment/probe_cache.rs` | Persistent probe-placement cache: `Placement`, `CacheKey` (content-hashed), read/write, `Miss` reasons |
| `src/alignment/sam.rs` | SAM format parser |
| `src/sampling/` | Weights calculation and fragment sampling |
| `src/cleanup.rs` | Post-pipeline cleanup: delete intermediate files/dirs, keep report inputs |
| `src/io_utils.rs` | `prefixed_join` helper, ID set parsing, sample manifest parsing, source ID extraction, sample-target-map I/O, groups file I/O |
| `src/external/` | minimap2, blastn (xreact `--aligner blast` only), catch, Rscript process wrappers |
| `R/report.Rmd` | RMarkdown template with ggplot2 figures |
| `R/report.R` | R script entry point for report generation |
| `R/ct_sweep.R` | R script entry point for CT sweep report |
| `R/ct_sweep.Rmd` | RMarkdown template for coverage depth curves |
| `R/panel_qc.R` | R script entry point for panel QC report |
| `R/panel_qc.Rmd` | RMarkdown template for panel discriminability report |
| `R/build_probes.R` | R script entry point for build probes report |
| `R/build_probes.Rmd` | RMarkdown template for probe building pipeline stats |
| `R/assess_probes.R` | R script entry point for combined probe assessment report |
| `R/assess_probes.Rmd` | RMarkdown template: build stats (optional) + probe coverage (incl. individual target coverage section) + cross-reactivity |
| `environment.yml` | Conda environment (blast, cd-hit, R packages; alignment is embedded via rammap) |

### Metrics Definitions

**3-way genome-level classification** (was each genome detected at all?):

| Category | Detected | Classification |
|----------|----------|----------------|
| Sample target | Yes | TP |
| Sample target | No | FN |
| Non-sample target | Yes | FP_target |
| Non-sample target | No | TN_target |
| Distractor | Yes | FP_distractor |
| Distractor | No | TN_distractor |
| Untargeted genome | — | untargeted |

Without `--sample`, all targets are in the sample, reducing to the traditional 2-way classification.

In **genome mode**, the "sample targets" are derived from the sample-target-map: the union of all target IDs linked to sample genome IDs. Untargeted genomes (sample genomes with no target mapping) are tracked separately and do not participate in TP/FP/FN/TN classification.

When `--groups` is provided, all classification is at **group level**: a group is detected if any of its member sequences has mapped reads. Multiple variant sequences of the same organism can be collapsed into one logical entity. Distractor contigs are always grouped by source FASTA file (e.g., all contigs in `Aaegypti.fa` → one `"Aaegypti"` entity); `--distractor-groups` overrides this with an explicit mapping.

**Read-level** (how reads flow through the pipeline):
- **sample_captured**: Captured fragments originating from sample target sequences (or sample genome sequences in genome mode)
- **nonsample_target_captured**: Captured fragments originating from non-sample target sequences
- **distractor_captured**: Captured fragments originating from distractor sequences
- **untargeted_captured**: Captured fragments originating from untargeted genome sequences (genome mode only)
- **reads_correctly_mapped**: Reads that map back to their source reference. In genome mode, a read from genome G mapping to target T is correct if T is in genome_to_targets[G]. With `--groups`, a read mapping to any sequence in the same group as the source counts as correctly mapped.
- **reads_incorrectly_mapped**: Reads that map to a different reference (e.g., virus A read maps to virus B)

Read source is extracted from the fragment name pattern `{seq_id}_fragment_{n}` using the last occurrence of `_fragment_` as the delimiter.

### Weight Generation

**Standard mode:**
- Sample targets: use weight from sample manifest (default 1.0)
- Non-sample targets: weight = 0.0 (no reads generated)
- Distractors: `distractor_weight = (distractor_fraction * total_sample_weight) / (n_distractors * (1 - distractor_fraction))`
- Multiple distractor FASTA files are concatenated; all distractor sequences share the same per-sequence weight

**Genome mode:**
- Sample genomes: use weight from sample manifest (default 1.0)
- Non-sample genomes: weight = 0.0 (untargeted genomes not in sample also get 0)
- Distractors: same formula as standard mode
- Weights are assigned to genome IDs + distractor IDs (not target IDs)

### Probe-Placement Cache (`--probe-hits`)

Placing probes on the reference is the slowest step of a simulation and depends only on
the probes and the reference — not on abundance, temperature, salt, capture efficiency
or seed. `--probe-hits PATH` writes the placements on the first run and reuses them on
every later run, at a path the user chooses so it persists across runs and output dirs.

- Cached: placement geometry **and** the aligned base pairs. **Not** ΔG — that is
  recomputed per run (`score_placements`), which is what keeps one cache valid across a
  `--hybridization-temperature` / `--salt-concentration` / `--simulate-mode` sweep.
- Validity: FNV-1a **content** hash of the parsed probes and reference, plus the
  aligner name. Content rather than mtime because `prepare` rewrites
  `combined_reference.fa` on every run — a timestamp key would never hit.
- One file holds one (probes, reference, aligner) triple; alternating panels through a
  single path warns, because each run would discard the other's work.
- `coverage-curve` keeps one cache per prepared reference automatically, so a sweep
  aligns once per CT value.

Implementation: `src/alignment/probe_cache.rs`.

### Capture Model

Fragments are selected by **per-fragment retention**, not by a quota:

```
p_bound(f)  = 1 − Π_i (1 − θ_i)
p_spec(f)   = capture_fraction · p_bound(f)
p_retain(f) = 1 − (1 − p_ns) · (1 − p_spec(f))
```

over the probes `i` overlapping fragment `f`, where `θ_i = K/(1+K)` is Langmuir
occupancy (`K = [probe]·exp(−ΔG/RT)`). `p_bound` is the chance at least one probe holds
the fragment; `--capture-fraction` is the chance it then survives wash and elution, and
being a single multiplier applied after `p_bound` it cannot reshape relative capture
between loci. `p_ns` is `--background-retention`
(available on `run`, `simulate` and `coverage-curve`; default defined once as
`thermo_sim::DEFAULT_BACKGROUND_RETENTION` and resolved from `Option<f64>` at a single
point in `simulate.rs`, the same pattern as `--probe-concentration`).

**`--capture-fraction` and `--background-retention` are one knob.** Composition depends
only on `f / p_ns`; scaling both leaves it unchanged and moves only yield. The `p_ns`
default has never been calibrated — see `improvements/wet-lab-to-pin-the-scale.md`.

`p_retain` is piecewise constant in position, so each reference's profile is integrated
exactly into a **retention mass** `M = Σ p_retain`, and sampling is two-stage: reference
∝ `weight × M`, then position ∝ `p_retain`. Every draw is a keeper — no rejection loop,
which matters because a realistic library is >99.99% off-target. Capture and carryover
fragments are interleaved by construction.

**Mass is summed over every base, not over valid fragment starts.** A fragment may start
anywhere in the contig and is truncated at the end. Using `L − f + 1` start positions
instead made retention mass disagree with the DNA mass the input weights encode — the
two agree to 0.1% when `L ≫ f` and collapse when they are comparable, so a draft
assembly was silently down-weighted against a closed genome in the same run (D6331's
*Candida albicans*: 13,062 contigs over 12.58 Mb against a 5.8 kb fragment, realised at
0.244× its intended share). `simulate` warns when a non-trivial share of weighted input
sits on contigs shorter than the fragment length.

**Probe concentration is fixed, not back-solved (provisional, 2026-11-21).** `[probe]`
defaults to a calibrated constant (`DEFAULT_PROBE_CONCENTRATION`, e^-2) and ΔG comes
from the least stable 10 bp window of the duplex (`--melting-window`,
`DEFAULT_MELTING_WINDOW`), not the whole duplex.

Both are needed; neither works alone, and that was measured rather than assumed:
- Solving `[probe]` per run to hit `--capture-fraction` makes the model a
  **rank-threshold device**. The scalar re-centres around any change to the affinity
  basis, so ΔG refinements are invisible — a 10 bp window changed *nothing* while the
  concentration was solved, with 22 orders of magnitude of `[probe]` producing
  bit-identical output.
- Fixing `[probe]` with the whole-duplex ΔG also fails: ΔΔG/RT = 34.6 between a perfect
  120-mer and a 9-mismatch one at 58 °C makes occupancy a cliff, so no concentration
  puts a weak locus at an intermediate value while the others are intermediate too.

Together they take per-locus log-RMSE from 2.71 to 1.02 (worst locus 6.98x off -> 1.74x)
and improve the D6331 mock community (Spearman 0.904 -> 0.950, CCC 0.791 -> 0.803).

`--solve-concentration` restores the old behaviour when a target on-target read fraction
matters more than relative capture between loci.

### Library Complexity and PCR Duplicates

`--library-molecules M` sets how many distinct molecules survive capture; the requested
reads are then drawn from them with replacement, so **duplicates and jackpotting emerge
rather than being imposed**. Duplicate rate is an outcome of `N/M` along the
Lander–Waterman curve, which is why there is no `--duplicate-rate` flag — that would
invert cause and effect. `--amplification-length-scale` adds an optional bias toward
short molecules (`exp(-length/scale)`).

Validated against the Borrelia LOD series across a 36x range of N/M: real 15.0 / 21.3 /
62.8 / 77.7 / 91.6% against simulated 15.4 / 21.2 / 63.0 / 77.7 / 91.6%. Omitting the
flag leaves `fragments.fa` byte-identical to before the feature existed.

**`--capture-fraction` is capture *efficiency*, not output composition** — and it is
only consulted under `--solve-concentration`. It sets the
fraction of fragments carrying a probe's site that the probes pull down; BaitBench
back-solves the probe concentration achieving it (bisection on `ln [probe]`). It is
deliberately independent of library composition, so output composition emerges from
abundance × efficiency. This is what makes a dilution series titrate and keeps
`--distractor-fraction` meaningful above 0.5 (reviewer item 6 — the old quota model
capped the realized distractor fraction at `1 − capture_fraction`).

Realized yield, on-target fraction and enrichment are computed analytically and written
to `fragments.model_stats.tsv`; per-reference efficiency goes to
`fragments.retention.tsv`. `capture_rate` in `results.tsv` is 1.0 by construction —
`fragments.fa` is already the retained library — so use the `model_*` columns.

In `--simulate-mode simple`, every placed probe gets the same occupancy (`SIMPLE_DG = 0`),
so probe density still matters but ΔG and temperature do not. It is the null model
against which thermodynamic discrimination is measured.

### CT Score Support

Instead of `--distractor-fraction`, users can specify a qPCR CT (cycle threshold) score via `--ct`. The conversion is:

```
target_fraction = ct_baseline_fraction * (1 + efficiency)^(ct_baseline - ct)
distractor_fraction = 1 - target_fraction
```

- `--ct` and `--distractor-fraction` are mutually exclusive (enforced by clap)
- `--ct-baseline` (default 20.0) and `--ct-baseline-fraction` (default 0.01) set the one-point calibration
- `--ct-efficiency` (default 1.0 = 100%) sets the PCR amplification efficiency; typical real assays run at 0.90–0.98
- Default: CT 20 → 1% target (0.99 distractor), CT 25 → ~0.03% target, CT 30 → ~0.001% target (at 100% efficiency)
- If neither `--ct` nor `--distractor-fraction` is specified, defaults to distractor fraction 0.9

**Two-point calibration** (`--ct-calibration "CT1,FRAC1" "CT2,FRAC2"`): provide two (CT, target-fraction) reference points; the tool derives PCR efficiency automatically via `E = (f1/f2)^(1/(ct2-ct1)) - 1` and uses the first point as the baseline. Replaces `--ct-baseline`, `--ct-baseline-fraction`, and `--ct-efficiency` (all three are blocked when `--ct-calibration` is active). The derived efficiency is logged.

CT conversion logic lives in `src/main.rs`: `ct_to_distractor_fraction()`, `parse_calibration_point()`, `derive_calibration_params()`, `resolve_ct_params()`, `resolve_distractor_fraction()`.

### Sample Manifest

TSV format: `id<tab>weight` (weight optional, defaults to 1.0). In standard mode, all IDs must exist in the targets FASTA. In genome mode, IDs refer to genome sequences. Without `--sample`, all targets (or all genomes in genome mode) are treated as sample with weight 1.0.

### Sample-Target Map

Optional TSV format: `genome_id<tab>target_id` (one mapping per line, `#` comments). Links genome IDs to their corresponding target IDs. Supports one-to-one, one-to-many, and many-to-one relationships. If omitted, auto-linking matches genome IDs to target IDs by (1) exact name match or (2) prefix match where a target ID starts with `{genome_id}|` (e.g., genome `Bartonella_grahamii` auto-links to `Bartonella_grahamii|ompB`). Genome IDs with no matching target become "untargeted" — they generate fragments but aren't expected to produce reads mapping to any target. Errors if map references IDs not found in genomes or targets FASTA.

### Target Groups (`--groups`)

Optional TSV format: `seq_id<tab>group_name` (one mapping per line, `#` comments). Maps individual target sequence IDs to logical group names. When provided, all classification metrics (TP/FP/FN/TN) are computed at the group level: a group is detected if **any** of its member sequences has mapped reads.

**Use case**: Multiple variant sequences of the same organism (e.g., `West_Nile_virus_0001`, `_0002`, `_0003`) should be treated as one entity. Reads from any variant count as detecting the group.

Sequences not present in the groups file are treated as singleton groups (their own ID is the group name), so ungrouped sequences behave exactly as before.

### Distractor Groups (`--distractor-groups`)

Optional TSV format: `contig_id<tab>group_name`. By default (when omitted), all contigs from each `--distractors` FASTA file are automatically grouped by file stem (e.g., all contigs in `Aaegypti.fa` → group `"Aaegypti"`). This means FP_distractor / TN_distractor counts are at the file level, not per-contig.

Use `--distractor-groups` when multiple organisms are mixed into one FASTA file and you want per-organism distractor counting.

## Important Rules

- **Read `ARCHITECTURE.md` first.** Before exploring the codebase, read `ARCHITECTURE.md` for a complete map of every source file, its public types/functions, data flow between modules, and intermediate file formats. This avoids redundant exploration.
- **Keep `ARCHITECTURE.md` up to date.** After adding, removing, or modifying source files, structs, public functions, intermediate files, or report sections, update `ARCHITECTURE.md` to reflect the changes.
- **Always update documentation when making changes.** When adding, removing, or modifying any user-facing behavior, update the relevant files per the table below. The reference docs (`docs/reference/`) must be kept accurate on every change. How-to guides and tutorials should be reviewed for accuracy but may be deferred to the release checklist if the change is minor.

| Change type | Files to update |
|-------------|-----------------|
| New or modified CLI flag | `src/cli.rs` (help text) · `docs/reference/parameters.md` · `docs/reference/commands.md` · `README.md` Key Parameters table (if prominent) · `CLAUDE.md` (if flag affects pipeline flow) |
| New subcommand | `src/cli.rs` · `src/main.rs` · `docs/reference/commands.md` · `ARCHITECTURE.md` · `CLAUDE.md` pipeline overview · `README.md` |
| New or changed output column / file | `docs/reference/output-formats.md` · `docs/reference/reports.md` (if report section changes) · `ARCHITECTURE.md` |
| New metric or classification change | `docs/reference/output-formats.md` · `docs/explanation/metrics-and-classification.md` · `CLAUDE.md` Metrics Definitions |
| Pipeline flow change | `ARCHITECTURE.md` · `docs/explanation/pipeline-overview.md` · `CLAUDE.md` pipeline diagram |
| Thermodynamic model change | `docs/explanation/thermodynamic-scoring.md` · `CLAUDE.md` |
| CT score / calibration change | `docs/explanation/ct-scores.md` · `docs/reference/parameters.md` · `CLAUDE.md` CT Score Support |
| New report section | `docs/reference/reports.md` · `ARCHITECTURE.md` |
| New input file format | `docs/reference/input-formats.md` · `docs/reference/parameters.md` |

## Development Guidelines

### Environment Setup
```bash
conda activate baitbench
```
This ensures pandoc and other dependencies (R, blast) are available for report generation.

Cargo is located at `/Users/niel/.cargo/bin/cargo` — ensure it's on `PATH` before building.

### Building
```bash
cargo build --release
```

### Rust Conventions
- Modules in `src/` follow a commands/library split
- Each command module exposes an `execute()` function taking an args struct
- External tools (cd-hit-est, blastn for `xreact --aligner blast`) are called via `std::process::Command`; minimap2/rammap alignment is embedded in the binary
- FASTA operations are done natively in Rust (no seqtk dependency)
- Use `anyhow` for error handling, `log`/`env_logger` for logging
- Use `clap` derive macros for CLI argument definitions
- `--distractors` accepts multiple values via `num_args = 1..`

### R Scripts
- Located in `R/` directory
- `report.Rmd` is the parameterized RMarkdown template
- Uses ggplot2, dplyr, tidyr for visualization
- Called via `Rscript R/report.R --summary ... --detail ... --output ...`

### Report Conventions
When adding or modifying any RMarkdown report (`R/*.Rmd`):

- **Scalability guards**: Adapt visualizations and tables based on data size. Use tiered strategies:
  - **Small** (≤20 items): Full detail — named axis labels, `knitr::kable()` tables, per-item plots
  - **Medium** (21–100 items): Compressed — `DT::datatable()` with pagination/filtering, smaller axis text, limit faceted plots
  - **Large** (>100 items): Distribution-based — histograms/boxplots instead of per-item bars, omit individual detail plots, downsample data for rendering speed
  - Reference `R/probe_coverage.Rmd` as the canonical example of this pattern
- **Parameters under fold**: Every report must include a `<details><summary>Parameters</summary>` section showing the parameters used to generate the report and a reconstructed CLI command. Pass a `run_params.tsv` (3-column: `parameter`, `flag`, `value`) from the Rust side. Use the data-driven command reconstruction pattern from `R/report.Rmd`.
- **Interactive tables**: Use `DT::datatable()` for any table that could exceed ~20 rows. Always set `scrollX = TRUE` and a reasonable `pageLength`.
- **Self-contained HTML**: Always use `self_contained: true` in the YAML front matter so reports are portable single-file HTML.

### Testing Changes
```bash
# Build
cargo build --release

# Run with minimal example — thermodynamic mode (default)
./target/release/baitbench run \
  --targets examples/minimal/targets.fa \
  --distractors examples/minimal/distractors.fa \
  --probes examples/minimal/probes.fa \
  --num-fragments 1000 \
  --capture-fraction 0.5 \
  --seed 42 \
  --report none \
  --outdir test_results

# Run with simple mode (no TNN scoring)
./target/release/baitbench run \
  --targets examples/minimal/targets.fa \
  --distractors examples/minimal/distractors.fa \
  --probes examples/minimal/probes.fa \
  --num-fragments 1000 \
  --simulate-mode simple \
  --seed 42 \
  --report none \
  --outdir test_results_simple

# Run with sample manifest (subset of targets)
echo "target_virus_1" > /tmp/sample.tsv
./target/release/baitbench run \
  --targets examples/minimal/targets.fa \
  --distractors examples/minimal/distractors.fa \
  --probes examples/minimal/probes.fa \
  --sample /tmp/sample.tsv \
  --num-fragments 1000 \
  --seed 42 \
  --report none \
  --outdir test_results_sample

# Run with genomes mode (bacteria + virus mix)
# genomes.fa contains full genomes; targets.fa contains probe target subsequences
# sample-target-map links genome IDs to their target IDs
./target/release/baitbench run \
  --targets targets.fa \
  --distractors distractors.fa \
  --genomes genomes.fa \
  --sample-target-map mapping.tsv \
  --sample genome_id_1 genome_id_2 \
  --probes probes.fa \
  --num-fragments 1000 \
  --capture-fraction 0.6 \
  --hybridization-temperature 70 \
  --seed 42 \
  --report none \
  --outdir test_results_genomes

# Check outputs
cat test_results/*/results.tsv
cat test_results_sample/*/results.tsv
cat test_results_genomes/*/detected_detail.tsv
```

### Common Modifications

**Adding a new metric**: Edit `src/commands/metrics.rs`, update `calculate_metrics()` and the TSV/JSON output.

**Adding a new figure**: Add to `R/report.Rmd` or create a new R script in `R/`.

**Changing capture parameters**: The capture reaction is set by `--capture-fraction` (capture efficiency, back-solved to a probe concentration), `--background-retention` (non-specific carryover), `--hybridization-temperature` and `--salt-concentration` (both feed ΔG). `--probe-concentration` and `--min-overlap-frac` are hidden advanced overrides. See the Capture Model section above.

**Adding a new subcommand**: Add to `src/cli.rs` (clap definition), create `src/commands/new_cmd.rs`, wire into `main.rs`.

**Adding a new CLI flag (GUI)**: Add the corresponding input field in `gui/src/lib/views/RunView.svelte` — either in the main form or inside the `<AdvancedOptions>` block. The Rust GUI backend passes all args through as plain strings via a `HashMap<String, String>`, so no Rust changes to the GUI are needed. See the GUI section below for the full architecture.

**Modifying fragment generation**: Edit `src/sampling/thermo_sim.rs`. The window arithmetic lives in `sweep_retention`, which both the profile builder and the concentration solver share — change it in one place.

**Modifying sequencing**: Edit `src/commands/sequence.rs`. To add a new simulator: add a variant to `ReadSimulator` in `sequence.rs`, create a wrapper in `src/external/`, add profiles to `badread.rs` if needed, update `from_str()` and `execute()` dispatch, then add the new flag default in `main.rs`'s `Commands::Run` profile resolver.

**Changing paired-end behavior**: paired-end flows through `SequenceArgs.output_r2`, `FilterArgs.reads_r2`/`output_r2`, `MapArgs.reads_r2`, and `minimap2::map_reads`/`host_align`'s `reads_r2` parameter. All accept `Option<&Path>` — `None` is the default for non-PE mode.

## GUI (Tauri v2 + Svelte)

The `gui/` directory is a separate Tauri v2 + Svelte desktop app that wraps the CLI as a sidecar binary.

### GUI Development Workflow

```bash
cd gui

# First-time setup
make install          # npm install
make copy-sidecar     # cargo build --release + copy binary to src-tauri/binaries/

# Development (hot-reload frontend + Tauri window)
make dev

# Production build + package into dist-release/
make release
```

The sidecar binary must be rebuilt and copied any time the Rust CLI changes: `make copy-sidecar`.

### GUI Architecture

**View routing** (`src/App.svelte`): on mount, reads `conda_env_path` from the Tauri store (`settings.json`). If set → `RunView`; if missing → `SetupView`. After launching a pipeline → `LogView`.

**Three views:**
- `SetupView.svelte` — conda env picker; calls `detect_conda_envs` (auto-scans common paths) and `validate_conda_env` (checks for required binaries). Saves path to Tauri store on confirm.
- `RunView.svelte` — tool selector + form for all BaitBench subcommands. Builds a `PipelineConfig` object and calls `run_pipeline`. Add new CLI flags here only (no Rust changes needed).
- `LogView.svelte` — real-time log display via `listen('pipeline-log', ...)` events. Detects the report path in log output and calls `open_report` to open it in a new webview window.

**Shared state** (`src/lib/stores.ts`): `currentView`, `pipelineStatus`, `logLines`, `reportPath`, `condaEnvPath` — all Svelte writable stores.

**Tauri command layer** (`src-tauri/src/commands/`):
- `setup.rs` — `detect_conda_envs`, `validate_conda_env`
- `pipeline.rs` — `run_pipeline` (spawns sidecar with conda PATH prepended), `get_pipeline_status`, `cancel_pipeline`
- `report.rs` — `open_report` (opens HTML in a new webview window)

**Sidecar invocation**: `run_pipeline` prepends the conda env's bin directories to PATH (platform-aware: `bin/` on Unix, `Scripts/` + `Library/bin/` etc. on Windows), then spawns the `baitbench` sidecar with the subcommand and all flags as argv. stdout/stderr stream back as `pipeline-log` events.

### Adding a New Tauri Command

1. Add the `#[tauri::command]` function to the appropriate file in `src-tauri/src/commands/`
2. Register it in `src-tauri/src/lib.rs` inside `generate_handler![...]`
3. Call it from the frontend with `invoke('command_name', { args })` from `@tauri-apps/api/core`

### GUI Distribution

`.github/workflows/gui-release.yml` builds the GUI for macOS ARM64 (`macos-14`), macOS x64 (`macos-13`), and Windows (`windows-latest`) on push of a `v*` tag or manual dispatch. Each job compiles the CLI sidecar natively then runs `npm run tauri:build`. Artifacts (`.dmg`, `.msi`, `.exe`) are uploaded and attached to a GitHub Release.

## Dependencies

### External (installed via conda)
- cd-hit (sequence clustering, used by build-probes)
- badread >=0.6.0 (optional: `--read-simulator badread`). Rust since v0.5.0, so no Python needed; a standalone binary on PATH works. GPL-3.0, invoked as a subprocess — not linked, since BaitBench is MIT.
- blast (blastn + makeblastdb; only needed for `xreact --aligner blast`)
- R + ggplot2 + rmarkdown (report generation, optional)

Alignment is handled by the rammap library compiled into the BaitBench binary (no external minimap2 install required). The default `xreact` aligner is minimap2/rammap; `--aligner blast` is an opt-in, more-sensitive alternative for short/divergent homology that minimap2's minimizer seeding can miss.

### Rust (managed by Cargo)
- clap (CLI), anyhow (errors), serde/serde_json (serialization)
- rand/rand_distr (sampling), chrono (timestamps)
- log/env_logger (logging)
