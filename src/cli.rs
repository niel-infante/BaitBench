use clap::{Parser, Subcommand, ValueEnum};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "baitbench")]
#[command(about = "Probe capture efficiency testing via in-silico simulation")]
#[command(version)]
pub struct Cli {
    /// Enable verbose logging
    #[arg(short, long, global = true)]
    pub verbose: bool,

    #[command(subcommand)]
    pub command: Commands,
}

// `Run` carries every pipeline flag inline, so it is far larger than variants like
// `List { sam, output }`. Boxing it to equalise the variants would mean indirection on a
// value that is parsed exactly once at startup and then destructured — the lint is
// aimed at enums passed around in hot paths, which this is not.
#[allow(clippy::large_enum_variant)]
#[derive(Subcommand)]
pub enum Commands {
    /// Run the full pipeline
    Run {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Genome sequences FASTA for fragment generation (optional).
        /// When provided, fragments are generated from genomes instead of targets.
        /// Use for organisms where the genome is much larger than the target regions
        /// (e.g., bacteria with specific gene targets).
        #[arg(short, long)]
        genomes: Option<PathBuf>,

        /// Distractor sequences FASTA (can be specified multiple times)
        #[arg(short, long, num_args = 1..)]
        distractors: Vec<PathBuf>,

        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Sample targets: either a manifest TSV file path, or inline IDs with optional weights.
        /// Examples: --sample manifest.tsv | --sample t1 t2 t3 | --sample t1 t2 t3 5 t4
        /// Inline: IDs default to weight 1.0; a number after an ID sets that ID's weight.
        /// When --genomes is used, IDs refer to genome sequences instead of targets.
        #[arg(long, num_args = 1..)]
        sample: Option<Vec<String>>,

        /// Sample-to-target mapping TSV (optional, used with --genomes).
        /// Format: genome_id<tab>target_id (one mapping per line).
        /// Maps genome sequences to their target regions for metrics classification.
        /// Genomes with matching target IDs are auto-linked when this file is absent.
        #[arg(long)]
        sample_target_map: Option<PathBuf>,

        /// Target groups TSV (optional). Maps target sequence IDs to group names for
        /// group-level metrics. Format: seq_id<tab>group_name.
        /// When absent, each target sequence is its own group (standard behavior).
        #[arg(long)]
        groups: Option<PathBuf>,

        /// Distractor groups TSV (optional). Maps distractor contig IDs to group names.
        /// When absent, contigs from each --distractors FASTA file form one group
        /// named after the file stem (default behavior).
        #[arg(long)]
        distractor_groups: Option<PathBuf>,

        /// Host genome FASTA for filtering (optional)
        #[arg(long)]
        host_fasta: Option<PathBuf>,

        /// Run name (auto-generated if not specified)
        #[arg(long)]
        run_name: Option<String>,

        /// Number of fragments to simulate
        #[arg(short, long, default_value = "10000")]
        num_fragments: usize,

        /// Fraction of reads from distractors (0-1). Mutually exclusive with --ct.
        #[arg(long, conflicts_with = "ct")]
        distractor_fraction: Option<f64>,

        /// CT (cycle threshold) score to determine distractor fraction.
        /// Mutually exclusive with --distractor-fraction.
        /// Converts via: target_fraction = ct_baseline_fraction * 2^(ct_baseline - ct)
        #[arg(long, conflicts_with = "distractor_fraction")]
        ct: Option<f64>,

        /// CT baseline value (CT at which target fraction equals --ct-baseline-fraction)
        #[arg(long, default_value = "20.0", conflicts_with = "ct_calibration")]
        ct_baseline: f64,

        /// Target fraction at the baseline CT value
        #[arg(long, default_value = "0.01", conflicts_with = "ct_calibration")]
        ct_baseline_fraction: f64,

        /// PCR amplification efficiency (0.0–1.0). Only meaningful with --ct.
        /// 1.0 = 100% efficiency (perfect doubling per cycle). Typical values: 0.90–0.98.
        /// Mutually exclusive with --ct-calibration.
        #[arg(long, default_value = "1.0", conflicts_with = "ct_calibration")]
        ct_efficiency: f64,

        /// Two-point calibration for CT conversion. Provide exactly two "CT,fraction" strings.
        /// Derives PCR efficiency automatically; replaces --ct-baseline, --ct-baseline-fraction.
        /// Example: --ct-calibration "25.0,0.001" "30.0,0.00003"
        #[arg(long, num_args = 2, value_name = "CT,FRAC",
              conflicts_with_all = ["ct_efficiency", "ct_baseline", "ct_baseline_fraction"])]
        ct_calibration: Option<Vec<String>>,

        /// Random seed for reproducibility
        #[arg(short, long)]
        seed: Option<u64>,

        /// Simulation mode: thermodynamic (per-site occupancy from TNN ΔG) or simple
        /// (one shared occupancy for every placed probe, no temperature dependency)
        #[arg(long, default_value = "thermodynamic")]
        simulate_mode: SimulateMode,

        /// Aligner used to place probes on the reference for capture scoring.
        /// minimap2 is embedded and needs no install. blast (blastn-short) is markedly
        /// more sensitive for divergent probes — on a panel designed against relatives
        /// of the target it recovers probes minimizer seeding misses — at the cost of
        /// requiring BLAST+ on PATH. Probe density drives per-locus capture, so prefer
        /// blast when the panel and the sampled organism are not closely related.
        #[arg(long, value_enum, default_value = "seed-extend")]
        probe_aligner: ProbeAligner,

        /// Hybridization temperature in °C (only used with --simulate-mode thermodynamic)
        #[arg(long, default_value = "70.0")]
        hybridization_temperature: f64,

        // Hidden: advanced thermodynamics parameter; the 50 mM Na+ default is appropriate for
        // most hybridization capture protocols. Exposed via CLI for reproducibility.
        #[arg(long, default_value = "50.0", hide = true)]
        salt_concentration: f64,

        /// Probe chemistry: dna-dna (SantaLucia 1998) or rna-dna (Sugimoto 1995).
        /// Set rna-dna for baits made by in vitro transcription of an oligo pool.
        /// Hybrid stability is sequence-dependent rather than uniformly higher —
        /// purine-rich baits bind more tightly, pyrimidine-rich ones less — so scoring
        /// an RNA panel as DNA re-ranks probes, it does not just rescale them.
        #[arg(long, value_enum, default_value = "dna-dna")]
        duplex_chemistry: DuplexChemistryArg,

        /// Capture efficiency (0.0–1.0): the fraction of probe-bound fragments that
        /// survive wash and elution into the library.
        ///
        /// This is the scenario knob — how good, or bad, you expect the run to be. It
        /// stands in for everything unmeasured about the protocol: wash stringency,
        /// hybridisation time, elution losses. Pair it with --num-sequences, which
        /// sets how deeply you then look.
        ///
        /// It is a uniform multiplier on specific capture, so it changes how much is
        /// captured without reshaping relative capture between loci — that comes from
        /// probe density and ΔG. It is also not the on-target fraction of the reads:
        /// that emerges from abundance × efficiency, so a dilution series titrates and
        /// --distractor-fraction stays meaningful across its whole range.
        #[arg(long, default_value = "0.5")]
        capture_fraction: f64,

        /// Probability that a fragment overlapping no probe is retained anyway
        /// (default: 0.001).
        ///
        /// Washing is imperfect, and in a library that is mostly off-target this, not
        /// capture, supplies most of the background reads, and it sets how much
        /// enrichment the capture achieves.
        ///
        /// Only `--capture-fraction` divided by this is identifiable from read data —
        /// composition is unchanged if both are scaled together — so treat the pair as
        /// one knob. The default has never been calibrated against a measurement.
        #[arg(long)]
        background_retention: Option<f64>,

        /// Probe concentration driving occupancy, in the arbitrary units absorbed into
        /// the binding constant K. Defaults to a calibrated constant (e^-2).
        ///
        /// Deliberately fixed rather than back-solved from --capture-fraction: solving
        /// it per run lets the scalar re-centre around any change to the affinity
        /// basis, which makes per-locus capture insensitive to the thermodynamics.
        #[arg(long)]
        probe_concentration: Option<f64>,

        // Hidden: fraction of a probe's target site a fragment must carry before that
        // probe can capture it. A threshold standing in for partial-duplex
        // thermodynamics; see improvements/partial-duplex-capture.md.
        #[arg(long, default_value = "0.5", hide = true)]
        min_overlap_frac: f64,

        /// Pairs in the cooperative melting unit. 0 uses the whole duplex.
        ///
        /// A long duplex frays rather than melting as a unit, so its off-rate is set by
        /// the weakest local stretch. Using the whole duplex makes occupancy a step
        /// function in identity. The default of 10 is the canonical nucleation length
        /// and is where the fit to measured per-locus capture is best.
        #[arg(long, default_value = "10")]
        melting_window: usize,

        /// Cache probe placements at this path and reuse them on later runs.
        ///
        /// Placing a probe panel on a large reference is by far the slowest step of a
        /// simulation, and it depends only on the probes and the reference — not on
        /// abundance, temperature, salt or capture efficiency. A titration series,
        /// replicate set or parameter sweep over the same panel and genomes therefore
        /// recomputes an identical alignment every run.
        ///
        /// The file is written on the first run and reused afterwards. It is stamped
        /// with the probes file, reference file and aligner it came from, and is
        /// recomputed (with the reason logged) if any of those change.
        #[arg(long, value_name = "PATH")]
        probe_hits: Option<PathBuf>,

        /// Minimap2 preset for read mapping. Auto-selected when omitted:
        /// `sr` for perfect/art, `map-ont` for badread ont/ont-2020, `map-pb` for badread pacbio.
        #[arg(long)]
        minimap_preset: Option<String>,

        /// Minimap2 preset for host filtering. Auto-selected using the same rules as --minimap-preset.
        #[arg(long)]
        host_minimap_preset: Option<String>,

        /// Mean fragment length
        #[arg(long, default_value = "175")]
        fragment_length_mean: f64,

        /// Minimum fragment length
        #[arg(long, default_value = "150")]
        fragment_length_min: usize,

        /// Maximum fragment length
        #[arg(long, default_value = "200")]
        fragment_length_max: usize,

        /// Standard deviation of the fragment length distribution, in bases.
        ///
        /// Defaults to (max - min) / 6, which reads the min/max span as a +/-3 sigma
        /// interval. That is a guess about intent rather than a measurement, so set it
        /// explicitly when the library's real spread is known.
        #[arg(long)]
        fragment_length_sd: Option<f64>,

        /// Distinct molecules surviving capture — the library's complexity.
        ///
        /// Reads are then drawn from those molecules with replacement, so **PCR
        /// duplicates and jackpotting emerge** rather than being imposed. Omit for
        /// unlimited complexity, where every read is its own molecule and nothing
        /// duplicates.
        ///
        /// Duplicate rate is an outcome of depth over complexity, not an input: it
        /// follows `1 - (1 - e^(-N/M)) / (N/M)`. Measured on the Borrelia LOD series,
        /// complexity ran 702 molecules at s1E2 up to ~80,000 at Pos1, with duplicate
        /// rates of 15% to 92% as depth outran it.
        #[arg(long)]
        library_molecules: Option<usize>,

        /// Length scale (bp) for amplification bias toward short molecules: relative
        /// efficiency `exp(-length / scale)`. Omit to amplify every molecule equally.
        ///
        /// Only meaningful with `--library-molecules`. Motivated by a measured but
        /// mechanistically unexplained effect: across all 18 enriched D6331 runs the
        /// library is ~5x shorter than the non-enriched arm (0.9-1.9 kb against
        /// 5.5-6.1 kb). Post-capture PCR favouring short templates is the usual
        /// explanation, but a size-selection step is indistinguishable in that data.
        #[arg(long)]
        amplification_length_scale: Option<f64>,

        /// Shape of the fragment length distribution: `normal` or `lognormal`.
        ///
        /// Sonication and enzymatic fragmentation give right-skewed lengths, which a
        /// Normal cannot represent — it is symmetric, so matching a long upper tail
        /// forces an equally long lower one. Either shape is truncated to
        /// [min, max] by redrawing, not by clamping to the bounds.
        #[arg(long, default_value = "normal")]
        fragment_length_distribution: String,

        /// Sequencing read length in bp. Used by `perfect` (trim) and `art` (--read_len).
        /// Not applicable for `badread` (read length is determined by the error model and fragment length).
        #[arg(long, default_value = "120")]
        read_length: usize,

        /// Number of sequences to sample in sequencing step (with replacement). If not specified, all captured fragments become reads.
        #[arg(long)]
        num_sequences: Option<usize>,

        /// Read simulator: `perfect` (trim, no errors), `art` (Illumina via ART-modern),
        /// `badread` (long reads — ONT or PacBio CLR).
        #[arg(long, default_value = "perfect")]
        read_simulator: String,

        /// Sequencer profile / chemistry model. Required when --read-simulator is `art` or `badread`.
        /// For `art`: ART-modern built-in profile (e.g. HiSeq2500_150bp, MiSeq_250bp).
        ///   Run `art_modern --list-profiles` for available options.
        /// For `badread`: ont (R10.4.1/Kit14, nanopore2023) | ont-2020 (R9.4.1, nanopore2020) | pacbio (CLR, pacbio2016).
        ///   Default: ont.
        #[arg(long)]
        sequencer_profile: Option<String>,

        /// Coverage depth per fragment for `art` and `badread` simulators.
        /// With `badread`, depth=1 produces ~1 read per captured fragment.
        #[arg(long, default_value = "1.0")]
        coverage_depth: f64,

        /// Enable paired-end sequencing output (art only).
        /// Produces reads_R1.fa and reads_R2.fa instead of reads.fa.
        #[arg(long)]
        paired_end: bool,

        /// Mean insert size for paired-end sequencing (art + --paired-end only).
        #[arg(long, default_value = "200")]
        pe_frag_len_mean: usize,

        /// Insert size standard deviation for paired-end sequencing (art + --paired-end only).
        #[arg(long, default_value = "50")]
        pe_frag_len_sd: usize,

        /// Output format for reads: fasta (default, quality scores discarded) or fastq (preserves quality).
        /// For the `perfect` simulator, fastq uses dummy Q40 quality for all bases.
        #[arg(long, default_value = "fasta")]
        output_format: OutputFormat,

        /// Override badread read length mean (bp). Defaults to profile value: 9000 (ont/ont-2020), 15000 (pacbio).
        #[arg(long)]
        long_read_length_mean: Option<usize>,

        /// Override badread read length standard deviation (bp). Defaults to profile value: 7000 (ont/ont-2020), 13000 (pacbio).
        #[arg(long)]
        long_read_length_sd: Option<usize>,

        /// Read identity distribution for `--read-simulator badread`, as badread's
        /// `mean,max,stdev` (beta) or `mean,stdev` (normal qscore).
        ///
        /// Identity is a separate axis from the error model: the model shapes what kind
        /// of errors appear, this sets how many. Badread's own default is `95,99,2.5`,
        /// so without this a PacBio simulation runs at CLR-grade accuracy whatever
        /// error model is selected. The `pacbio-hifi` profile defaults to
        /// `99.5,100,1.5`; set this to match a specific run's measured distribution.
        #[arg(long)]
        read_identity: Option<String>,

        /// badread glitch simulation: "rate,size,skips" (e.g. "10000,100,25"). When absent, badread uses its default.
        #[arg(long)]
        badread_glitches: Option<String>,

        /// Percentage of badread reads that are junk sequence (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_junk_reads: Option<f64>,

        /// Percentage of badread reads that are random-looking noise (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_random_reads: Option<f64>,

        /// Percentage of badread reads that are chimeric (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_chimeras: Option<f64>,

        /// Output directory
        #[arg(short, long, default_value = "./results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Number of threads for alignment and external tools.
        ///
        /// The default of 1 leaves most machines idle. Probe placement
        /// (`--probe-aligner seed-extend`, the default) is the dominant cost of a large
        /// run and scales close to linearly, so raise this to your core count for
        /// anything beyond a small example.
        #[arg(long, default_value = "1")]
        threads: usize,

        /// Enable species-level identification after metrics (genome mode only, requires --sample-target-map).
        /// Calls species PRESENT/ABSENT/AMBIGUOUS based on multi-target detection patterns.
        #[arg(long)]
        identify: bool,

        /// Minimum sequence identity % to consider targets "similar" for species identification
        #[arg(long, default_value = "90.0")]
        identity_threshold: f64,

        /// Minimum unique targets detected to call a species PRESENT
        #[arg(long, default_value = "1")]
        min_unique_targets: usize,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after pipeline completes, keeping only report inputs and final outputs
        #[arg(long)]
        cleanup: bool,
    },

    /// Combine target and distractor FASTAs, generate weights
    Prepare {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Genome sequences FASTA for fragment generation (optional)
        #[arg(short, long)]
        genomes: Option<PathBuf>,

        /// Distractor sequences FASTA (can be specified multiple times)
        #[arg(short, long, num_args = 1..)]
        distractors: Vec<PathBuf>,

        /// Sample targets: either a manifest TSV file path, or inline IDs with optional weights.
        /// Examples: --sample manifest.tsv | --sample t1 t2 t3 | --sample t1 t2 t3 5 t4
        /// When --genomes is used, IDs refer to genome sequences instead of targets.
        #[arg(long, num_args = 1..)]
        sample: Option<Vec<String>>,

        /// Sample-to-target mapping TSV (optional, used with --genomes)
        #[arg(long)]
        sample_target_map: Option<PathBuf>,

        /// Target groups TSV (optional). Maps target sequence IDs to group names for
        /// group-level metrics. Format: seq_id<tab>group_name.
        #[arg(long)]
        groups: Option<PathBuf>,

        /// Distractor groups TSV (optional). Maps distractor contig IDs to group names.
        /// When absent, contigs from each --distractors FASTA file form one group
        /// named after the file stem.
        #[arg(long)]
        distractor_groups: Option<PathBuf>,

        /// Fraction of reads from distractors (0-1). Mutually exclusive with --ct.
        #[arg(short = 'f', long, conflicts_with = "ct")]
        distractor_fraction: Option<f64>,

        /// CT (cycle threshold) score to determine distractor fraction.
        /// Mutually exclusive with --distractor-fraction.
        #[arg(long, conflicts_with = "distractor_fraction")]
        ct: Option<f64>,

        /// CT baseline value (CT at which target fraction equals --ct-baseline-fraction)
        #[arg(long, default_value = "20.0", conflicts_with = "ct_calibration")]
        ct_baseline: f64,

        /// Target fraction at the baseline CT value
        #[arg(long, default_value = "0.01", conflicts_with = "ct_calibration")]
        ct_baseline_fraction: f64,

        /// PCR amplification efficiency (0.0–1.0). Only meaningful with --ct.
        /// 1.0 = 100% efficiency (perfect doubling per cycle). Typical values: 0.90–0.98.
        /// Mutually exclusive with --ct-calibration.
        #[arg(long, default_value = "1.0", conflicts_with = "ct_calibration")]
        ct_efficiency: f64,

        /// Two-point calibration for CT conversion. Provide exactly two "CT,fraction" strings.
        /// Derives PCR efficiency automatically; replaces --ct-baseline, --ct-baseline-fraction.
        /// Example: --ct-calibration "25.0,0.001" "30.0,0.00003"
        #[arg(long, num_args = 2, value_name = "CT,FRAC",
              conflicts_with_all = ["ct_efficiency", "ct_baseline", "ct_baseline_fraction"])]
        ct_calibration: Option<Vec<String>>,

        /// Output directory
        #[arg(short, long, default_value = ".")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,
    },

    /// Simulate probe-biased fragments using thermodynamic or simple weighting.
    /// Aligns probes to the reference, scores each binding site, and generates
    /// fragments by per-fragment retention: each fragment is kept with probability
    /// 1 - (1 - background) * prod(1 - occupancy) over the probes overlapping it, so
    /// output composition emerges from abundance x capture efficiency.
    Simulate {
        /// Combined reference FASTA
        #[arg(short, long)]
        reference: PathBuf,

        /// Weights file
        #[arg(short, long)]
        weights: PathBuf,

        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Number of fragments to generate
        #[arg(short, long)]
        num_fragments: usize,

        /// Capture efficiency (0.0–1.0): the fraction of probe-bound fragments that
        /// survive wash and elution into the library.
        ///
        /// This is the scenario knob — how good, or bad, you expect the run to be. It
        /// stands in for everything unmeasured about the protocol: wash stringency,
        /// hybridisation time, elution losses. Pair it with --num-sequences, which
        /// sets how deeply you then look.
        ///
        /// It is a uniform multiplier on specific capture, so it changes how much is
        /// captured without reshaping relative capture between loci — that comes from
        /// probe density and ΔG. It is also not the on-target fraction of the reads:
        /// that emerges from abundance × efficiency, so a dilution series titrates and
        /// --distractor-fraction stays meaningful across its whole range.
        #[arg(long, default_value = "0.5")]
        capture_fraction: f64,

        /// Probability that a fragment overlapping no probe is retained anyway
        /// (default: 0.001).
        ///
        /// Washing is imperfect, and in a library that is mostly off-target this, not
        /// capture, supplies most of the background reads, and it sets how much
        /// enrichment the capture achieves.
        ///
        /// Only `--capture-fraction` divided by this is identifiable from read data —
        /// composition is unchanged if both are scaled together — so treat the pair as
        /// one knob. The default has never been calibrated against a measurement.
        #[arg(long)]
        background_retention: Option<f64>,

        /// Probe concentration driving occupancy, in the arbitrary units absorbed into
        /// the binding constant K. Defaults to a calibrated constant (e^-2).
        ///
        /// Deliberately fixed rather than back-solved from --capture-fraction: solving
        /// it per run lets the scalar re-centre around any change to the affinity
        /// basis, which makes per-locus capture insensitive to the thermodynamics.
        #[arg(long)]
        probe_concentration: Option<f64>,

        // Hidden: fraction of a probe's target site a fragment must carry before that
        // probe can capture it. A threshold standing in for partial-duplex
        // thermodynamics; see improvements/partial-duplex-capture.md.
        #[arg(long, default_value = "0.5", hide = true)]
        min_overlap_frac: f64,

        /// Pairs in the cooperative melting unit. 0 uses the whole duplex.
        ///
        /// A long duplex frays rather than melting as a unit, so its off-rate is set by
        /// the weakest local stretch. Using the whole duplex makes occupancy a step
        /// function in identity. The default of 10 is the canonical nucleation length
        /// and is where the fit to measured per-locus capture is best.
        #[arg(long, default_value = "10")]
        melting_window: usize,

        /// Cache probe placements at this path and reuse them on later runs.
        ///
        /// Placing a probe panel on a large reference is by far the slowest step of a
        /// simulation, and it depends only on the probes and the reference — not on
        /// abundance, temperature, salt or capture efficiency. A titration series,
        /// replicate set or parameter sweep over the same panel and genomes therefore
        /// recomputes an identical alignment every run.
        ///
        /// The file is written on the first run and reused afterwards. It is stamped
        /// with the probes file, reference file and aligner it came from, and is
        /// recomputed (with the reason logged) if any of those change.
        #[arg(long, value_name = "PATH")]
        probe_hits: Option<PathBuf>,

        /// Simulation mode: thermodynamic (per-site occupancy from TNN ΔG) or simple
        /// (one shared occupancy for every placed probe, no temperature dependency)
        #[arg(long, default_value = "thermodynamic")]
        simulate_mode: SimulateMode,

        /// Aligner used to place probes on the reference for capture scoring.
        /// minimap2 is embedded and needs no install. blast (blastn-short) is markedly
        /// more sensitive for divergent probes — on a panel designed against relatives
        /// of the target it recovers probes minimizer seeding misses — at the cost of
        /// requiring BLAST+ on PATH. Probe density drives per-locus capture, so prefer
        /// blast when the panel and the sampled organism are not closely related.
        #[arg(long, value_enum, default_value = "seed-extend")]
        probe_aligner: ProbeAligner,

        /// Hybridization temperature in °C (only used with --simulate-mode thermodynamic)
        #[arg(long, default_value = "70.0")]
        hybridization_temperature: f64,

        // Hidden: advanced thermodynamics parameter; the 50 mM Na+ default is appropriate for
        // most hybridization capture protocols. Exposed via CLI for reproducibility.
        #[arg(long, default_value = "50.0", hide = true)]
        salt_concentration: f64,

        /// Probe chemistry: dna-dna (SantaLucia 1998) or rna-dna (Sugimoto 1995).
        /// Set rna-dna for baits made by in vitro transcription of an oligo pool.
        /// Hybrid stability is sequence-dependent rather than uniformly higher —
        /// purine-rich baits bind more tightly, pyrimidine-rich ones less — so scoring
        /// an RNA panel as DNA re-ranks probes, it does not just rescale them.
        #[arg(long, value_enum, default_value = "dna-dna")]
        duplex_chemistry: DuplexChemistryArg,

        /// Random seed
        #[arg(short, long)]
        seed: Option<u64>,

        /// Output FASTA file
        #[arg(short, long)]
        output: PathBuf,

        /// Mean fragment length
        #[arg(long, default_value = "175")]
        fragment_length_mean: f64,

        /// Minimum fragment length
        #[arg(long, default_value = "150")]
        fragment_length_min: usize,

        /// Maximum fragment length
        #[arg(long, default_value = "200")]
        fragment_length_max: usize,

        /// Standard deviation of the fragment length distribution, in bases.
        ///
        /// Defaults to (max - min) / 6, which reads the min/max span as a +/-3 sigma
        /// interval. That is a guess about intent rather than a measurement, so set it
        /// explicitly when the library's real spread is known.
        #[arg(long)]
        fragment_length_sd: Option<f64>,

        /// Distinct molecules surviving capture — the library's complexity.
        ///
        /// Reads are then drawn from those molecules with replacement, so **PCR
        /// duplicates and jackpotting emerge** rather than being imposed. Omit for
        /// unlimited complexity, where every read is its own molecule and nothing
        /// duplicates.
        ///
        /// Duplicate rate is an outcome of depth over complexity, not an input: it
        /// follows `1 - (1 - e^(-N/M)) / (N/M)`. Measured on the Borrelia LOD series,
        /// complexity ran 702 molecules at s1E2 up to ~80,000 at Pos1, with duplicate
        /// rates of 15% to 92% as depth outran it.
        #[arg(long)]
        library_molecules: Option<usize>,

        /// Length scale (bp) for amplification bias toward short molecules: relative
        /// efficiency `exp(-length / scale)`. Omit to amplify every molecule equally.
        ///
        /// Only meaningful with `--library-molecules`. Motivated by a measured but
        /// mechanistically unexplained effect: across all 18 enriched D6331 runs the
        /// library is ~5x shorter than the non-enriched arm (0.9-1.9 kb against
        /// 5.5-6.1 kb). Post-capture PCR favouring short templates is the usual
        /// explanation, but a size-selection step is indistinguishable in that data.
        #[arg(long)]
        amplification_length_scale: Option<f64>,

        /// Shape of the fragment length distribution: `normal` or `lognormal`.
        ///
        /// Sonication and enzymatic fragmentation give right-skewed lengths, which a
        /// Normal cannot represent — it is symmetric, so matching a long upper tail
        /// forces an equally long lower one. Either shape is truncated to
        /// [min, max] by redrawing, not by clamping to the bounds.
        #[arg(long, default_value = "normal")]
        fragment_length_distribution: String,

        /// Number of threads for probe alignment.
        ///
        /// The default of 1 leaves most machines idle. Probe placement is the dominant
        /// cost here and scales close to linearly, so raise this to your core count for
        /// anything beyond a small example.
        #[arg(long, default_value = "1")]
        threads: usize,
    },

    /// Simulate sequencing of captured fragments
    Sequence {
        /// Input captured fragments FASTA
        #[arg(short, long)]
        input: PathBuf,

        /// Output reads FASTA (R1 for paired-end)
        #[arg(short, long)]
        output: PathBuf,

        /// Output R2 reads FASTA (paired-end only)
        #[arg(long)]
        output_r2: Option<PathBuf>,

        /// Read length in bp. Used by `perfect` and `art`. Not applicable for `badread`.
        #[arg(long, default_value = "120")]
        read_length: usize,

        /// Number of sequences to sample (with replacement). If not specified, all fragments pass through.
        #[arg(long)]
        num_sequences: Option<usize>,

        /// Random seed for sampling reproducibility
        #[arg(short, long)]
        seed: Option<u64>,

        /// Read simulator: `perfect` (trim, no errors), `art` (Illumina), `badread` (long reads).
        #[arg(long, default_value = "perfect")]
        read_simulator: String,

        /// Sequencer profile / chemistry model (required for art and badread).
        /// For `badread`: ont | ont-2020 | pacbio. Default: ont.
        #[arg(long)]
        sequencer_profile: Option<String>,

        /// Coverage depth per fragment (art/badread only).
        #[arg(long, default_value = "1.0")]
        coverage_depth: f64,

        /// Parallelism for art_modern (art only, maps to its `--parallel`). Left at art_modern's
        /// own default (all CPUs) this can divide coverage-depth across threads/strands and
        /// silently drop short-fragment output to 0 reads; pin it explicitly instead.
        #[arg(long, default_value = "1")]
        threads: usize,

        /// Enable paired-end output (art only).
        #[arg(long)]
        paired_end: bool,

        /// Mean insert size for paired-end (art + --paired-end only).
        #[arg(long, default_value = "200")]
        pe_frag_len_mean: usize,

        /// Insert size standard deviation for paired-end (art + --paired-end only).
        #[arg(long, default_value = "50")]
        pe_frag_len_sd: usize,

        /// Output format: fasta (default, quality scores discarded) or fastq (preserves quality).
        /// For the `perfect` simulator, fastq uses dummy Q40 quality for all bases.
        #[arg(long, default_value = "fasta")]
        output_format: OutputFormat,

        /// Override badread read length mean (bp). Defaults to profile value: 9000 (ont/ont-2020), 15000 (pacbio).
        #[arg(long)]
        long_read_length_mean: Option<usize>,

        /// Override badread read length standard deviation (bp). Defaults to profile value: 7000 (ont/ont-2020), 13000 (pacbio).
        #[arg(long)]
        long_read_length_sd: Option<usize>,

        /// Read identity distribution for `--read-simulator badread`, as badread's
        /// `mean,max,stdev` (beta) or `mean,stdev` (normal qscore).
        ///
        /// Identity is a separate axis from the error model: the model shapes what kind
        /// of errors appear, this sets how many. Badread's own default is `95,99,2.5`,
        /// so without this a PacBio simulation runs at CLR-grade accuracy whatever
        /// error model is selected. The `pacbio-hifi` profile defaults to
        /// `99.5,100,1.5`; set this to match a specific run's measured distribution.
        #[arg(long)]
        read_identity: Option<String>,

        /// badread glitch simulation: "rate,size,skips" (e.g. "10000,100,25"). When absent, badread uses its default.
        #[arg(long)]
        badread_glitches: Option<String>,

        /// Percentage of badread reads that are junk sequence (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_junk_reads: Option<f64>,

        /// Percentage of badread reads that are random-looking noise (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_random_reads: Option<f64>,

        /// Percentage of badread reads that are chimeric (0–100). When absent, badread uses its default (1%).
        #[arg(long)]
        badread_chimeras: Option<f64>,
    },

    /// Filter out host reads by aligning against a host/background genome
    Filter {
        /// Host genome FASTA
        #[arg(long)]
        host: PathBuf,

        /// Reads FASTA
        #[arg(short, long)]
        reads: PathBuf,

        /// Minimap2 preset
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Output filtered reads FASTA
        #[arg(short, long)]
        output: PathBuf,

        /// Log file
        #[arg(long, default_value = "host_filter.log")]
        log_file: PathBuf,

        /// Number of threads for the host alignment.
        ///
        /// Aligning reads against a host genome is embarrassingly parallel, so raise
        /// this to your core count for anything beyond a small example.
        #[arg(long, default_value = "1")]
        threads: usize,
    },

    /// Map reads back to reference
    Map {
        /// Reference FASTA
        #[arg(short, long)]
        reference: PathBuf,

        /// Reads FASTA
        #[arg(long)]
        reads: PathBuf,

        /// Minimap2 preset
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Output SAM file
        #[arg(short, long)]
        output: PathBuf,

        /// Log file
        #[arg(long, default_value = "mapping.log")]
        log_file: PathBuf,

        /// Number of threads for read mapping.
        ///
        /// Mapping is embarrassingly parallel and is the dominant cost of a pipeline
        /// run once probe placements are cached, so raise this to your core count for
        /// anything beyond a small example.
        #[arg(long, default_value = "1")]
        threads: usize,
    },

    /// Generate detection list from SAM file
    List {
        /// Input SAM file
        #[arg(short, long)]
        sam: PathBuf,

        /// Output detection list
        #[arg(short, long)]
        output: PathBuf,
    },

    /// Calculate TP/FP/FN/TN metrics
    Metrics {
        /// Targets ID file
        #[arg(long)]
        targets: PathBuf,

        /// Distractors ID file
        #[arg(long)]
        distractors: PathBuf,

        /// Sample ID file (subset of targets present in sample)
        #[arg(long)]
        sample: PathBuf,

        /// Detection list file
        #[arg(long)]
        detected: PathBuf,

        /// Generated fragments FASTA
        #[arg(long)]
        fragments: PathBuf,

        /// Captured fragments FASTA
        #[arg(long)]
        captured: PathBuf,

        /// Mapped reads SAM file
        #[arg(long)]
        sam: PathBuf,

        /// Run name
        #[arg(long)]
        run_name: String,

        /// Number of fragments requested
        #[arg(long)]
        num_fragments: usize,

        /// Random seed used
        #[arg(long, default_value = "NA")]
        seed: String,

        /// Output summary TSV
        #[arg(long)]
        output_summary: PathBuf,

        /// Output detail TSV
        #[arg(long)]
        output_detail: PathBuf,

        /// Output JSON (optional)
        #[arg(long)]
        output_json: Option<PathBuf>,

        /// Output per-position coverage TSV (optional)
        #[arg(long)]
        output_coverage: Option<PathBuf>,

        /// Number of reads after sequencing step (for pipeline flow tracking)
        #[arg(long)]
        reads_sequenced: Option<usize>,

        /// Number of reads after host filtering (for pipeline flow tracking)
        #[arg(long)]
        reads_after_filter: Option<usize>,

        /// Target groups TSV (optional). Maps target sequence IDs to group names for
        /// group-level metrics. Format: seq_id<tab>group_name.
        #[arg(long)]
        target_groups: Option<PathBuf>,

        /// Distractor groups TSV (optional). Maps distractor contig IDs to group names.
        #[arg(long)]
        distractor_groups: Option<PathBuf>,
    },

    /// Analyze probe tiling and coverage across target sequences (probe design QC)
    ProbeCoverage {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Output directory
        #[arg(short, long, default_value = "./probe_coverage")]
        outdir: PathBuf,

        /// Minimap2 alignment preset
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Proximity distance (bp) for pull-down zone metric
        #[arg(long, default_value = "50")]
        proximity: usize,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion, keeping only report inputs and final outputs
        #[arg(long)]
        cleanup: bool,
    },

    /// Generate HTML report with ggplot2 figures
    Report {
        /// Summary TSV file (results.tsv)
        #[arg(long)]
        summary: PathBuf,

        /// Detail TSV file (detected_detail.tsv)
        #[arg(long)]
        detail: PathBuf,

        /// Run parameters file (run_params.tsv)
        #[arg(long)]
        params: PathBuf,

        /// Coverage profile TSV (optional, for coverage plots)
        #[arg(long)]
        coverage: Option<PathBuf>,

        /// Run name
        #[arg(long, default_value = "BaitBench Run")]
        run_name: String,

        /// Output file (HTML for full mode, RMarkdown for rmd mode)
        #[arg(short, long)]
        output: PathBuf,

        /// Report output mode: full (HTML report), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,
    },

    /// Analyze probe cross-reactivity against genomes or other probes
    Xreact {
        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Reference genome FASTA(s) to check cross-reactivity against (can be specified multiple times)
        #[arg(long, num_args = 1..)]
        against: Option<Vec<PathBuf>>,

        /// Check probe-vs-probe cross-reactivity (self-hits excluded)
        #[arg(long = "self")]
        self_mode: bool,

        /// Minimum homology percentage to report (matching_bases / probe_length * 100)
        #[arg(long, default_value = "80.0")]
        threshold: f64,

        /// Alignment backend. minimap2 (default) is fast and embedded (no external install).
        /// blast uses blastn-short and can find weaker/shorter homology that minimap2's
        /// minimizer seeding misses, at the cost of speed; requires blastn + makeblastdb on PATH.
        #[arg(long, default_value = "minimap2")]
        aligner: Aligner,

        /// Minimap2 alignment preset (--aligner minimap2 only)
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Number of threads for blastn search (--aligner blast only). Defaults to all cores.
        #[arg(long)]
        threads: Option<usize>,

        /// Output directory
        #[arg(short, long, default_value = "./xreact_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion, keeping only report inputs and final outputs
        #[arg(long)]
        cleanup: bool,
    },

    /// Assess target panel discriminability for species-level identification
    PanelQc {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Sample-to-target mapping TSV (genome_id<tab>target_id).
        /// Maps species/genome IDs to their target regions.
        #[arg(long)]
        sample_target_map: PathBuf,

        /// Minimum sequence identity percentage to consider two targets "similar"
        #[arg(long, default_value = "90.0")]
        identity_threshold: f64,

        /// Minimap2 alignment preset for target-vs-target comparison
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Output directory
        #[arg(short, long, default_value = "./panel_qc_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion
        #[arg(long)]
        cleanup: bool,
    },

    /// Call species presence/absence from multi-target detection patterns
    Identify {
        /// Detected detail TSV from metrics step (detected_detail.tsv)
        #[arg(long)]
        detected_detail: PathBuf,

        /// Sample-to-target mapping TSV (genome_id<tab>target_id)
        #[arg(long)]
        sample_target_map: PathBuf,

        /// Pre-computed target similarity TSV (from panel-qc). If not provided, --targets is required.
        #[arg(long)]
        target_similarity: Option<PathBuf>,

        /// Target sequences FASTA (used to compute similarity on-the-fly if --target-similarity not provided)
        #[arg(short, long)]
        targets: Option<PathBuf>,

        /// Minimum sequence identity percentage for target similarity (when computing on-the-fly)
        #[arg(long, default_value = "90.0")]
        identity_threshold: f64,

        /// Minimap2 alignment preset (when computing similarity on-the-fly)
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Minimum unique targets detected to call a species PRESENT
        #[arg(long, default_value = "1")]
        min_unique_targets: usize,

        /// Output directory
        #[arg(short, long, default_value = "./identify_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,
    },

    /// Build a probe set from target sequences (collapse, tile, filter, deduplicate)
    /// and optionally assess probe quality (coverage + cross-reactivity)
    BuildProbes {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Probe construction method
        #[arg(long, default_value = "tile")]
        method: ProbeMethod,

        /// Probe length in bp
        #[arg(long, default_value = "120")]
        probe_length: usize,

        /// Step from the end of each probe before starting the next one.
        /// Negative = overlap (default -60 gives 60bp overlap), 0 = perfectly tiled,
        /// positive = gap between probes. Only used with --method tile.
        #[arg(long, default_value = "-60", allow_hyphen_values = true)]
        step: i64,

        /// Step (stride) between candidate probes during tiling. Used with --method catch-lite
        /// and --method catch. Smaller values generate more candidates and typically fewer final probes.
        #[arg(long, default_value = "60")]
        catch_probe_stride: usize,

        /// Maximum Hamming-distance mismatches allowed for a probe to cover a target window.
        /// Used with --method catch-lite and --method catch.
        #[arg(long, default_value = "5")]
        catch_mismatches: usize,

        /// Extend the covered interval by this many bp on each side of a probe match.
        /// Used with --method catch-lite and --method catch.
        #[arg(long, default_value = "0")]
        catch_extension: usize,

        /// Minimum fraction of each target sequence that must be covered.
        /// Used with --method catch-lite and --method catch.
        #[arg(long, default_value = "1.0")]
        catch_coverage: f64,

        /// Jaccard similarity threshold for MinHash near-duplicate removal of candidate probes;
        /// 0.0 disables. Used with --method catch-lite and --method catch.
        #[arg(long, default_value = "0.6")]
        catch_minhash_threshold: f64,

        /// Orientations that count as coverage. forward matches CATCH (comparable panel
        /// sizes); both also credits reverse-complement matches, which suits double-stranded
        /// capture but not single-stranded (RNA) targets. Used with --method catch-lite only.
        #[arg(long, value_enum, default_value = "forward")]
        catch_strand: ProbeStrand,

        /// Minimum GC fraction to keep a probe (0-1)
        #[arg(long, default_value = "0.20")]
        min_gc: f64,

        /// Maximum GC fraction to keep a probe (0-1)
        #[arg(long, default_value = "0.80")]
        max_gc: f64,

        /// Maximum fraction of ambiguous (N) bases allowed in a target sequence (0-1).
        /// Sequences exceeding this threshold are removed before probe construction.
        #[arg(long, default_value = "0.05")]
        max_n_frac: f64,

        /// Replace N bases in designed probes with a non-N base (T preferred;
        /// falls back to A, C, or G if T would be immediately adjacent to an existing T).
        #[arg(long)]
        no_n_in_probes: bool,

        /// DUST score threshold for low-complexity filtering (Morgulis et al. 2006)
        #[arg(long, default_value = "2.0")]
        dust_threshold: f64,

        /// DUST window size in bases for low-complexity filtering
        #[arg(long, default_value = "64")]
        dust_window: usize,

        /// Maximum fraction of bases masked by DUST to keep a probe (0-1).
        /// Probes exceeding this fraction of low-complexity bases are removed.
        /// Set to 1.0 to disable complexity filtering.
        #[arg(long, default_value = "0.25")]
        max_masked_frac: f64,

        /// cd-hit-est identity threshold for initial target collapse
        #[arg(long, default_value = "0.95")]
        collapse_threshold: f64,

        /// cd-hit-est identity threshold for final probe deduplication
        #[arg(long, default_value = "0.95")]
        dedup_threshold: f64,

        /// Number of threads for cd-hit-est
        #[arg(long, default_value = "5")]
        threads: usize,

        /// Genome FASTA(s) for cross-reactivity checking during assessment (can be specified multiple times)
        #[arg(short, long, num_args = 1..)]
        genomes: Option<Vec<PathBuf>>,

        /// Minimum homology percentage for cross-reactivity detection during assessment
        #[arg(long, default_value = "80.0")]
        threshold: f64,

        /// Alignment backend for the assessment's cross-reactivity step. minimap2 (default) is
        /// fast and embedded (no external install). blast uses blastn-short and can find
        /// weaker/shorter homology that minimap2's minimizer seeding misses, at the cost of
        /// speed; requires blastn + makeblastdb on PATH. Uses --threads.
        #[arg(long, default_value = "minimap2")]
        aligner: Aligner,

        /// Minimap2 alignment preset for assessment steps
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Proximity distance (bp) for pull-down zone metric in coverage assessment
        #[arg(long, default_value = "50")]
        proximity: usize,

        /// Skip the probe assessment step (coverage + cross-reactivity analysis)
        #[arg(long)]
        skip_assess: bool,

        /// Output directory
        #[arg(short, long, default_value = "./build_probes_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion
        #[arg(long)]
        cleanup: bool,

        /// 1X coverage threshold (%) below which targets are re-analyzed in refinement iterations (assessment step)
        #[arg(long, default_value = "80.0")]
        refine_threshold: f64,

        /// Number of refinement iterations: re-run probe coverage on low-coverage targets N times (assessment step)
        #[arg(long, conflicts_with = "refine_until_stable")]
        refine_iterations: Option<usize>,

        /// Repeat refinement until no targets remain below --refine-threshold or set stabilizes (assessment step)
        #[arg(long, conflicts_with = "refine_iterations")]
        refine_until_stable: bool,

        /// Maximum Hamming distance for a bait to cover a reference window (only used with --method syotti-lite)
        #[arg(long, default_value = "40")]
        syotti_mismatches: usize,

        /// Seed length (k-mer size) for the syotti approximate search (only used with --method syotti-lite)
        #[arg(long, default_value = "20")]
        syotti_seed_len: usize,

        /// Sliding window step between consecutive k-mers during enumeration.
        /// 1 = every position (dense, like original ProbeTools default); larger values reduce candidates.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "1")]
        pt_step: usize,

        /// cd-hit-est sequence identity threshold for k-mer clustering.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "0.9")]
        pt_identity: f64,

        /// Target coverage fraction (10th-percentile across all targets) to reach before stopping.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "0.9")]
        pt_coverage: f64,

        /// Number of probes to add per iteration.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "100")]
        pt_batch_size: usize,

        /// Hard cap on the total number of probes in the panel; no cap if omitted.
        /// Only used with --method probetools-lite.
        #[arg(long)]
        pt_max_panel_size: Option<usize>,

        /// Minimum per-position depth to count a position as covered.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "1")]
        pt_min_depth: u32,

        /// Maximum number of iterations regardless of coverage progress.
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "20")]
        pt_max_iterations: usize,

        /// Stop iterating if the 10th-percentile coverage improves by less than this fraction
        /// between consecutive iterations (stagnation guard).
        /// Only used with --method probetools-lite.
        #[arg(long, default_value = "0.001")]
        pt_min_coverage_gain: f64,
    },

    /// Standalone utility tools (probe design algorithms, sequence analysis).
    /// Run `baitbench tool --help` to see available tools.
    Tool {
        #[command(subcommand)]
        command: ToolCommands,
    },

    /// Assess probe quality: coverage analysis + cross-reactivity (self + optional genome)
    AssessProbes {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Genome FASTA(s) for cross-reactivity checking (can be specified multiple times)
        #[arg(short, long, num_args = 1..)]
        genomes: Option<Vec<PathBuf>>,

        /// Minimum homology percentage for cross-reactivity detection
        #[arg(long, default_value = "80.0")]
        threshold: f64,

        /// Alignment backend for the cross-reactivity step. minimap2 (default) is fast and
        /// embedded (no external install). blast uses blastn-short and can find weaker/shorter
        /// homology that minimap2's minimizer seeding misses, at the cost of speed; requires
        /// blastn + makeblastdb on PATH. Uses --threads.
        #[arg(long, default_value = "minimap2")]
        aligner: Aligner,

        /// Minimap2 alignment preset
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Proximity distance (bp) for pull-down zone metric in coverage analysis
        #[arg(long, default_value = "50")]
        proximity: usize,

        /// Output directory
        #[arg(short, long, default_value = "./assess_probes_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion
        #[arg(long)]
        cleanup: bool,

        /// 1X coverage threshold (%) below which targets are re-analyzed in refinement iterations
        #[arg(long, default_value = "80.0")]
        refine_threshold: f64,

        /// Number of refinement iterations: re-run probe coverage on low-coverage targets N times
        #[arg(long, conflicts_with = "refine_until_stable")]
        refine_iterations: Option<usize>,

        /// Repeat refinement until no targets remain below --refine-threshold (or set stabilizes)
        #[arg(long, conflicts_with = "refine_iterations")]
        refine_until_stable: bool,

        /// Minimum gap size (bp) to include in gap detail output.
        /// Defaults to the median probe length auto-computed from the probe FASTA.
        #[arg(long)]
        gap_min_length: Option<usize>,

        /// Skip per-target individual coverage mapping.
        /// Use for very large panels (e.g. >10 000 targets) where per-target alignment
        /// would be too slow. When skipped, gap_type and individual_coverage columns are
        /// omitted from the gap details file.
        #[arg(long)]
        no_individual_targets: bool,

        /// Number of threads for probe mapping within each per-target alignment.
        /// Defaults to the number of logical CPUs.
        #[arg(long)]
        threads: Option<usize>,
    },

    /// Generate coverage depth curves, optionally sweeping CT, capture-fraction, and/or num-sequences
    CoverageCurve {
        /// Target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Genome sequences FASTA for fragment generation (optional)
        #[arg(short, long)]
        genomes: Option<PathBuf>,

        /// Distractor sequences FASTA (can be specified multiple times)
        #[arg(short, long, num_args = 1..)]
        distractors: Vec<PathBuf>,

        /// Probe sequences FASTA
        #[arg(short, long)]
        probes: PathBuf,

        /// Sample targets (required): either a manifest TSV file path, or inline IDs with optional weights.
        /// Examples: --sample manifest.tsv | --sample t1 t2 t3 | --sample t1 t2 t3 5 t4
        /// When --genomes is used, IDs refer to genome sequences instead of targets.
        #[arg(long, num_args = 1.., required = true)]
        sample: Vec<String>,

        /// Sample-to-target mapping TSV (optional, used with --genomes)
        #[arg(long)]
        sample_target_map: Option<PathBuf>,

        /// CT values to sweep (space-separated). Conflicts with --ct, --distractor-fraction, and --distractor-fraction-values.
        #[arg(long, num_args = 1.., conflicts_with_all = ["ct", "distractor_fraction", "distractor_fraction_values"])]
        ct_values: Option<Vec<f64>>,

        /// Fixed CT value (when not sweeping CT). Conflicts with --ct-values, --distractor-fraction, and --distractor-fraction-values.
        #[arg(long, conflicts_with_all = ["ct_values", "distractor_fraction", "distractor_fraction_values"])]
        ct: Option<f64>,

        /// Fixed distractor fraction (when not sweeping CT). Conflicts with --ct-values, --ct, and --distractor-fraction-values.
        #[arg(long, conflicts_with_all = ["ct_values", "ct", "distractor_fraction_values"])]
        distractor_fraction: Option<f64>,

        /// Distractor fraction values to sweep (space-separated). Conflicts with --ct-values, --ct, and --distractor-fraction.
        #[arg(long, num_args = 1.., conflicts_with_all = ["ct_values", "ct", "distractor_fraction"])]
        distractor_fraction_values: Option<Vec<f64>>,

        /// CT baseline value
        #[arg(long, default_value = "20.0", conflicts_with = "ct_calibration")]
        ct_baseline: f64,

        /// Target fraction at baseline CT
        #[arg(long, default_value = "0.01", conflicts_with = "ct_calibration")]
        ct_baseline_fraction: f64,

        /// PCR amplification efficiency (0.0–1.0). Only meaningful with --ct or --ct-values.
        /// 1.0 = 100% efficiency (perfect doubling per cycle). Typical values: 0.90–0.98.
        /// Mutually exclusive with --ct-calibration.
        #[arg(long, default_value = "1.0", conflicts_with = "ct_calibration")]
        ct_efficiency: f64,

        /// Two-point calibration for CT conversion. Provide exactly two "CT,fraction" strings.
        /// Derives PCR efficiency automatically; replaces --ct-baseline, --ct-baseline-fraction.
        /// Example: --ct-calibration "25.0,0.001" "30.0,0.00003"
        #[arg(long, num_args = 2, value_name = "CT,FRAC",
              conflicts_with_all = ["ct_efficiency", "ct_baseline", "ct_baseline_fraction"])]
        ct_calibration: Option<Vec<String>>,

        /// Cache probe placements at this path and reuse them across the sweep and on
        /// later runs. Defaults to one cache per prepared reference inside the output
        /// directory, so a sweep already pays for alignment once per CT value.
        #[arg(long, value_name = "PATH")]
        probe_hits: Option<PathBuf>,

        /// Probability that a fragment overlapping no probe is retained anyway
        /// (default: 0.001).
        ///
        /// Only `--capture-fraction` divided by this is identifiable from read data, so
        /// sweeping capture fraction alone sweeps the numerator of the one quantity the
        /// data constrains. Set this to move the denominator.
        #[arg(long)]
        background_retention: Option<f64>,

        /// Capture-fraction values to sweep (space-separated). Conflicts with --capture-fraction.
        #[arg(long, num_args = 1.., conflicts_with = "capture_fraction")]
        capture_fraction_values: Option<Vec<f64>>,

        /// Fixed capture fraction (when not sweeping). Conflicts with --capture-fraction-values.
        #[arg(
            long,
            default_value = "0.5",
            conflicts_with = "capture_fraction_values"
        )]
        capture_fraction: f64,

        /// Simulation mode: thermodynamic or simple
        #[arg(long, default_value = "thermodynamic")]
        simulate_mode: SimulateMode,

        /// Hybridization temperature values to sweep in °C (space-separated, thermodynamic mode only).
        /// Conflicts with --hybridization-temperature.
        #[arg(long, num_args = 1.., conflicts_with = "hybridization_temperature")]
        hybridization_temperature_values: Option<Vec<f64>>,

        /// Fixed hybridization temperature in °C (thermodynamic mode only).
        /// Conflicts with --hybridization-temperature-values.
        #[arg(
            long,
            default_value = "70.0",
            conflicts_with = "hybridization_temperature_values"
        )]
        hybridization_temperature: f64,

        // Hidden: advanced thermodynamics parameter; the 50 mM Na+ default is appropriate for
        // most hybridization capture protocols. Exposed via CLI for reproducibility.
        #[arg(long, default_value = "50.0", hide = true)]
        salt_concentration: f64,

        /// Probe chemistry: dna-dna (SantaLucia 1998) or rna-dna (Sugimoto 1995).
        /// Set rna-dna for baits made by in vitro transcription of an oligo pool.
        /// Hybrid stability is sequence-dependent rather than uniformly higher —
        /// purine-rich baits bind more tightly, pyrimidine-rich ones less — so scoring
        /// an RNA panel as DNA re-ranks probes, it does not just rescale them.
        #[arg(long, value_enum, default_value = "dna-dna")]
        duplex_chemistry: DuplexChemistryArg,

        /// Num-sequences values to sweep (space-separated). Conflicts with --num-sequences.
        #[arg(long, num_args = 1.., conflicts_with = "num_sequences")]
        num_sequences_values: Option<Vec<usize>>,

        /// Fixed num-sequences (when not sweeping). Conflicts with --num-sequences-values.
        #[arg(long, conflicts_with = "num_sequences_values")]
        num_sequences: Option<usize>,

        /// Number of fragments to simulate
        #[arg(short, long, default_value = "10000")]
        num_fragments: usize,

        /// Sequencing read length
        #[arg(long, default_value = "120")]
        read_length: usize,

        /// Random seed
        #[arg(short, long)]
        seed: Option<u64>,

        /// Mean fragment length
        #[arg(long, default_value = "175")]
        fragment_length_mean: f64,

        /// Minimum fragment length
        #[arg(long, default_value = "150")]
        fragment_length_min: usize,

        /// Maximum fragment length
        #[arg(long, default_value = "200")]
        fragment_length_max: usize,

        /// Standard deviation of the fragment length distribution, in bases.
        ///
        /// Defaults to (max - min) / 6, which reads the min/max span as a +/-3 sigma
        /// interval. That is a guess about intent rather than a measurement, so set it
        /// explicitly when the library's real spread is known.
        #[arg(long)]
        fragment_length_sd: Option<f64>,

        /// Distinct molecules surviving capture — the library's complexity.
        ///
        /// Reads are then drawn from those molecules with replacement, so **PCR
        /// duplicates and jackpotting emerge** rather than being imposed. Omit for
        /// unlimited complexity, where every read is its own molecule and nothing
        /// duplicates.
        ///
        /// Duplicate rate is an outcome of depth over complexity, not an input: it
        /// follows `1 - (1 - e^(-N/M)) / (N/M)`. Measured on the Borrelia LOD series,
        /// complexity ran 702 molecules at s1E2 up to ~80,000 at Pos1, with duplicate
        /// rates of 15% to 92% as depth outran it.
        #[arg(long)]
        library_molecules: Option<usize>,

        /// Length scale (bp) for amplification bias toward short molecules: relative
        /// efficiency `exp(-length / scale)`. Omit to amplify every molecule equally.
        ///
        /// Only meaningful with `--library-molecules`. Motivated by a measured but
        /// mechanistically unexplained effect: across all 18 enriched D6331 runs the
        /// library is ~5x shorter than the non-enriched arm (0.9-1.9 kb against
        /// 5.5-6.1 kb). Post-capture PCR favouring short templates is the usual
        /// explanation, but a size-selection step is indistinguishable in that data.
        #[arg(long)]
        amplification_length_scale: Option<f64>,

        /// Shape of the fragment length distribution: `normal` or `lognormal`.
        ///
        /// Sonication and enzymatic fragmentation give right-skewed lengths, which a
        /// Normal cannot represent — it is symmetric, so matching a long upper tail
        /// forces an equally long lower one. Either shape is truncated to
        /// [min, max] by redrawing, not by clamping to the bounds.
        #[arg(long, default_value = "normal")]
        fragment_length_distribution: String,

        /// Host genome FASTA for filtering
        #[arg(long)]
        host_fasta: Option<PathBuf>,

        /// Minimap2 preset for read mapping
        #[arg(long, default_value = "sr")]
        minimap_preset: String,

        /// Minimap2 preset for host filtering
        #[arg(long, default_value = "sr")]
        host_minimap_preset: String,

        /// Number of threads for alignment and external tools.
        ///
        /// The default of 1 leaves most machines idle. Probe placement
        /// (`--probe-aligner seed-extend`, the default) is the dominant cost of a large
        /// run and scales close to linearly, so raise this to your core count for
        /// anything beyond a small example.
        #[arg(long, default_value = "1")]
        threads: usize,

        /// Output directory
        #[arg(short, long, default_value = "./coverage_curve_results")]
        outdir: PathBuf,

        /// String to prepend to every output filename
        #[arg(long, default_value = "")]
        output_prefix: String,

        /// Report output mode: full (HTML report), none (skip), rmd (editable RMarkdown file), both-r (HTML + RMarkdown)
        #[arg(long, default_value = "both-r")]
        report: ReportMode,

        /// Delete intermediate files after completion, keeping only report inputs and final outputs
        #[arg(long)]
        cleanup: bool,
    },
}

#[derive(Subcommand)]
pub enum ToolCommands {
    /// Design probes using the Syotti greedy set-cover algorithm
    Syotti {
        /// Input target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Output probe sequences FASTA
        #[arg(short, long)]
        output: PathBuf,

        /// Probe (bait) length in bp
        #[arg(long, default_value = "120")]
        probe_length: usize,

        /// Maximum Hamming distance for a bait to cover a reference window
        #[arg(long, default_value = "40")]
        mismatches: usize,

        /// Seed length (k-mer size) for approximate matching
        #[arg(long, default_value = "20")]
        seed_len: usize,
    },

    /// Design probes using the CATCH optimization algorithm
    Catch {
        /// Input target sequences FASTA
        #[arg(short, long)]
        targets: PathBuf,

        /// Output probe sequences FASTA
        #[arg(short, long)]
        output: PathBuf,

        /// Probe (bait) length in bp
        #[arg(long, default_value = "120")]
        probe_length: usize,

        /// Stride (tiling step) in bp
        #[arg(long, default_value = "60")]
        stride: usize,

        /// Maximum mismatches allowed for a probe to cover a window
        #[arg(long, default_value = "5")]
        mismatches: usize,

        /// Extension length on each side of candidate probes
        #[arg(long, default_value = "0")]
        extension: usize,

        /// Fraction of each target that must be covered
        #[arg(long, default_value = "1.0")]
        coverage: f64,

        /// Orientations that count as coverage. forward matches CATCH (comparable
        /// panel sizes); both also credits reverse-complement matches, which suits
        /// double-stranded capture but not single-stranded (RNA) targets.
        #[arg(long, value_enum, default_value = "forward")]
        strand: ProbeStrand,

        /// MinHash Jaccard similarity threshold for deduplication
        #[arg(long, default_value = "0.6")]
        minhash_threshold: f64,
    },

    /// Visualize sDUST low-complexity masking on FASTA sequences
    Dustview {
        /// Input FASTA file (reads from stdin if omitted)
        input: Option<PathBuf>,

        /// DUST score threshold — positions above this are masked
        #[arg(long, default_value = "2.0")]
        dust_threshold: f64,

        /// DUST sliding window size in bases
        #[arg(long, default_value = "64")]
        dust_window: usize,
    },

    /// Collapse near-duplicate sequences using cd-hit-est
    Collapse {
        /// Input FASTA file
        #[arg(short, long)]
        input: PathBuf,

        /// Output FASTA file (clustered representatives)
        #[arg(short, long)]
        output: PathBuf,

        /// Sequence identity threshold for clustering
        #[arg(long, default_value = "0.95")]
        threshold: f64,

        /// Number of threads for cd-hit-est
        #[arg(long, default_value = "1")]
        threads: usize,

        /// Path to write cd-hit-est log output
        #[arg(long, default_value = "cdhit.log")]
        log_file: PathBuf,
    },
}

#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum ProbeMethod {
    /// Tile: sliding window probes with configurable overlap
    Tile,
    /// catch-lite: native Rust reimplementation of CATCH optimization-based probe design
    /// (Metsky et al. 2019, doi:10.1038/s41587-018-0006-x)
    #[value(name = "catch-lite")]
    CatchLite,
    /// syotti-lite: native Rust reimplementation of Syotti greedy set-cover bait design
    /// (Alanko et al. 2022, doi:10.1093/bioinformatics/btac226)
    #[value(name = "syotti-lite")]
    SyottiLite,
    /// catch: external CATCH tool (requires catch conda package)
    /// All --catch-* flags apply
    Catch,
    /// probetools-lite: native Rust reimplementation of ProbeTools iterative
    /// k-mer clustering probe design (Kuchinski et al. 2022, doi:10.1186/s12864-022-08790-4).
    /// All --pt-* flags apply. Requires cd-hit-est.
    #[value(name = "probetools-lite")]
    ProbeToolsLite,
}

/// Which orientations count as coverage in catch-lite's probe design.
#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum ProbeStrand {
    /// Score probes against the target as given, like CATCH. Panel sizes are
    /// comparable to the original tool (default).
    Forward,
    /// Also credit a probe whose reverse complement matches the target. More physical
    /// for double-stranded capture, but not valid for single-stranded (e.g. RNA)
    /// targets, and yields panels that cannot be compared with CATCH's.
    Both,
}

impl From<ProbeStrand> for crate::probes::catch::Strand {
    fn from(s: ProbeStrand) -> Self {
        match s {
            ProbeStrand::Forward => crate::probes::catch::Strand::Forward,
            ProbeStrand::Both => crate::probes::catch::Strand::Both,
        }
    }
}

#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum Aligner {
    /// Embedded rammap/minimap2 aligner (fast, no external install)
    #[value(name = "minimap2")]
    Minimap2,
    /// blastn-short (more sensitive for short/divergent homology, requires BLAST+ on PATH)
    #[value(name = "blast")]
    Blast,
}

/// How probes are placed on the reference before capture scoring.
///
/// Distinct from [`Aligner`], which selects the backend for cross-reactivity reporting.
/// Probe placement is a local-alignment problem — a probe matching over part of its
/// length still forms a capturing duplex — so it has its own, larger set of choices.
#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum ProbeAligner {
    /// Embedded rammap/minimap2, retuned for divergent probes. Fastest; places probes
    /// end-to-end, so partial matches are missed.
    #[value(name = "minimap2")]
    Minimap2,
    /// Built-in ungapped local seed-and-extend. Places probes matching over part of
    /// their length, with no external dependency. Not a BLAST reimplementation: no
    /// gapped extension, E-values, scoring matrices or masking.
    #[value(name = "seed-extend")]
    SeedExtend,
    /// blastn-short. Most sensitive, and the slowest by a wide margin; requires BLAST+
    /// on PATH.
    #[value(name = "blast")]
    Blast,
}

#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum ReportMode {
    /// Generate full HTML report (default)
    Full,
    /// Skip report generation
    None,
    /// Output parameterized RMarkdown file for manual editing and rendering
    Rmd,
    /// Generate both HTML report and RMarkdown file
    #[value(name = "both-r")]
    BothR,
}

#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq)]
pub enum SimulateMode {
    /// Occupancy from the TNN nearest-neighbour ΔG of each probe duplex (default)
    Thermodynamic,
    /// One shared occupancy for every placed probe — no temperature dependency
    Simple,
}

/// Which duplex the probe forms with the target.
#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq, Default)]
pub enum DuplexChemistryArg {
    /// DNA probe against a DNA target — SantaLucia (1998). The default.
    #[default]
    DnaDna,
    /// RNA probe against a DNA target — Sugimoto (1995). Use for baits made by in
    /// vitro transcription of an oligo pool.
    RnaDna,
}

#[derive(Clone, Copy, ValueEnum, Debug, PartialEq, Eq, Default)]
pub enum OutputFormat {
    /// FASTA output (default) — quality scores discarded
    #[default]
    Fasta,
    /// FASTQ output — preserves quality scores from art/badread; dummy Q40 for perfect simulator
    Fastq,
}
