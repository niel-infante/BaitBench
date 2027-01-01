use anyhow::{bail, Context, Result};
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::alignment::coverage;
use crate::thermodynamics::DuplexChemistry;
use crate::cleanup;
use crate::cli::ReportMode;
use crate::commands::report::{rmd_output_path, substitute_rmd_params};
use crate::commands::{filter, map_reads, prepare, sequence, simulate};
use crate::external::{minimap2, rscript};
use crate::fasta;
use crate::io_utils;
use crate::io_utils::prefixed_join;
use crate::sampling::thermo_sim;
use crate::sampling::thermo_sim::SimulateMode;

pub struct CoverageCurveArgs<'a> {
    pub targets: &'a Path,
    pub genomes: Option<&'a Path>,
    pub distractors: &'a [PathBuf],
    pub probes: &'a Path,
    pub sample: &'a HashMap<String, f64>,
    pub sample_target_map: Option<&'a HashMap<String, Vec<String>>>,
    // Sweep dimensions — each has 1+ values
    pub ct_display_values: Vec<f64>, // original CT values as entered (for display/dirs)
    pub ct_distractor_fractions: Vec<f64>, // resolved distractor fractions (for pipeline use)
    pub cf_values: Vec<f64>,         // capture fraction values (0.0–1.0)
    /// Non-specific carryover; `None` resolves to DEFAULT_BACKGROUND_RETENTION.
    pub background_retention: Option<f64>,
    pub ns_values: Vec<Option<usize>>, // None = all sequences
    pub swept_params: Vec<String>,     // which params are swept (for dir naming + report)
    // Simulate params
    pub simulate_mode: SimulateMode,
    pub probe_aligner: crate::cli::ProbeAligner,
    /// User-chosen probe-placement cache; defaults to one per prepared reference.
    pub probe_hits: Option<&'a Path>,
    pub temp_values: Vec<f64>, // hybridization temperature values (1+ entries)
    /// Na+ concentration in molar (converted from CLI mM)
    pub na_conc_m: f64,
    pub chemistry: DuplexChemistry,
    // Pipeline params
    pub num_fragments: usize,
    pub read_length: usize,
    pub seed: Option<u64>,
    pub fragment_length_mean: f64,
    pub fragment_length_min: usize,
    pub fragment_length_max: usize,
    pub fragment_length_sd: Option<f64>,
    pub library_molecules: Option<usize>,
    pub amplification_length_scale: Option<f64>,
    pub fragment_length_shape: crate::sampling::FragmentLengthShape,
    pub host_fasta: Option<&'a Path>,
    pub minimap_preset: &'a str,
    pub host_minimap_preset: &'a str,
    pub threads: usize,
    pub outdir: PathBuf,
    pub output_prefix: String,
    pub report: ReportMode,
    pub cleanup: bool,
}

struct DepthCurveRow {
    ct: f64,
    hybridization_temperature: f64,
    capture_fraction: f64,
    num_sequences: usize, // 0 = all
    reference_id: String,
    depth_threshold: usize,
    pct_covered: f64,
}

struct ComboSummaryRow {
    ct: f64,
    hybridization_temperature: f64,
    capture_fraction: f64,
    num_sequences: usize,
    reference_id: String,
    probes_mapped: usize,
    probes_contributing: usize,
    total_reads: usize,
    reads_mapped: usize,
    avg_depth: f64,
    pct_covered_5x: f64,
    pct_covered_20x: f64,
}

struct ProbeAln {
    probe_name: String,
    target: String,
    ref_start: usize,
    ref_end: usize,
}

/// Build a directory name for a parameter combo, using only swept params.
/// Format a swept parameter for a directory name.
///
/// f64's shortest round-trip `Display`, not a fixed precision. `{:.2}` maps 0.123 and
/// 0.124 to the same string and `{:.0}` maps 70.1 and 70.4 to "70"; since simulate
/// output is cached by directory and results are written per directory, two distinct
/// sweep points would silently share one set of fragments and one result (D12).
fn fmt_param(v: f64) -> String {
    format!("{}", v)
}

fn combo_dir_name(ct: f64, temp: f64, cf: f64, ns: Option<usize>, swept: &[String]) -> String {
    if swept.is_empty() {
        return "run".to_string();
    }
    let mut parts = Vec::new();
    if swept.contains(&"ct".to_string()) {
        parts.push(format!("ct_{}", ct));
    }
    if swept.contains(&"distractor_fraction".to_string()) {
        // `ct` carries the distractor fraction when that is what is being swept.
        parts.push(format!("df_{}", fmt_param(ct)));
    }
    if swept.contains(&"hybridization_temperature".to_string()) {
        parts.push(format!("temp_{}", fmt_param(temp)));
    }
    if swept.contains(&"capture_fraction".to_string()) {
        parts.push(format!("cf_{}", fmt_param(cf)));
    }
    if swept.contains(&"num_sequences".to_string()) {
        parts.push(format!(
            "ns_{}",
            ns.map(|v| v.to_string()).unwrap_or_else(|| "all".into())
        ));
    }
    parts.join("_")
}

pub fn execute(args: &CoverageCurveArgs) -> Result<()> {
    // Validate inputs
    if !args.targets.exists() {
        bail!("Targets file not found: {}", args.targets.display());
    }
    if !args.probes.exists() {
        bail!("Probes file not found: {}", args.probes.display());
    }
    if args.sample.is_empty() {
        bail!("Sample is empty — at least one sample target is required");
    }

    let has_genomes = args.genomes.is_some();

    minimap2::check_available()?;
    fs::create_dir_all(&args.outdir)?;

    let sample_ids: HashSet<String> = args.sample.keys().cloned().collect();

    let total_combos = args.ct_display_values.len()
        * args.temp_values.len()
        * args.cf_values.len()
        * args.ns_values.len();

    let sim_mode_str = match args.simulate_mode {
        SimulateMode::Thermodynamic => "thermodynamic",
        SimulateMode::Simple => "simple",
    };

    log::info!("=============================================");
    log::info!("BaitBench - Coverage Curve Analysis");
    log::info!("=============================================");
    log::info!("Targets        : {}", args.targets.display());
    if let Some(genomes) = args.genomes {
        log::info!("Genomes        : {}", genomes.display());
    }
    log::info!("Probes         : {}", args.probes.display());
    log::info!(
        "Sample         : {}",
        io_utils::format_sample_display(args.sample)
    );
    log::info!("Sample entries : {} ({})", sample_ids.len(), {
        let mut ids: Vec<_> = sample_ids.iter().cloned().collect();
        ids.sort();
        ids.join(", ")
    });
    log::info!("Simulate mode  : {}", sim_mode_str);
    if matches!(args.simulate_mode, SimulateMode::Thermodynamic) {
        if args.temp_values.len() == 1 {
            log::info!("Hybridization temp : {}°C", args.temp_values[0]);
        } else {
            log::info!("Hybridization temps: {:?}°C", args.temp_values);
        }
    }
    if args.swept_params.is_empty() {
        log::info!("Mode           : single run (no parameters swept)");
    } else {
        log::info!("Swept params   : {}", args.swept_params.join(", "));
    }
    if args.swept_params.contains(&"ct".to_string()) {
        log::info!("CT values      : {:?}", args.ct_display_values);
    }
    if args
        .swept_params
        .contains(&"distractor_fraction".to_string())
    {
        log::info!("DF values      : {:?}", args.ct_display_values);
    }
    if args
        .swept_params
        .contains(&"hybridization_temperature".to_string())
    {
        log::info!("Temp values    : {:?}°C", args.temp_values);
    }
    if args.swept_params.contains(&"capture_fraction".to_string()) {
        log::info!("CF values      : {:?}", args.cf_values);
    }
    if args.swept_params.contains(&"num_sequences".to_string()) {
        log::info!("NS values      : {:?}", args.ns_values);
    }
    log::info!("Total combos   : {}", total_combos);
    log::info!("Num fragments  : {}", args.num_fragments);
    log::info!("Read length    : {}", args.read_length);
    log::info!("Output dir     : {}", args.outdir.display());
    log::info!("=============================================");

    let pfx = &args.output_prefix;
    let num_probes = fasta::count_sequences(args.probes)?;
    log::info!(
        "Probes         : {} probes in {}",
        num_probes,
        args.probes.display()
    );
    let mut all_curves: Vec<DepthCurveRow> = Vec::new();
    let mut all_summary: Vec<ComboSummaryRow> = Vec::new();
    let mut combo_idx = 0usize;
    // Computed once after the first prepare step; reused for all combos.
    let mut probes_per_target: Option<HashMap<String, usize>> = None;
    let mut probe_alignments: Option<Vec<ProbeAln>> = None;

    // In genome mode, coverage curves track sample *targets* (derived from mapping),
    // not sample genome IDs. Resolved after first prepare step.
    let mut curve_target_ids: Option<HashSet<String>> = None;

    // Outer loop: CT values (affects prepare)
    for (ct_idx, (&ct_display, &distractor_fraction)) in args
        .ct_display_values
        .iter()
        .zip(args.ct_distractor_fractions.iter())
        .enumerate()
    {
        // Shared prep directory for this CT value
        let prep_dir = args.outdir.join(format!("_prep_ct_{}", ct_idx));
        fs::create_dir_all(&prep_dir)?;

        log::info!(
            "--- Preparing reference (ct={}, distractor_fraction={:.6}) ---",
            ct_display,
            distractor_fraction
        );
        run_prepare(&prep_dir, distractor_fraction, args)?;

        // Resolve curve target IDs on first iteration
        if curve_target_ids.is_none() {
            if has_genomes {
                let map_path = prefixed_join(&prep_dir, pfx, "sample_target_map.txt");
                if map_path.exists() {
                    let stm = io_utils::parse_sample_target_map(&map_path)?;
                    let mut target_ids = HashSet::new();
                    for sample_id in &sample_ids {
                        if let Some(targets) = stm.get(sample_id) {
                            for t in targets {
                                target_ids.insert(t.clone());
                            }
                        }
                    }
                    log::info!(
                        "Coverage curves will track {} sample targets (derived from genome mapping)",
                        target_ids.len()
                    );
                    curve_target_ids = Some(target_ids);
                } else {
                    curve_target_ids = Some(sample_ids.clone());
                }
            } else {
                curve_target_ids = Some(sample_ids.clone());
            }
        }

        let tracking_ids = curve_target_ids.as_ref().unwrap();

        // Determine mapping reference
        let mapping_reference = if has_genomes {
            prefixed_join(&prep_dir, pfx, "mapping_reference.fa")
        } else {
            prefixed_join(&prep_dir, pfx, "combined_reference.fa")
        };

        // Align probes to mapping reference once (independent of sweep params).
        if probes_per_target.is_none() {
            log::info!("  Aligning probes to reference to count probes per target...");
            let probe_sam = prefixed_join(&prep_dir, pfx, "probe_coverage.sam");
            let probe_log = prefixed_join(&prep_dir, pfx, "probe_coverage.log");
            match minimap2::probe_align(
                args.minimap_preset,
                &mapping_reference,
                args.probes,
                &probe_sam,
                &probe_log,
                args.threads,
                1000,
            ) {
                Ok(()) => {
                    let (counts, alns) = load_probe_info(&probe_sam)?;
                    probes_per_target = Some(counts);
                    probe_alignments = Some(alns);
                }
                Err(e) => {
                    log::warn!("Probe alignment for counts failed (non-fatal): {}", e);
                    probes_per_target = Some(HashMap::new());
                    probe_alignments = Some(Vec::new());
                }
            }
        }

        // Middle loop: hybridization temperature (affects simulate)
        for &temp in &args.temp_values {
            // Inner loop: capture-fraction values (affects simulate)
            for &cf in &args.cf_values {
                // Must name every parameter that changes simulate's output, at full
                // precision: the step below reuses this directory's fragments if they
                // already exist (D12). CT and distractor fraction are already separated by
                // `prep_dir`, which holds the weights they determine.
                let sim_dir = if args.temp_values.len() > 1 {
                    prep_dir.join(format!(
                        "_sim_temp_{}_cf_{}",
                        fmt_param(temp),
                        fmt_param(cf)
                    ))
                } else {
                    prep_dir.join(format!("_sim_cf_{}", fmt_param(cf)))
                };
                fs::create_dir_all(&sim_dir)?;

                run_simulate(&sim_dir, &prep_dir, temp, cf, args)?;

                let fragments_path = prefixed_join(&sim_dir, pfx, "fragments.fa");

                // Innermost loop: num-sequences values (affects sequence step)
                for ns_val in &args.ns_values {
                    combo_idx += 1;
                    let dir_name =
                        combo_dir_name(ct_display, temp, cf, *ns_val, &args.swept_params);
                    let combo_dir = args.outdir.join(&dir_name);
                    fs::create_dir_all(&combo_dir)?;

                    log::info!("--- Combo {}/{}: {} ---", combo_idx, total_combos, dir_name);

                    // Sequence (perfect/trim mode only in coverage-curve)
                    log::info!("  Sequencing...");
                    let reads_path = prefixed_join(&combo_dir, pfx, "reads.fa");
                    sequence::execute(&sequence::SequenceArgs {
                        input: &fragments_path,
                        output: &reads_path,
                        output_r2: None,
                        read_length: args.read_length,
                        num_sequences: *ns_val,
                        seed: args.seed,
                        simulator: sequence::ReadSimulator::Perfect,
                        sequencer_profile: String::new(),
                        // coverage-curve is perfect/trim mode only, so no badread knobs.
                        read_identity: None,
                        coverage_depth: 1.0,
                        threads: args.threads,
                        paired_end: false,
                        pe_frag_len_mean: 200,
                        pe_frag_len_sd: 50,
                        output_format: crate::cli::OutputFormat::Fasta,
                        long_read_length_mean: None,
                        long_read_length_sd: None,
                        badread_glitches: None,
                        badread_junk_reads: None,
                        badread_random_reads: None,
                        badread_chimeras: None,
                    })?;

                    // Optional host filtering
                    let reads_for_mapping = if let Some(host) = args.host_fasta {
                        log::info!("  Filtering host reads...");
                        filter::execute(&filter::FilterArgs {
                            host,
                            reads: &reads_path,
                            reads_r2: None,
                            minimap_preset: args.host_minimap_preset,
                            output: &prefixed_join(&combo_dir, pfx, "filtered.fa"),
                            output_r2: None,
                            log_file: &prefixed_join(&combo_dir, pfx, "host_filter.log"),
                            threads: args.threads,
                        })?;
                        prefixed_join(&combo_dir, pfx, "filtered.fa")
                    } else {
                        reads_path
                    };

                    // Map reads
                    log::info!("  Mapping reads...");
                    map_reads::execute(&map_reads::MapArgs {
                        reference: &mapping_reference,
                        reads: &reads_for_mapping,
                        reads_r2: None,
                        minimap_preset: args.minimap_preset,
                        output: &prefixed_join(&combo_dir, pfx, "mapped.sam"),
                        log_file: &prefixed_join(&combo_dir, pfx, "mapping.log"),
                        threads: args.threads,
                    })?;

                    let total_reads = fasta::count_reads(&reads_for_mapping).unwrap_or(0);

                    // Compute coverage
                    let sam_path = prefixed_join(&combo_dir, pfx, "mapped.sam");
                    let coverage_result = coverage::compute_coverage(&sam_path)?;

                    let ns_tsv = ns_val.unwrap_or(0);

                    for target_id in tracking_ids {
                        let (curves, stats) = match coverage_result.coverage.get(target_id) {
                            Some(depths) => {
                                let ref_len = coverage_result
                                    .ref_lengths
                                    .get(target_id)
                                    .copied()
                                    .unwrap_or(depths.len());
                                let s = coverage::calculate_stats(depths, ref_len);
                                (compute_depth_curve(depths, ref_len), s)
                            }
                            None => {
                                log::warn!(
                                    "No coverage found for target '{}' in combo {}",
                                    target_id,
                                    dir_name
                                );
                                (vec![(1, 0.0)], coverage::calculate_stats(&[], 0))
                            }
                        };

                        let reads_mapped = coverage_result
                            .reads_per_ref
                            .get(target_id)
                            .copied()
                            .unwrap_or(0);

                        let probes_mapped = probes_per_target
                            .as_ref()
                            .and_then(|m| m.get(target_id))
                            .copied()
                            .unwrap_or(0);

                        let empty_depths: &[u32] = &[];
                        let target_depths = coverage_result
                            .coverage
                            .get(target_id)
                            .map(|v| v.as_slice())
                            .unwrap_or(empty_depths);
                        let probes_contributing = probe_alignments
                            .as_deref()
                            .map(|alns| count_contributing_probes(alns, target_id, target_depths))
                            .unwrap_or(0);

                        all_summary.push(ComboSummaryRow {
                            ct: ct_display,
                            hybridization_temperature: temp,
                            capture_fraction: cf,
                            num_sequences: ns_tsv,
                            reference_id: target_id.clone(),
                            probes_mapped,
                            probes_contributing,
                            total_reads,
                            reads_mapped,
                            avg_depth: stats.avg_coverage,
                            pct_covered_5x: stats.pct_covered_5x,
                            pct_covered_20x: stats.pct_covered_20x,
                        });

                        for (threshold, pct) in curves {
                            all_curves.push(DepthCurveRow {
                                ct: ct_display,
                                hybridization_temperature: temp,
                                capture_fraction: cf,
                                num_sequences: ns_tsv,
                                reference_id: target_id.clone(),
                                depth_threshold: threshold,
                                pct_covered: pct,
                            });
                        }
                    }
                }
            } // end CF loop
        } // end temp loop
    } // end CT loop

    // Write aggregated depth curves TSV
    let curves_path = prefixed_join(&args.outdir, pfx, "coverage_curve_depth_curves.tsv");
    write_depth_curves_tsv(&curves_path, &all_curves)?;
    log::info!("Depth curves written to {}", curves_path.display());

    // Write per-combo summary TSV
    let summary_path = prefixed_join(&args.outdir, pfx, "coverage_curve_summary.tsv");
    write_summary_tsv(&summary_path, &all_summary)?;
    log::info!("Summary stats written to {}", summary_path.display());

    // Write run_params.tsv
    let params_path = prefixed_join(&args.outdir, pfx, "run_params.tsv");
    write_run_params(&params_path, args, num_probes)?;

    // Generate report
    let tracking_ids = curve_target_ids.as_ref().unwrap_or(&sample_ids);
    match args.report {
        ReportMode::None => {
            log::info!("Skipping report generation (--report none)");
        }
        ReportMode::Full => {
            if rscript::check_available() {
                let report_path = prefixed_join(&args.outdir, pfx, "coverage_curve_report.html");
                log::info!("Generating coverage curve report...");
                match generate_report(
                    &curves_path,
                    &summary_path,
                    tracking_ids,
                    &args.swept_params,
                    &params_path,
                    &report_path,
                ) {
                    Ok(()) => log::info!("Report generated: {}", report_path.display()),
                    Err(e) => log::warn!("Report generation failed (non-fatal): {}", e),
                }
            } else {
                log::warn!("Rscript not found — skipping HTML report.");
            }
        }
        ReportMode::Rmd => {
            let report_path = prefixed_join(&args.outdir, pfx, "coverage_curve_report.html");
            log::info!("Generating coverage curve RMarkdown file...");
            match write_coverage_curve_rmd(
                &curves_path,
                &summary_path,
                tracking_ids,
                &args.swept_params,
                &params_path,
                &report_path,
            ) {
                Ok(()) => {}
                Err(e) => log::warn!("RMarkdown generation failed (non-fatal): {}", e),
            }
        }
        ReportMode::BothR => {
            let report_path = prefixed_join(&args.outdir, pfx, "coverage_curve_report.html");
            log::info!("Generating coverage curve RMarkdown file...");
            match write_coverage_curve_rmd(
                &curves_path,
                &summary_path,
                tracking_ids,
                &args.swept_params,
                &params_path,
                &report_path,
            ) {
                Ok(()) => {}
                Err(e) => log::warn!("RMarkdown generation failed (non-fatal): {}", e),
            }
            if rscript::check_available() {
                log::info!("Generating coverage curve HTML report...");
                match generate_report(
                    &curves_path,
                    &summary_path,
                    tracking_ids,
                    &args.swept_params,
                    &params_path,
                    &report_path,
                ) {
                    Ok(()) => log::info!("Report generated: {}", report_path.display()),
                    Err(e) => log::warn!("Report generation failed (non-fatal): {}", e),
                }
            } else {
                log::warn!("Rscript not found — skipping HTML report (Rmd still written).");
            }
        }
    }

    // Cleanup intermediate directories if requested
    if args.cleanup {
        log::info!("Cleaning up intermediate files...");
        cleanup::cleanup_all_subdirs(&args.outdir);
    }

    log::info!("=============================================");
    log::info!("Coverage curve analysis complete!");
    log::info!("Results in {}", args.outdir.display());
    log::info!("=============================================");

    Ok(())
}

/// Run prepare into a shared prep directory for this CT value.
fn run_prepare(outdir: &Path, distractor_fraction: f64, args: &CoverageCurveArgs) -> Result<()> {
    let pfx = &args.output_prefix;

    // Skip if already done (idempotent)
    if prefixed_join(outdir, pfx, "weights.txt").exists() {
        log::info!("  Reusing cached prepare from {}", outdir.display());
        return Ok(());
    }

    log::info!("  Preparing reference...");
    prepare::execute(&prepare::PrepareArgs {
        targets: args.targets,
        genomes: args.genomes,
        distractors: args.distractors,
        sample: Some(args.sample),
        sample_target_map: args.sample_target_map,
        groups: None,
        distractor_groups: None,
        distractor_fraction,
        outdir,
        output_prefix: pfx,
    })?;

    Ok(())
}

/// Run simulate (probe-biased + background) for a specific temperature + capture fraction.
/// Reads from the prep dir's reference + weights.
fn run_simulate(
    sim_dir: &Path,
    prep_dir: &Path,
    hybridization_temperature: f64,
    capture_fraction: f64,
    args: &CoverageCurveArgs,
) -> Result<()> {
    let pfx = &args.output_prefix;

    // Every combination in a sweep aligns the same probes against the same prepared
    // reference, so the placement cache is shared across the whole sweep. It lives
    // beside that reference rather than in a per-combination directory, because CT and
    // distractor-fraction are what change the reference; temperature, capture fraction
    // and num-sequences do not.
    let default_cache = prefixed_join(prep_dir, pfx, "probe_hits.tsv");
    let probe_hits: &Path = args.probe_hits.unwrap_or(&default_cache);

    // Skip if already done (idempotent)
    if prefixed_join(sim_dir, pfx, "fragments.fa").exists() {
        log::info!("  Reusing cached simulate from {}", sim_dir.display());
        return Ok(());
    }

    log::info!(
        "  Simulating fragments (temp={}°C, capture_fraction={:.2})...",
        hybridization_temperature,
        capture_fraction
    );
    simulate::execute(&simulate::SimulateArgs {
        reference: &prefixed_join(prep_dir, pfx, "combined_reference.fa"),
        weights: &prefixed_join(prep_dir, pfx, "weights.txt"),
        probes: args.probes,
        num_fragments: args.num_fragments,
        capture_fraction,
        // Settable but not swept. Only capture_fraction / background_retention is
        // identifiable from read data, so sweeping capture_fraction alone sweeps the
        // numerator; this moves the denominator.
        background_retention: args.background_retention,
        probe_concentration: None,
        min_overlap_frac: thermo_sim::DEFAULT_MIN_OVERLAP_FRAC,
        probe_hits: Some(probe_hits),
        melting_window: thermo_sim::DEFAULT_MELTING_WINDOW,
        simulate_mode: args.simulate_mode,
        aligner: args.probe_aligner,
        hybridization_temperature,
        na_conc_m: args.na_conc_m,
        chemistry: args.chemistry,
        seed: args.seed,
        output: &prefixed_join(sim_dir, pfx, "fragments.fa"),
        fragment_length_mean: args.fragment_length_mean,
        fragment_length_min: args.fragment_length_min,
        fragment_length_max: args.fragment_length_max,
        fragment_length_sd: args.fragment_length_sd,
        library_molecules: args.library_molecules,
        amplification_length_scale: args.amplification_length_scale,
        fragment_length_shape: args.fragment_length_shape,
        threads: args.threads,
    })?;

    Ok(())
}

/// Compute the depth threshold curve for a single reference.
fn compute_depth_curve(depths: &[u32], ref_length: usize) -> Vec<(usize, f64)> {
    if ref_length == 0 || depths.is_empty() {
        return vec![(1, 0.0)];
    }

    let max_depth = *depths.iter().max().unwrap_or(&0) as usize;
    if max_depth == 0 {
        return vec![(1, 0.0)];
    }

    let mut hist = vec![0usize; max_depth + 1];
    for &d in depths {
        hist[d as usize] += 1;
    }
    let zero_depth_extra = if ref_length > depths.len() {
        ref_length - depths.len()
    } else {
        0
    };
    hist[0] += zero_depth_extra;

    let mut cumsum = vec![0usize; max_depth + 2];
    for t in (0..=max_depth).rev() {
        cumsum[t] = cumsum[t + 1] + hist[t];
    }

    let mut curve = Vec::with_capacity(max_depth);
    for (t, &cum) in cumsum.iter().enumerate().skip(1).take(max_depth) {
        let pct = cum as f64 / ref_length as f64 * 100.0;
        curve.push((t, pct));
    }

    curve
}

fn write_depth_curves_tsv(path: &Path, rows: &[DepthCurveRow]) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("Cannot create depth curves file: {}", path.display()))?;
    let mut w = BufWriter::new(file);

    writeln!(
        w,
        "ct\thybridization_temperature\tcapture_fraction\tnum_sequences\treference_id\tdepth_threshold\tpct_covered"
    )?;
    for row in rows {
        writeln!(
            w,
            "{}\t{:.1}\t{}\t{}\t{}\t{}\t{:.2}",
            row.ct,
            row.hybridization_temperature,
            format_capture_fraction(row.capture_fraction),
            row.num_sequences,
            row.reference_id,
            row.depth_threshold,
            row.pct_covered
        )?;
    }

    w.flush()?;
    Ok(())
}

/// Format capture_fraction with enough precision to avoid trailing-zero truncation.
/// Uses up to 6 significant digits, stripping unnecessary trailing zeros.
fn format_capture_fraction(cf: f64) -> String {
    // Use enough decimal places that values like 0.02 or 0.005 are not lost.
    format!("{:.6}", cf)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

/// Parse a probe-alignment SAM once, returning both per-target probe counts and
/// the full list of probe alignments (reference spans) for per-combo overlap queries.
fn load_probe_info(sam_path: &Path) -> Result<(HashMap<String, usize>, Vec<ProbeAln>)> {
    let file = File::open(sam_path)
        .with_context(|| format!("Cannot open probe SAM: {}", sam_path.display()))?;
    let reader = BufReader::new(file);

    let mut seen: HashSet<(String, String)> = HashSet::new();
    let mut alignments: Vec<ProbeAln> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('@') {
            continue;
        }
        let fields: Vec<&str> = line.splitn(12, '\t').collect();
        if fields.len() < 6 {
            continue;
        }
        let probe_name = fields[0].to_string();
        let flag: u16 = fields[1].parse().unwrap_or(0);
        let rname = fields[2].to_string();
        let pos: usize = fields[3].parse().unwrap_or(0); // 1-based
        let cigar = fields[5];

        if rname == "*" || cigar == "*" || flag & 0x800 != 0 {
            continue;
        }

        seen.insert((rname.clone(), probe_name.clone()));

        let ref_start = pos.saturating_sub(1); // 0-based
        let ref_end = ref_start + cigar_ref_len(cigar);
        alignments.push(ProbeAln {
            probe_name,
            target: rname,
            ref_start,
            ref_end,
        });
    }

    let mut counts: HashMap<String, usize> = HashMap::new();
    for (target, _) in seen {
        *counts.entry(target).or_insert(0) += 1;
    }
    Ok((counts, alignments))
}

/// Sum of reference-consuming CIGAR operations (M, D, N, =, X).
fn cigar_ref_len(cigar: &str) -> usize {
    let mut total = 0usize;
    let mut num_start = 0;
    for (i, c) in cigar.char_indices() {
        if c.is_ascii_alphabetic() || c == '=' {
            let len: usize = cigar[num_start..i].parse().unwrap_or(0);
            match c {
                'M' | 'D' | 'N' | '=' | 'X' => total += len,
                _ => {}
            }
            num_start = i + 1;
        }
    }
    total
}

/// Count distinct probes whose aligned reference span overlaps any position with read coverage > 0.
/// Uses a prefix sum for O(1) range queries so this is cheap to call per combo.
fn count_contributing_probes(probe_alns: &[ProbeAln], target_id: &str, coverage: &[u32]) -> usize {
    if coverage.is_empty() {
        return 0;
    }
    // prefix[i] = number of covered positions in coverage[0..i]
    let mut prefix = vec![0usize; coverage.len() + 1];
    for (i, &d) in coverage.iter().enumerate() {
        prefix[i + 1] = prefix[i] + (d > 0) as usize;
    }

    let mut contributing: HashSet<&str> = HashSet::new();
    for aln in probe_alns {
        if aln.target != target_id {
            continue;
        }
        let start = aln.ref_start.min(coverage.len());
        let end = aln.ref_end.min(coverage.len());
        if start < end && prefix[end] > prefix[start] {
            contributing.insert(&aln.probe_name);
        }
    }
    contributing.len()
}

fn write_summary_tsv(path: &Path, rows: &[ComboSummaryRow]) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("Cannot create summary file: {}", path.display()))?;
    let mut w = BufWriter::new(file);

    writeln!(
        w,
        "ct\thybridization_temperature\tcapture_fraction\tnum_sequences\treference_id\tprobes_mapped\tprobes_contributing\ttotal_reads\treads_mapped\tavg_depth\tpct_covered_5x\tpct_covered_20x"
    )?;
    for row in rows {
        writeln!(
            w,
            "{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}",
            row.ct,
            row.hybridization_temperature,
            format_capture_fraction(row.capture_fraction),
            row.num_sequences,
            row.reference_id,
            row.probes_mapped,
            row.probes_contributing,
            row.total_reads,
            row.reads_mapped,
            row.avg_depth,
            row.pct_covered_5x,
            row.pct_covered_20x
        )?;
    }

    w.flush()?;
    Ok(())
}

fn write_run_params(path: &Path, args: &CoverageCurveArgs, num_probes: usize) -> Result<()> {
    let sim_mode_str = match args.simulate_mode {
        SimulateMode::Thermodynamic => "thermodynamic",
        SimulateMode::Simple => "simple",
    };

    let file = File::create(path)
        .with_context(|| format!("Cannot create params file: {}", path.display()))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "parameter\tflag\tvalue")?;
    writeln!(w, "targets\t--targets\t{}", args.targets.display())?;
    if let Some(genomes) = args.genomes {
        writeln!(w, "genomes\t--genomes\t{}", genomes.display())?;
    }
    for d in args.distractors {
        writeln!(w, "distractors\t--distractors\t{}", d.display())?;
    }
    writeln!(w, "probes\t--probes\t{}", args.probes.display())?;
    writeln!(w, "num_probes\t(info)\t{}", num_probes)?;
    writeln!(
        w,
        "sample\t--sample\t{}",
        io_utils::format_sample_display(args.sample)
    )?;
    writeln!(w, "num_fragments\t--num-fragments\t{}", args.num_fragments)?;
    writeln!(w, "read_length\t--read-length\t{}", args.read_length)?;
    writeln!(w, "simulate_mode\t--simulate-mode\t{}", sim_mode_str)?;
    if args.temp_values.len() == 1 {
        writeln!(
            w,
            "hybridization_temperature\t--hybridization-temperature\t{}",
            args.temp_values[0]
        )?;
    } else {
        let temp_str = args
            .temp_values
            .iter()
            .map(|t| t.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        writeln!(
            w,
            "hybridization_temperature_values\t--hybridization-temperature-values\t{}",
            temp_str
        )?;
    }
    writeln!(
        w,
        "salt_concentration\t--salt-concentration\t{}",
        args.na_conc_m * 1000.0
    )?;
    writeln!(
        w,
        "minimap_preset\t--minimap-preset\t{}",
        args.minimap_preset
    )?;
    writeln!(
        w,
        "fragment_length_mean\t--fragment-length-mean\t{}",
        args.fragment_length_mean
    )?;
    writeln!(
        w,
        "fragment_length_min\t--fragment-length-min\t{}",
        args.fragment_length_min
    )?;
    writeln!(
        w,
        "fragment_length_max\t--fragment-length-max\t{}",
        args.fragment_length_max
    )?;
    writeln!(
        w,
        "seed\t--seed\t{}",
        args.seed
            .map(|s| s.to_string())
            .unwrap_or_else(|| "none".to_string())
    )?;
    writeln!(w, "threads\t--threads\t{}", args.threads)?;
    if !args.swept_params.is_empty() {
        writeln!(w, "swept_params\t(info)\t{}", args.swept_params.join(", "))?;
    }
    writeln!(w, "outdir\t--outdir\t{}", args.outdir.display())?;

    w.flush()?;
    Ok(())
}

fn write_coverage_curve_rmd(
    sweep_tsv: &Path,
    summary_tsv: &Path,
    sample_ids: &HashSet<String>,
    swept_params: &[String],
    params_path: &Path,
    output_path: &Path,
) -> Result<()> {
    let r_dir =
        rscript::find_r_dir().ok_or_else(|| anyhow::anyhow!("Cannot find R scripts directory."))?;

    let rmd_template = r_dir.join("coverage_curve.Rmd");
    if !rmd_template.exists() {
        bail!("RMarkdown template not found: {}", rmd_template.display());
    }

    let sweep_abs = fs::canonicalize(sweep_tsv)?;

    let mut ids: Vec<&String> = sample_ids.iter().collect();
    ids.sort();
    let ids_r = format!(
        "!r c({})",
        ids.iter()
            .map(|s| format!("\"{}\"", s))
            .collect::<Vec<_>>()
            .join(", ")
    );

    let swept_r = if swept_params.is_empty() {
        "!r c()".to_string()
    } else {
        format!(
            "!r c({})",
            swept_params
                .iter()
                .map(|s| format!("\"{}\"", s))
                .collect::<Vec<_>>()
                .join(", ")
        )
    };

    let summary_abs = fs::canonicalize(summary_tsv)?;
    let params_abs = fs::canonicalize(params_path)?;

    let summary_str = summary_abs.to_str().unwrap_or("").to_string();
    let params = vec![
        ("sweep_file", sweep_abs.to_str().unwrap_or("")),
        ("summary_file", &summary_str),
        ("sample_ids", &ids_r),
        ("swept_params", &swept_r),
        ("params_file", params_abs.to_str().unwrap_or("")),
    ];

    let template_content = std::fs::read_to_string(&rmd_template)
        .with_context(|| format!("Failed to read template: {}", rmd_template.display()))?;

    let output_content = substitute_rmd_params(&template_content, &params);

    let html_path = if output_path.is_absolute() {
        output_path.to_path_buf()
    } else {
        std::env::current_dir()?.join(output_path)
    };
    let rmd_path = rmd_output_path(&html_path);
    std::fs::write(&rmd_path, &output_content)
        .with_context(|| format!("Failed to write RMarkdown file: {}", rmd_path.display()))?;

    log::info!("RMarkdown file written: {}", rmd_path.display());
    log::info!(
        "Edit and render with: Rscript -e 'rmarkdown::render(\"{}\")'",
        rmd_path.display()
    );
    Ok(())
}

fn generate_report(
    sweep_tsv: &Path,
    summary_tsv: &Path,
    sample_ids: &HashSet<String>,
    swept_params: &[String],
    params_path: &Path,
    output_path: &Path,
) -> Result<()> {
    let r_dir =
        rscript::find_r_dir().ok_or_else(|| anyhow::anyhow!("Cannot find R scripts directory."))?;

    let script = r_dir.join("coverage_curve.R");
    if !script.exists() {
        bail!("Coverage curve R script not found: {}", script.display());
    }

    let sweep_abs = fs::canonicalize(sweep_tsv)?;
    let summary_abs = fs::canonicalize(summary_tsv)?;
    let params_abs = fs::canonicalize(params_path)?;
    let output_abs = if output_path.is_absolute() {
        output_path.to_path_buf()
    } else {
        std::env::current_dir()?.join(output_path)
    };

    let sweep_str = sweep_abs.to_str().unwrap_or("");
    let summary_str = summary_abs.to_str().unwrap_or("");
    let params_str = params_abs.to_str().unwrap_or("");
    let output_str = output_abs.to_str().unwrap_or("");

    let mut ids: Vec<&String> = sample_ids.iter().collect();
    ids.sort();
    let ids_str = ids.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(",");

    let swept_str = swept_params.join(",");

    rscript::run_rscript(
        &script,
        &[
            "--sweep",
            sweep_str,
            "--summary",
            summary_str,
            "--sample-ids",
            &ids_str,
            "--swept-params",
            &swept_str,
            "--params",
            params_str,
            "--output",
            output_str,
        ],
    )
}
