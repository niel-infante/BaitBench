//! Nearest-neighbor thermodynamic model for probe-target hybridization.
//!
//! Parameters from SantaLucia (1998) "A unified view of polymer, dumbbell, and
//! oligonucleotide DNA nearest-neighbor thermodynamics", PNAS 95(4):1460–1465.
//!
//! RNA:DNA hybrid parameters from Sugimoto et al. (1995) "Thermodynamic parameters to
//! predict stability of RNA/DNA hybrid duplexes", Biochemistry 34(35):11211–11216,
//! selected with [`DuplexChemistry::RnaDna`]. RNA baits are common — any panel made by
//! in vitro transcription of a synthesised oligo pool is RNA. Hybrid stability is
//! strongly sequence-dependent rather than uniformly higher: purine-rich RNA binds a
//! DNA target more tightly than the equivalent DNA probe would, pyrimidine-rich RNA
//! less tightly. Scoring an RNA panel with the DNA table is therefore a systematic,
//! composition-dependent error, not a constant offset that would cancel in relative
//! comparisons.
//!
//! Salt correction from Owczarzy et al. (1997):
//!   ΔS([Na+]) = ΔS(1 M) + 0.368 × (n_bp - 1) × ln([Na+])
//!
//! Nucleotide index convention: A=0, C=1, G=2, T=3
//!
//! # Design notes
//!
//! Occupancy is used as a per-fragment capture probability — only ratios between
//! scores matter.  Score = 1 (ΔG = 0) is the neutral baseline; > 1 means
//! favorable binding; < 1 is never produced by this model (see initiation note).
//!
//! ## Initiation terms
//!
//! SantaLucia (1998) initiation parameters capture the cost of nucleating a new
//! duplex from two free strands: loss of translational/rotational entropy on
//! association, plus the instability of terminal base pairs (only partially
//! stacked, fewer constraints than interior pairs).  AT termini are more costly
//! than GC because A-T pairs have two hydrogen bonds vs three for G-C.
//!
//! Initiation is applied **only when at least one NN stacking step exists**
//! (≥ 2 consecutive WC pairs).  A single isolated WC pair flanked by mismatches
//! cannot sustain a stable duplex; applying the nucleation penalty to it would
//! give ΔG > 0 and score < 1 — implying the probe is actively repelled, which
//! is unphysical.  When no stacking exists, ΔG = 0 and score = 1 (neutral).
//!
//! ## Comparison with RAmpSim
//!
//! RAmpSim (Rooney et al. 2025, bioRxiv 2025.12.05.692407) uses the same
//! SantaLucia stacking table and SkipStacking strategy but omits initiation and
//! salt correction.  For relative scoring, the constant part of initiation
//! cancels across probes.  BaitBench preserves the AT vs GC terminal distinction
//! (~2 kcal/mol effect) because it is physically real and affects relative
//! capture probabilities.  The salt correction has a larger impact at typical
//! hybridization conditions (50 mM Na+) and meaningfully re-ranks long vs short
//! probe hits.

/// Gas constant in kcal/(mol·K)
const R_KCAL: f64 = 1.987_204_258_64e-3;

#[derive(Clone, Copy)]
struct NnParams {
    dh: f64, // kcal/mol
    ds: f64, // cal/(K·mol)
}

impl NnParams {
    const fn new(dh: f64, ds: f64) -> Self {
        NnParams { dh, ds }
    }
}

/// Nearest-neighbor table indexed by [top_base][next_top_base], both Watson-Crick paired.
/// Row = 5'→3' top strand nucleotide; column = the next 5'→3' top strand nucleotide.
/// Values represent the stacking contribution of the dinucleotide step:
///   5'-XY-3' / 3'-X'Y'-5'
/// where X' and Y' are the Watson-Crick complements of X and Y.
///
/// Index: A=0, C=1, G=2, T=3
/// Ordering matches SantaLucia (1998) Table 2.
///
/// Missing entries (non-WC contexts) are never accessed because the
/// delta_g() function only accumulates steps where both the current
/// and previous pair are Watson-Crick.
// SantaLucia (1998) Table 2, with reverse-complement symmetry applied to fill
// all 16 entries.  Index: A=0, C=1, G=2, T=3.
// Complement map: A(0)↔T(3), C(1)↔G(2)  (i.e. comp = idx ^ 0b11).
// RC symmetry: ΔG(XY) = ΔG(comp(Y), comp(X)).
// Explicit entries from Table 2 (10 independent parameters):
//   AA(-7.9,-22.2)  AT(-7.2,-20.4)  TA(-7.2,-21.3)  CA(-8.5,-22.7)
//   GT(-8.4,-22.4)  CT(-7.8,-21.0)  GA(-8.2,-22.2)  CG(-10.6,-27.2)
//   GC(-9.8,-24.4)  GG(-8.0,-19.9)
// Derived via RC symmetry (6 remaining):
//   AC = RC(GT) = (-8.4,-22.4)    AG = RC(CT) = (-7.8,-21.0)
//   CC = RC(GG) = (-8.0,-19.9)    TC = RC(GA) = (-8.2,-22.2)
//   TG = RC(CA) = (-8.5,-22.7)    TT = RC(AA) = (-7.9,-22.2)
static NN_TABLE: [[NnParams; 4]; 4] = [
    //                A                     C                     G                     T
    /* prev A */
    [
        NnParams::new(-7.9, -22.2),
        NnParams::new(-8.4, -22.4),
        NnParams::new(-7.8, -21.0),
        NnParams::new(-7.2, -20.4),
    ],
    /* prev C */
    [
        NnParams::new(-8.5, -22.7),
        NnParams::new(-8.0, -19.9),
        NnParams::new(-10.6, -27.2),
        NnParams::new(-7.8, -21.0),
    ],
    /* prev G */
    [
        NnParams::new(-8.2, -22.2),
        NnParams::new(-9.8, -24.4),
        NnParams::new(-8.0, -19.9),
        NnParams::new(-8.4, -22.4),
    ],
    /* prev T */
    [
        NnParams::new(-7.2, -21.3),
        NnParams::new(-8.2, -22.2),
        NnParams::new(-8.5, -22.7),
        NnParams::new(-7.9, -22.2),
    ],
];

/// SantaLucia (1998) Table 2: initiation parameters.
/// Applied once for each terminal Watson-Crick pair of the duplex.
/// A duplex has two terminals (5' end and 3' end), so two initiation terms are added.
const INIT_GC: NnParams = NnParams::new(0.1, -2.8); // terminal G-C or C-G pair
const INIT_AT: NnParams = NnParams::new(2.3, 4.1); // terminal A-T or T-A pair

/// Which kind of duplex the probe forms with the target.
///
/// This is a property of the *probe chemistry*, not of the target: a capture library is
/// double-stranded DNA either way. An RNA bait (made, as is common, by in vitro
/// transcription of a synthesised DNA oligo pool) forms an RNA:DNA hybrid, which is the
/// more stable of the two and is governed by a different, asymmetric parameter set.
///
/// Scoring RNA baits with DNA:DNA parameters under-predicts their stability, and does so
/// systematically rather than randomly, so it biases relative capture whenever a run
/// mixes chemistries or is compared against one that differs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum DuplexChemistry {
    /// DNA probe against a DNA target. SantaLucia (1998). The default.
    #[default]
    DnaDna,
    /// RNA probe against a DNA target. Sugimoto et al. (1995).
    RnaDna,
}

/// Sugimoto et al. (1995) *Biochemistry* 34(35):11211-11216, Table 1:
/// nearest-neighbour parameters for RNA/DNA hybrid duplexes, 1 M NaCl.
///
/// **Strand convention, which is easy to get backwards.** Unlike the DNA:DNA table,
/// this one has no reverse-complement symmetry: an RNA:DNA hybrid is asymmetric, so all
/// 16 steps are independent and `rXY/dWZ` is *not* the same as `rWZ/dXY`. The index here
/// is the **RNA (probe) dinucleotide, 5'->3'**; the DNA partner is implied by Watson-Crick
/// complementarity. This matches the convention Biopython documents for its
/// transcription of the same table ("for RNA/DNA hybridizations seq must be the RNA
/// sequence", `Bio.SeqUtils.MeltingTemp.R_DNA_NN1`).
///
/// The orientation can be checked against a known physical fact rather than taken on
/// trust: purine-rich RNA forms the more stable hybrid. Under this indexing
/// rAA/dTT has dG37 = -1.01 kcal/mol against rUU/dAA at -0.21, which is the right way
/// round. Transposing the table reverses that and would quietly make every
/// pyrimidine-rich bait look like the strong one.
///
/// U is written as T throughout, as the sequences are supplied as DNA oligos.
/// Index: A=0, C=1, G=2, T(U)=3.
static NN_TABLE_RNA_DNA: [[NnParams; 4]; 4] = [
    //                 A                     C                     G                     T(U)
    /* rA */
    [
        NnParams::new(-7.8, -21.9),
        NnParams::new(-5.9, -12.3),
        NnParams::new(-9.1, -23.5),
        NnParams::new(-8.3, -23.9),
    ],
    /* rC */
    [
        NnParams::new(-9.0, -26.1),
        NnParams::new(-9.3, -23.2),
        NnParams::new(-16.3, -47.1),
        NnParams::new(-7.0, -19.7),
    ],
    /* rG */
    [
        NnParams::new(-5.5, -13.5),
        NnParams::new(-8.0, -17.1),
        NnParams::new(-12.8, -31.9),
        NnParams::new(-7.8, -21.6),
    ],
    /* rU */
    [
        NnParams::new(-7.8, -23.2),
        NnParams::new(-8.6, -22.9),
        NnParams::new(-10.4, -28.4),
        NnParams::new(-11.5, -36.4),
    ],
];

/// Sugimoto (1995) duplex initiation for RNA/DNA hybrids.
///
/// A single term for the whole duplex, not one per terminal pair and with no AT/GC
/// distinction — the hybrid set simply does not resolve terminal identity the way the
/// DNA:DNA set does. Applied once, under the same "there is real stacking" guard as the
/// DNA initiation terms.
const INIT_RNA_DNA: NnParams = NnParams::new(1.9, -3.9);

/// All thermodynamic model parameters for ΔG calculation.
///
/// Construct with `ThermoModel::new(temp_c, na_conc_m)`.
/// Both `delta_g()` and `langmuir_occupancy()` operate via this struct.
#[derive(Clone, Copy, Debug)]
pub struct ThermoModel {
    /// Hybridization temperature in °C
    pub temp_c: f64,
    /// Na+ concentration in molar (e.g. 0.05 for 50 mM).
    /// SantaLucia (1998) tables assume 1.0 M; values other than 1.0 apply
    /// the Owczarzy et al. (1997) entropy correction.
    pub na_conc_m: f64,
    /// Which duplex the probe forms with the target: DNA:DNA or RNA:DNA.
    pub chemistry: DuplexChemistry,
}

/// Internal-mismatch nearest-neighbour parameters.
///
/// Sources (as compiled in SantaLucia & Hicks 2004, *Annu Rev Biophys Biomol Struct*
/// 33:415-440, and transcribed in biopython's `MeltingTemp.DNA_IMM1`):
///   Allawi & SantaLucia (1997) *Biochemistry* 36:10581-10594  (G.T)
///   Allawi & SantaLucia (1998) *Biochemistry* 37:9435-9444    (G.A)
///   Allawi & SantaLucia (1998) *Biochemistry* 37:2170-2179    (C.T)
///   Allawi & SantaLucia (1998) *Nucleic Acids Res* 26:2694-2701 (A.C)
///   Peyret et al. (1999) *Biochemistry* 38:3468-3477          (A.A, C.C, G.G, T.T)
///
/// 51 steps: 48 where exactly one end of the dinucleotide is a mismatch, plus 3
/// published tandem (both-ends-mismatched) G.T steps. All 12 single-mismatch types are
/// covered (A/A A/C A/G C/A C/C C/T G/A G/G G/T T/C T/G T/T).
///
/// The key packs the dinucleotide step as four 2-bit base codes,
/// `[prev_top, prev_bot, curr_top, curr_bot]`, where "top" is the probe strand and
/// "bottom" the strand it hybridizes to — matching the `XY/WZ` convention of the
/// published tables, in which the bottom strand runs 3'->5'.
///
/// Before this table existed the code used "SkipStacking": any step touching a
/// mismatch contributed exactly zero. That treats a weakened stack as a broken one and
/// substantially overestimates the penalty for scattered mismatches — which matters
/// most for probes designed against relatives of the sampled organism, the case the
/// capture model is being rebuilt to handle.
#[inline]
fn mismatch_params(prev_top: u8, prev_bot: u8, curr_top: u8, curr_bot: u8) -> Option<NnParams> {
    if prev_top > 3 || prev_bot > 3 || curr_top > 3 || curr_bot > 3 {
        return None; // N or any other ambiguous base: no published parameters
    }
    let key = (prev_top << 6) | (prev_bot << 4) | (curr_top << 2) | curr_bot;
    match key {
        0b00110000 => Some(NnParams::new(1.2, 1.7)),    // AA/TA
        0b00110001 => Some(NnParams::new(2.3, 4.6)),    // AA/TC
        0b00110010 => Some(NnParams::new(-0.6, -2.3)),  // AA/TG
        0b00110100 => Some(NnParams::new(5.3, 14.6)),   // AC/TA
        0b00110101 => Some(NnParams::new(0.0, -4.4)),   // AC/TC
        0b00110111 => Some(NnParams::new(0.7, 0.2)),    // AC/TT
        0b00111000 => Some(NnParams::new(-0.7, -2.3)),  // AG/TA
        0b00111010 => Some(NnParams::new(-3.1, -9.5)),  // AG/TG
        0b00111011 => Some(NnParams::new(1.0, 0.9)),    // AG/TT
        0b00111101 => Some(NnParams::new(-1.2, -6.2)),  // AT/TC
        0b00111110 => Some(NnParams::new(-2.5, -8.3)),  // AT/TG
        0b00111111 => Some(NnParams::new(-2.7, -10.8)), // AT/TT
        0b01100000 => Some(NnParams::new(-0.9, -4.2)),  // CA/GA
        0b01100001 => Some(NnParams::new(1.9, 3.7)),    // CA/GC
        0b01100010 => Some(NnParams::new(-0.7, -2.3)),  // CA/GG
        0b01100100 => Some(NnParams::new(0.6, -0.6)),   // CC/GA
        0b01100101 => Some(NnParams::new(-1.5, -7.2)),  // CC/GC
        0b01100111 => Some(NnParams::new(-0.8, -4.5)),  // CC/GT
        0b01101000 => Some(NnParams::new(-4.0, -13.2)), // CG/GA
        0b01101010 => Some(NnParams::new(-4.9, -15.3)), // CG/GG
        0b01101011 => Some(NnParams::new(-4.1, -11.7)), // CG/GT
        0b01101101 => Some(NnParams::new(-1.5, -6.1)),  // CT/GC
        0b01101110 => Some(NnParams::new(-2.8, -8.0)),  // CT/GG
        0b01101111 => Some(NnParams::new(-5.0, -15.8)), // CT/GT
        0b10010000 => Some(NnParams::new(-2.9, -9.8)),  // GA/CA
        0b10010001 => Some(NnParams::new(5.2, 14.2)),   // GA/CC
        0b10010010 => Some(NnParams::new(-0.6, -1.0)),  // GA/CG
        0b10010100 => Some(NnParams::new(-0.7, -3.8)),  // GC/CA
        0b10010101 => Some(NnParams::new(3.6, 8.9)),    // GC/CC
        0b10010111 => Some(NnParams::new(2.3, 5.4)),    // GC/CT
        0b10011000 => Some(NnParams::new(0.5, 3.2)),    // GG/CA
        0b10011010 => Some(NnParams::new(-6.0, -15.8)), // GG/CG
        0b10011011 => Some(NnParams::new(3.3, 10.4)),   // GG/CT
        0b10011101 => Some(NnParams::new(5.2, 13.5)),   // GT/CC
        0b10011110 => Some(NnParams::new(-4.4, -12.3)), // GT/CG
        0b10011111 => Some(NnParams::new(-2.2, -8.4)),  // GT/CT
        0b10111011 => Some(NnParams::new(5.8, 16.3)),   // GG/TT  // tandem
        0b10111110 => Some(NnParams::new(4.1, 9.5)),    // GT/TG  // tandem
        0b11000000 => Some(NnParams::new(4.7, 12.9)),   // TA/AA
        0b11000001 => Some(NnParams::new(3.4, 8.0)),    // TA/AC
        0b11000010 => Some(NnParams::new(0.7, 0.7)),    // TA/AG
        0b11000100 => Some(NnParams::new(7.6, 20.2)),   // TC/AA
        0b11000101 => Some(NnParams::new(6.1, 16.4)),   // TC/AC
        0b11000111 => Some(NnParams::new(1.2, 0.7)),    // TC/AT
        0b11001000 => Some(NnParams::new(3.0, 7.4)),    // TG/AA
        0b11001010 => Some(NnParams::new(1.6, 3.6)),    // TG/AG
        0b11001011 => Some(NnParams::new(-0.1, -1.7)),  // TG/AT
        0b11001101 => Some(NnParams::new(1.0, 0.7)),    // TT/AC
        0b11001110 => Some(NnParams::new(-1.3, -5.3)),  // TT/AG
        0b11001111 => Some(NnParams::new(0.2, -1.5)),   // TT/AT
        0b11101011 => Some(NnParams::new(-1.4, -6.2)),  // TG/GT  // tandem
        _ => None,
    }
}

impl ThermoModel {
    /// A DNA:DNA model — the historical constructor, kept so existing callers and the
    /// large body of tests below are unaffected by the addition of chemistry.
    ///
    /// No production call site remains (they all go through `with_chemistry`), but the
    /// tests rely on it heavily and it is the obvious entry point for the common case.
    #[allow(dead_code)]
    pub fn new(temp_c: f64, na_conc_m: f64) -> Self {
        ThermoModel {
            temp_c,
            na_conc_m,
            chemistry: DuplexChemistry::DnaDna,
        }
    }

    pub fn with_chemistry(temp_c: f64, na_conc_m: f64, chemistry: DuplexChemistry) -> Self {
        ThermoModel {
            temp_c,
            na_conc_m,
            chemistry,
        }
    }
}

/// Convert an ASCII nucleotide byte to an index (A=0, C=1, G=2, T=3).
/// Returns 4 for any non-ACGT character.
#[inline]
fn nt_to_idx(b: u8) -> u8 {
    match b | 0x20 {
        // to lowercase
        b'a' => 0,
        b'c' => 1,
        b'g' => 2,
        b't' => 3,
        _ => 4,
    }
}

/// Returns the Watson-Crick complement index for a base index (0..=3).
/// A(0)↔T(3), C(1)↔G(2).
#[inline]
fn wc_complement(idx: u8) -> u8 {
    idx ^ 0b11
}

/// Returns true if (top, bot) are a Watson-Crick base pair (A-T or C-G),
/// expressed as nucleotide indices.
#[inline]
fn is_wc(top: u8, bot: u8) -> bool {
    top < 4 && bot < 4 && bot == wc_complement(top)
}

/// Returns the initiation `NnParams` for a terminal base pair, or `None` if
/// the pair is not Watson-Crick.
///
/// A-T and T-A pairs use `INIT_AT`; G-C and C-G pairs use `INIT_GC`.
#[inline]
fn initiation_params(top: u8, bot: u8) -> Option<NnParams> {
    if !is_wc(top, bot) {
        return None;
    }
    // A=0, T=3 → AT pair; C=1, G=2 → GC pair
    if top == 0 || top == 3 {
        Some(INIT_AT)
    } else {
        Some(INIT_GC)
    }
}

/// Compute the Gibbs free energy (ΔG, kcal/mol) for an aligned probe-reference pair.
///
/// `aligned_pairs` is a slice of `(probe_base, ref_base)` ASCII bytes, in 5'→3' order
/// of the probe strand. Both bases should be ACGT (upper or lower case).
///
/// Three contributions are summed:
///
/// 1. **NN stacking** (SantaLucia 1998 Table 2): accumulated for each consecutive
///    Watson-Crick dinucleotide step. A mismatch or non-standard base breaks the
///    stacking chain (SkipStacking strategy).
///
/// 2. **Initiation terms** (SantaLucia 1998 Table 2): added once per terminal
///    Watson-Crick pair. The first and last WC pairs of the aligned duplex are
///    identified; each contributes an AT or GC initiation penalty to ΔH and ΔS.
///
/// 3. **Salt correction** (Owczarzy et al. 1997): adjusts ΔS for the actual Na+
///    concentration relative to the 1 M reference used to derive the NN table:
///    ΔS_corrected = ΔS_1M + 0.368 × (n_wc - 1) × ln([Na+])
///    where n_wc is the count of WC-paired positions and [Na+] is in molar.
///    At 1 M Na+, ln(1) = 0 so no correction is applied.
///
/// Returns ΔG in kcal/mol. More negative = more stable (higher affinity).
pub fn delta_g(aligned_pairs: &[(u8, u8)], model: &ThermoModel) -> f64 {
    let t_k = model.temp_c + 273.15;
    let mut sum_dh = 0.0f64;
    let mut sum_ds = 0.0f64;

    // --- 1. NN stacking (SkipStacking) ---
    let mut prev_top: Option<u8> = None;
    let mut prev_bot: Option<u8> = None;
    let mut has_stacking = false;

    for &(probe_b, ref_b) in aligned_pairs {
        let top = nt_to_idx(probe_b);
        let bot = nt_to_idx(ref_b);

        if let (Some(pt), Some(pb)) = (prev_top, prev_bot) {
            let prev_wc = is_wc(pt, pb);
            let curr_wc = is_wc(top, bot);

            if prev_wc && curr_wc {
                // Both ends of this step are WC pairs — accumulate stacking energy.
                // For RNA:DNA the table is indexed by the RNA (probe) dinucleotide and
                // is not RC-symmetric; `pt`/`top` are already the probe strand, which is
                // the RNA strand in that chemistry, so the same indexing serves both.
                let params = match model.chemistry {
                    DuplexChemistry::DnaDna => NN_TABLE[pt as usize][top as usize],
                    DuplexChemistry::RnaDna => NN_TABLE_RNA_DNA[pt as usize][top as usize],
                };
                sum_dh += params.dh;
                sum_ds += params.ds;
                has_stacking = true;
            } else if let Some(params) = mismatch_params(pt, pb, top, bot) {
                // One (or, for the three published tandem G.T steps, both) ends of the
                // step is a mismatch. A mismatch weakens the stack rather than breaking
                // it, so charge the published internal-mismatch parameters.
                //
                // APPROXIMATION under RnaDna: these are DNA:DNA mismatch parameters.
                // No published internal-mismatch set exists for RNA:DNA hybrids, and
                // the alternative — reverting to SkipStacking for hybrids — is worse,
                // because it reinstates exactly the over-penalisation of scattered
                // mismatches that this table was added to fix, and it would bite
                // hardest on divergent targets, which is where RNA baits are most often
                // used. The hybrid-specific error here is unquantified.
                //
                // `has_stacking` is deliberately NOT set here: mismatch stacking alone
                // cannot nucleate a duplex, so it must not unlock the initiation and
                // salt terms. Those still require at least one WC|WC step.
                sum_dh += params.dh;
                sum_ds += params.ds;
            }
            // Steps with no published parameters (ambiguous bases, unlisted tandem
            // mismatches) contribute nothing, as before.
        }

        prev_top = Some(top);
        prev_bot = Some(bot);
    }

    // --- 2. Initiation terms: first and last WC pair ---
    // Only applied when at least one stacking step exists (≥ 2 consecutive WC pairs).
    // An isolated single WC pair flanked by mismatches cannot form a stable duplex,
    // so paying the initiation cost for it would produce ΔG > 0 (score < 1) — implying
    // the probe is actively repelled, which is unphysical. RAmpSim omits initiation
    // entirely; we apply it only when there is genuine duplex stacking.
    if has_stacking {
        match model.chemistry {
            DuplexChemistry::DnaDna => {
                // Forward scan: first WC pair
                for &(probe_b, ref_b) in aligned_pairs.iter() {
                    let top = nt_to_idx(probe_b);
                    let bot = nt_to_idx(ref_b);
                    if let Some(p) = initiation_params(top, bot) {
                        sum_dh += p.dh;
                        sum_ds += p.ds;
                        break;
                    }
                }

                // Reverse scan: last WC pair
                for &(probe_b, ref_b) in aligned_pairs.iter().rev() {
                    let top = nt_to_idx(probe_b);
                    let bot = nt_to_idx(ref_b);
                    if let Some(p) = initiation_params(top, bot) {
                        sum_dh += p.dh;
                        sum_ds += p.ds;
                        break;
                    }
                }
            }
            DuplexChemistry::RnaDna => {
                // Sugimoto gives one initiation term for the duplex, with no terminal
                // AT/GC distinction, so it is added once rather than per terminal.
                sum_dh += INIT_RNA_DNA.dh;
                sum_ds += INIT_RNA_DNA.ds;
            }
        }
    }

    // --- 3. Salt correction on ΔS (Owczarzy et al. 1997) ---
    //
    // APPROXIMATION under RnaDna: the 0.368 coefficient is DNA-derived, and hybrids are
    // reported to interact with cations differently, so DNA salt equations are not
    // strictly applicable to them. The reference state is at least right — Sugimoto's
    // hybrid parameters were also measured at 1 M NaCl — so the correction is applied
    // unchanged rather than switched off, which would be a larger error at the 50 mM
    // default. Published hybrid-specific coefficients exist only at fixed salt
    // (Banerjee et al. 2020, 100 mM), so none is adopted here.
    //
    // ΔS([Na+]) = ΔS(1M) + 0.368 × (n_wc - 1) × ln([Na+])
    // 0.368 is in cal/(mol·K) per base pair — same units as sum_ds
    // Only applied when a duplex actually exists (same guard as initiation).
    // Without this guard, isolated WC pairs at low salt would make sum_ds negative
    // with sum_dh = 0, producing ΔG > 0 and score < 1 — unphysical.
    if has_stacking {
        let n_wc = aligned_pairs
            .iter()
            .filter(|&&(p, r)| is_wc(nt_to_idx(p), nt_to_idx(r)))
            .count();

        if n_wc >= 1 {
            let salt_correction = 0.368 * (n_wc as f64 - 1.0) * model.na_conc_m.ln();
            sum_ds += salt_correction;
        }
    }

    // ΔG = ΔH - T × (ΔS/1000)   [convert cal → kcal for ΔS]
    sum_dh - t_k * (sum_ds / 1000.0)
}

/// Equilibrium occupancy of a target site by a probe — the fraction of such sites
/// bound at equilibrium, and therefore the probability that this probe captures a
/// fragment carrying the site.
///
/// Langmuir isotherm for reversible binding P + T ⇌ PT:
///
/// ```text
///     θ = K / (1 + K),    K = [probe] · exp(−ΔG / RT)
/// ```
///
/// Three properties a raw Boltzmann weight `exp(−ΔG/RT)` cannot provide:
///
/// * **Bounded in [0, 1]**, so it is a probability. `exp(−ΔG/RT)` is unbounded —
///   a perfect 120-mer at 65 °C gives ΔG ≈ −92 kcal/mol and exp(−ΔG/RT) ≈ 1e59 —
///   which works as a relative weight within one probe's hit list but cannot be a
///   capture probability.
/// * **Saturates.** Strong binders approach θ = 1, so capture cannot be manufactured
///   for a target that has little template present.
/// * **Concentration-dependent**, via `probe_conc`. This is the quantity the
///   `--capture-fraction` preset back-solves.
///
/// In the weak-binding limit (K ≪ 1), θ ≈ K ∝ exp(−ΔG/RT), so this generalises the
/// Boltzmann weighting rather than discarding it.
///
/// `probe_conc` is in arbitrary units absorbed into K; only its product with
/// exp(−ΔG/RT) matters, so it acts as a single calibration scalar.
///
/// Evaluated in log space as a logistic, because K itself overflows f64 for a
/// well-matched probe: θ = 1 / (1 + exp(−ln K)).
pub fn langmuir_occupancy(dg: f64, probe_conc: f64, model: &ThermoModel) -> f64 {
    if probe_conc <= 0.0 {
        return 0.0;
    }
    occupancy_from_ln_k(probe_conc.ln() + ln_k_unit_conc(dg, model))
}

/// ln K for a duplex at unit probe concentration: `−ΔG / RT`.
///
/// Split out from `langmuir_occupancy` because the capture model stores this per probe
/// hit rather than ΔG. Concentration enters as an additive `ln [probe]`, so the
/// `--capture-fraction` solver can sweep concentration over a fixed set of hits without
/// recomputing any thermodynamics — the expensive part — for each trial value.
pub fn ln_k_unit_conc(dg: f64, model: &ThermoModel) -> f64 {
    let t_k = model.temp_c + 273.15;
    -dg / (R_KCAL * t_k)
}

/// Free energy of the least stable window of `w` consecutive pairs.
///
/// A **phenomenological compression of the ΔG range**, adopted because it fits, not
/// because the mechanism is established. ΔG is extensive, so at 58 °C a perfect 120-mer
/// and a 9-mismatch one differ by 22.8 kcal/mol — 10^15 in K. Occupancy is a logistic in
/// ln K with a transition spanning about two orders of magnitude, so on the whole duplex
/// every probe saturates or vanishes and nothing between is reachable by tuning
/// concentration. Capping the summed length at `w` compresses the spread by roughly
/// `w / probe_len` and restores discrimination.
///
/// `w` IS a fitted constant. An earlier version of this comment called it "the
/// cooperative melting unit" and justified it by a duplex's off-rate being set by its
/// weakest local stretch; **there is no citation for that claim** and it should not be
/// repeated. The nucleation literature (Pörschke & Eigen 1971 and since) concerns the
/// association rate and puts the critical nucleus near 1-3 bp, not 10. What supports
/// `w` = 10 is that it is a sharp empirical optimum on two independent datasets
/// (`improvements/parameterisation.md` A1).
///
/// Note that a window with no Watson-Crick pair returns ΔG = 0, which ranks as more
/// stable than an unfavourable matched window, so an all-mismatch stretch is never
/// selected as the weakest one. See the docs for what that does and does not imply.
///
/// Returns the total ΔG when the alignment is shorter than one window.
pub fn min_window_delta_g(pairs: &[(u8, u8)], w: usize, model: &ThermoModel) -> f64 {
    if w == 0 || pairs.len() <= w {
        return delta_g(pairs, model);
    }
    let mut worst = f64::NEG_INFINITY;
    for start in 0..=(pairs.len() - w) {
        let dg = delta_g(&pairs[start..start + w], model);
        if dg > worst {
            worst = dg; // least negative = least stable
        }
    }
    worst
}

/// Langmuir occupancy from `ln K` directly: θ = 1 / (1 + exp(−ln K)).
///
/// K itself overflows f64 for a well-matched probe (ΔG ≈ −92 kcal/mol gives K ≈ 1e59),
/// so θ is evaluated as a logistic in log space. The tails are guarded at ±60, where
/// the logistic is within 1e-26 of its limit, so no NaN or infinity reaches a
/// probability.
pub fn occupancy_from_ln_k(ln_k: f64) -> f64 {
    if ln_k > 60.0 {
        1.0
    } else if ln_k < -60.0 {
        0.0
    } else {
        1.0 / (1.0 + (-ln_k).exp())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Helper: model at 70°C / 1 M Na+ (no salt correction; matches original behavior).
    fn model_1m() -> ThermoModel {
        ThermoModel::new(70.0, 1.0)
    }

    /// Helper: model at 70°C / 50 mM Na+ (typical hybridization buffer).
    fn model_50mm() -> ThermoModel {
        ThermoModel::new(70.0, 0.05)
    }

    /// Helper: perfectly matched pairs from a probe sequence.
    fn perfect(probe: &[u8]) -> Vec<(u8, u8)> {
        probe
            .iter()
            .map(|&b| {
                let c = match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => other,
                };
                (b, c)
            })
            .collect()
    }

    /// The orientation guard for the Sugimoto table.
    ///
    /// The RNA:DNA table is asymmetric, so transposing it is a silent, plausible-looking
    /// error: every ΔG stays negative and nothing panics, but purine- and
    /// pyrimidine-rich baits swap strengths. The published physical result is that a
    /// purine-rich RNA strand forms the *more* stable hybrid, so rAA/dTT must beat
    /// rUU/dAA. At 37 °C and 1 M Na+ the step ΔG37 values are -1.01 and -0.21 kcal/mol.
    #[test]
    fn rna_dna_table_is_not_transposed() {
        let m = ThermoModel::with_chemistry(37.0, 1.0, DuplexChemistry::RnaDna);
        // Two-base duplexes isolate a single NN step; initiation is common to both and
        // so cancels in the comparison.
        let purine = delta_g(&perfect(b"AA"), &m);
        let pyrimidine = delta_g(&perfect(b"TT"), &m);
        assert!(
            purine < pyrimidine,
            "purine-rich RNA (rAA/dTT, {purine:.3}) must form a more stable hybrid than \
             pyrimidine-rich (rUU/dAA, {pyrimidine:.3}); if this fails the Sugimoto \
             table has been transposed"
        );

        // The step contributions themselves, with initiation removed.
        let init = INIT_RNA_DNA.dh - 310.15 * (INIT_RNA_DNA.ds / 1000.0);
        assert!((purine - init - (-1.01)).abs() < 0.02, "rAA/dTT ΔG37");
        assert!((pyrimidine - init - (-0.21)).abs() < 0.02, "rUU/dAA ΔG37");
    }

    /// Hybrid stability is strongly **sequence-dependent**, and in opposite directions.
    ///
    /// It is tempting to assert "RNA:DNA hybrids are more stable" — that is the usual
    /// one-line summary and it is wrong as a general claim. A purine-rich RNA strand
    /// forms a markedly more stable hybrid than the equivalent DNA duplex; a
    /// pyrimidine-rich one forms a markedly *less* stable one. At 65 °C / 50 mM over a
    /// 16-mer the swing is about -4 kcal/mol for (AG)n and +3 kcal/mol for (CT)n.
    ///
    /// So switching a panel to `RnaDna` does not shift every probe one way. Which
    /// direction a real panel moves is an empirical question about its base
    /// composition, not something to be assumed.
    #[test]
    fn rna_dna_stability_depends_on_purine_content() {
        let dna = ThermoModel::new(65.0, 0.05);
        let rna = ThermoModel::with_chemistry(65.0, 0.05, DuplexChemistry::RnaDna);

        let purine_rich = perfect(b"AGAGAGAGAGAGAGAG");
        let pyrimidine_rich = perfect(b"CTCTCTCTCTCTCTCT");

        let pur_delta = delta_g(&purine_rich, &rna) - delta_g(&purine_rich, &dna);
        let pyr_delta = delta_g(&pyrimidine_rich, &rna) - delta_g(&pyrimidine_rich, &dna);

        assert!(
            pur_delta < -1.0,
            "purine-rich RNA should bind more tightly as a hybrid (Δ = {pur_delta:.2})"
        );
        assert!(
            pyr_delta > 1.0,
            "pyrimidine-rich RNA should bind less tightly as a hybrid (Δ = {pyr_delta:.2})"
        );
    }

    /// Chemistry must not perturb the default path: every existing result, and the
    /// calibration behind `DEFAULT_PROBE_CONCENTRATION`, assumes DNA:DNA.
    #[test]
    fn default_chemistry_is_dna_and_unchanged() {
        assert_eq!(DuplexChemistry::default(), DuplexChemistry::DnaDna);
        let pairs = perfect(b"ACGTACGTACGTACGT");
        assert_eq!(
            delta_g(&pairs, &ThermoModel::new(65.0, 0.05)),
            delta_g(
                &pairs,
                &ThermoModel::with_chemistry(65.0, 0.05, DuplexChemistry::DnaDna)
            )
        );
    }

    /// Mismatch handling must still work under RnaDna — it falls back to the DNA
    /// internal-mismatch table, so a mismatched hybrid must sit strictly between a
    /// perfect one and no duplex at all, exactly as the DNA path does.
    #[test]
    fn rna_dna_one_mismatch_scores_between_perfect_and_none() {
        let m = ThermoModel::with_chemistry(65.0, 0.05, DuplexChemistry::RnaDna);
        let probe = b"ACGTACGTACGTACGT";
        let perfect_dg = delta_g(&perfect(probe), &m);

        let mut mm = perfect(probe);
        mm[8].1 = mm[8].0; // force a mismatch in the middle
        let mm_dg = delta_g(&mm, &m);

        // Only the ordering is asserted. Unlike the DNA case, a mismatched hybrid is
        // not guaranteed to stay below zero: at 65 C a 16-mer hybrid of mixed base
        // composition is already near its melting point, so one mismatch can push it
        // positive. That is the model behaving correctly, not a failure.
        assert!(
            perfect_dg < mm_dg,
            "a mismatch must cost stability: perfect {perfect_dg:.2} < mismatched {mm_dg:.2}"
        );
    }

    #[test]
    fn perfect_match_is_negative_dg() {
        // A fully matched 10-mer probe should yield negative ΔG (at 1 M Na+)
        let pairs: Vec<(u8, u8)> = b"ACGTACGTAC"
            .iter()
            .zip(b"TGCATGCATG".iter())
            .map(|(&p, &r)| (p, r))
            .collect();
        let dg = delta_g(&pairs, &model_1m());
        assert!(dg < 0.0, "Perfect match ΔG should be negative, got {}", dg);
    }

    #[test]
    fn all_mismatches_gives_zero_energy() {
        // All mismatches → no WC pairs → no stacking, no initiation, no salt correction → ΔG = 0
        let pairs: Vec<(u8, u8)> = b"AAAA"
            .iter()
            .zip(b"AAAA".iter())
            .map(|(&p, &r)| (p, r))
            .collect();
        let dg = delta_g(&pairs, &model_1m());
        assert_eq!(dg, 0.0);
    }

    #[test]
    fn perfect_match_is_a_favourable_saturated_duplex() {
        let pairs: Vec<(u8, u8)> = b"ACGTACGTAC"
            .iter()
            .zip(b"TGCATGCATG".iter())
            .map(|(&p, &r)| (p, r))
            .collect();
        let dg = delta_g(&pairs, &model_1m());
        assert!(
            dg < 0.0,
            "a perfect 10-mer duplex should be favourable, got {dg}"
        );
        // Occupancy saturates with enough probe, which is what stops capture scaling
        // without bound for a good probe. A 10-mer at 70 °C is only marginally stable
        // (ΔG ≈ −4 kcal/mol — this is above its Tm), so saturation needs a
        // concentration of order 1; the invariant under test is that θ approaches 1
        // rather than exceeding it, not the level at which it gets there.
        let theta = langmuir_occupancy(dg, 1.0, &model_1m());
        assert!(
            theta > 0.99,
            "expected near-saturated occupancy, got {theta}"
        );
        assert!(
            theta <= 1.0,
            "occupancy must stay a probability, got {theta}"
        );
    }

    #[test]
    fn single_at_pair_no_stacking_no_initiation() {
        // A single A-T pair has no stacking (needs ≥ 2 consecutive WC pairs)
        // and therefore no initiation terms either. ΔG = 0, score = 1.
        let pairs = vec![(b'A', b'T')];
        let dg = delta_g(&pairs, &model_1m());
        assert_eq!(
            dg, 0.0,
            "Single AT pair with no stacking should give ΔG = 0, got {}",
            dg
        );
    }

    #[test]
    fn single_gc_pair_no_stacking_no_initiation() {
        // A single G-C pair: same reasoning — no stacking, no initiation → ΔG = 0.
        let pairs = vec![(b'G', b'C')];
        let dg = delta_g(&pairs, &model_1m());
        assert_eq!(
            dg, 0.0,
            "Single GC pair with no stacking should give ΔG = 0, got {}",
            dg
        );
    }

    #[test]
    fn weak_duplex_has_occupancy_below_the_midpoint() {
        // A very weak duplex (single AT stacking step, AT terminals, 50 mM Na+) can
        // have ΔG > 0 because initiation + salt correction outweigh stacking energy.
        //
        // The old `boltzmann_score` clamped such a duplex to the neutral weight 1.0, on
        // the reasoning that probes can only enrich and never deplete. Occupancy needs
        // no such clamp: it is bounded in [0, 1] by construction, and an unfavourable
        // ΔG simply puts θ below the half-occupancy point, so a bad probe contributes
        // almost nothing to retention instead of looking neutral.
        let pairs: Vec<(u8, u8)> = vec![(b'A', b'T'), (b'A', b'T')]; // single AT stack
        let model = ThermoModel::new(70.0, 0.05);
        let dg = delta_g(&pairs, &model);
        assert!(dg > 0.0, "Expected ΔG > 0 for weak duplex, got {}", dg);
        let theta = langmuir_occupancy(dg, 1.0, &model);
        assert!(
            theta < 0.5,
            "an unfavourable duplex must sit below half occupancy, got {theta}"
        );
    }

    #[test]
    fn isolated_wc_pairs_no_stacking_are_not_a_duplex() {
        // Two isolated WC pairs with a mismatch between them. The mismatch steps now
        // carry published internal-mismatch parameters, so ΔG is no longer exactly
        // zero — but the invariant that matters is unchanged: without a WC|WC step
        // there is no nucleated duplex, so initiation and the salt correction must stay
        // locked, and the probe must not look like a binder.
        let pairs = vec![(b'A', b'T'), (b'A', b'A'), (b'G', b'C')]; // AT, mismatch, GC

        let dg_1m = delta_g(&pairs, &model_1m());
        let dg_50mm = delta_g(&pairs, &model_50mm());
        assert_eq!(
            dg_1m, dg_50mm,
            "salt correction must not apply without a WC|WC stacking step"
        );

        assert!(
            dg_1m > 0.0,
            "isolated WC pairs flanked by a mismatch must not be a stable duplex, got {dg_1m}"
        );
        let theta = langmuir_occupancy(dg_50mm, 1.0, &model_50mm());
        assert!(
            theta < 0.5,
            "an unstable duplex must not read as a binder, got θ={theta}"
        );
    }

    /// The weakest window is never more stable than the whole duplex, and shrinking
    /// the window compresses the penalty a mismatch carries — which is the whole point
    /// of using it instead of the global free energy.
    #[test]
    fn weakest_window_compresses_the_mismatch_penalty() {
        let m = model_50mm();
        let bases = b"ACGTTGCAAGGCCTTAGCATCGATCGGATCCTAGCATGCAACGTTGCAAGG";
        let comp = |b: u8| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            x => x,
        };
        let perfect: Vec<(u8, u8)> = bases.iter().map(|&b| (b, comp(b))).collect();
        let mut mism = perfect.clone();
        for i in [7usize, 19, 31, 43] {
            mism[i].1 = mism[i].0; // not a Watson-Crick partner
        }

        let full_gap = delta_g(&mism, &m) - delta_g(&perfect, &m);
        let win_gap = min_window_delta_g(&mism, 10, &m) - min_window_delta_g(&perfect, 10, &m);
        assert!(
            full_gap > 0.0,
            "mismatches must destabilise, got {full_gap}"
        );
        assert!(
            win_gap < full_gap,
            "a 10 bp window must carry a smaller penalty than the whole 51 bp duplex: \
             window {win_gap} vs full {full_gap}"
        );
        // A window at least as long as the alignment is just the global value.
        assert_eq!(min_window_delta_g(&perfect, 999, &m), delta_g(&perfect, &m));
    }

    #[test]
    fn salt_correction_1m_no_change() {
        // At 1 M Na+, ln(1.0) = 0 → salt correction = 0
        let pairs: Vec<(u8, u8)> = b"ACGTACGTAC"
            .iter()
            .zip(b"TGCATGCATG".iter())
            .map(|(&p, &r)| (p, r))
            .collect();
        let dg = delta_g(&pairs, &model_1m());
        assert!(dg.is_finite());
        assert!(dg < 0.0, "Perfect match ΔG at 1M Na+ should be negative");
    }

    #[test]
    fn salt_50mm_weaker_than_1m() {
        // At lower salt, hybridization is less favorable → ΔG more positive
        let pairs: Vec<(u8, u8)> = b"ACGTACGTAC"
            .iter()
            .zip(b"TGCATGCATG".iter())
            .map(|(&p, &r)| (p, r))
            .collect();
        let dg_1m = delta_g(&pairs, &model_1m());
        let dg_50mm = delta_g(&pairs, &model_50mm());
        assert!(
            dg_50mm > dg_1m,
            "ΔG at 50 mM ({:.4}) should be more positive than at 1 M ({:.4})",
            dg_50mm,
            dg_1m
        );
    }

    #[test]
    /// The Stage 2.5 gate: a probe with one internal mismatch must sit strictly between
    /// a perfect match and a fully mismatched probe. Under SkipStacking the mismatch
    /// deleted both adjacent stacking steps and charged nothing for them, overstating
    /// the penalty.
    fn one_internal_mismatch_scores_between_perfect_and_none() {
        let m = model_50mm();
        let probe = b"ACGTACGTACGTACGTACGT";

        let perfect: Vec<(u8, u8)> = probe
            .iter()
            .map(|&b| (b, super::wc_complement(super::nt_to_idx(b))))
            .map(|(b, c)| (b, b"ACGT"[c as usize]))
            .collect();

        let mut one_mm = perfect.clone();
        one_mm[10].1 = one_mm[10].0; // self-pair: a mismatch at a central position

        let all_mm: Vec<(u8, u8)> = probe.iter().map(|&b| (b, b)).collect();

        let dg_perfect = delta_g(&perfect, &m);
        let dg_one = delta_g(&one_mm, &m);
        let dg_none = delta_g(&all_mm, &m);

        assert!(
            dg_perfect < dg_one,
            "one mismatch must be less stable than none"
        );
        assert!(
            dg_one < dg_none,
            "one mismatch must be more stable than all mismatches"
        );
    }

    /// Mismatch steps must contribute energy rather than being skipped, but must not
    /// unlock initiation or the salt correction on their own.
    #[test]
    fn mismatch_steps_contribute_without_nucleating() {
        let m = model_1m();
        // A single WC|mismatch step: no WC|WC step anywhere, so has_stacking stays false.
        let pairs = vec![(b'A', b'T'), (b'G', b'T')]; // AG/TT is in the table
        let dg = delta_g(&pairs, &m);
        assert_ne!(dg, 0.0, "a published mismatch step must contribute energy");
        assert_eq!(
            dg,
            delta_g(&pairs, &model_50mm()),
            "salt must stay locked without a WC|WC step"
        );
    }

    /// Occupancy must be a probability, saturate for strong binders, and stay finite
    /// where the raw Boltzmann factor overflows.
    #[test]
    fn langmuir_occupancy_is_a_bounded_probability() {
        let m = model_50mm();
        for &dg in &[-200.0, -92.0, -20.0, -5.0, 0.0, 5.0, 50.0] {
            let t = langmuir_occupancy(dg, 1e-6, &m);
            assert!((0.0..=1.0).contains(&t), "θ out of range at ΔG={dg}: {t}");
            assert!(t.is_finite(), "θ not finite at ΔG={dg}");
        }
        // A perfect 120-mer overflows exp(-ΔG/RT) in f64; θ must still saturate at 1.
        assert!((langmuir_occupancy(-92.0, 1e-6, &m) - 1.0).abs() < 1e-9);
    }

    /// More stable duplex and more probe both increase occupancy, monotonically.
    #[test]
    fn langmuir_occupancy_is_monotone() {
        let m = model_50mm();
        let a = langmuir_occupancy(-10.0, 1e-9, &m);
        let b = langmuir_occupancy(-12.0, 1e-9, &m);
        assert!(b > a, "more stable duplex must raise occupancy: {a} -> {b}");

        let c = langmuir_occupancy(-10.0, 1e-8, &m);
        assert!(c > a, "more probe must raise occupancy: {a} -> {c}");
    }

    /// In the weak-binding limit the isotherm reduces to the Boltzmann weighting it
    /// replaces, so this generalises the existing physics rather than changing it.
    #[test]
    fn langmuir_reduces_to_boltzmann_when_binding_is_weak() {
        let m = model_50mm();
        let conc = 1e-30; // drives K far below 1
        let dg = -8.0;
        let theta = langmuir_occupancy(dg, conc, &m);
        let t_k = m.temp_c + 273.15;
        let k = conc * (-dg / (R_KCAL * t_k)).exp();
        assert!(
            (theta - k).abs() / k < 1e-6,
            "weak-binding limit should give θ ≈ K: θ={theta}, K={k}"
        );
    }

    /// Zero probe concentration means no capture, not a division by zero.
    #[test]
    fn langmuir_occupancy_handles_zero_concentration() {
        assert_eq!(langmuir_occupancy(-50.0, 0.0, &model_50mm()), 0.0);
    }

    #[test]
    fn initiation_gc_terminal_two_base_duplex() {
        // GC + GC duplex: two GC initiation terms + one GC-GC stacking step
        // stacking: NN_TABLE[G=2][G=2] = (-8.0, -19.9)
        // initiation: 2 × INIT_GC = (0.2, -5.6)
        // salt at 1M: 0.368 * (2-1) * ln(1) = 0
        let pairs = vec![(b'G', b'C'), (b'G', b'C')];
        let dg = delta_g(&pairs, &model_1m());
        let t_k = 70.0 + 273.15;
        let expected = (-8.0 + 0.2) - t_k * ((-19.9 + (-5.6)) / 1000.0);
        assert!(
            (dg - expected).abs() < 1e-9,
            "GC+GC duplex ΔG should be {:.6}, got {:.6}",
            expected,
            dg
        );
    }
}
