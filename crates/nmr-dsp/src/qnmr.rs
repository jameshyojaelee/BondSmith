//! Quantitative NMR (`qNMR`) purity and concentration from relative integrals.
//!
//! Internal-standard purity follows the standard relative-integral relation
//! `P_x = (I_x / I_std) * (N_std / N_x) * (M_x / M_std) * (m_std / m_x) * P_std`.
//! External calibration instead uses a pre-measured amount of substance per unit of
//! proton-normalized area, `n_x = f * I_x / N_x`.
//!
//! Every analyte multiplet yields an independent purity estimate. Their spread (RSD) is the
//! main internal check for overlap, incomplete relaxation, or a wrong proton count.

use std::fmt;

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;
use crate::reference::Solvent;

/// RSD (%) across analyte signals above which [`QnmrWarning::HighRsd`] is raised.
pub const QNMR_MAX_RSD_PCT: f64 = 2.0;
/// Purity (%) above which a result is flagged as physically implausible.
pub const QNMR_MAX_PURITY_PCT: f64 = 102.0;
/// Conservative default longest spin-lattice relaxation time `T1` (s) assumed for slow-relaxing
/// internal standards (e.g. 1,3,5-trimethoxybenzene, maleic acid, dimethyl sulfone) when unspecified.
pub const QNMR_DEFAULT_CONSERVATIVE_T1_S: f64 = 5.0;
/// Minimum quantitative recycle delay multiplier `(D1 + AQ) / T1` (`5 * T1` -> `99.33%` recovery at `90°`).
pub const QNMR_REQUIRED_T1_MULTIPLIER: f64 = 5.0;
/// Default RF excitation flip angle (degrees) assumed when `flip_angle_deg` is unspecified.
pub const QNMR_DEFAULT_FLIP_ANGLE_DEG: f64 = 90.0;

/// How analyte integrals are converted to an absolute amount of substance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum QnmrMode {
    /// A weighed standard of known purity dissolved in the same tube as the analyte.
    InternalStandard {
        /// Standard name.
        std_name: String,
        /// Weighed standard mass (mg).
        std_mass_mg: f64,
        /// Standard average molecular weight (g/mol).
        std_mw: f64,
        /// Certified standard purity (%), in `(0, 100]`.
        std_purity_pct: f64,
        /// Protons contributing to the integrated standard signal.
        std_protons: f64,
        /// Integral of the standard signal, on the same scale as the analyte integrals.
        std_integral: f64,
    },
    /// An external reference calibrated beforehand under identical acquisition conditions.
    ExternalCalibration {
        /// Amount (mmol) in the sample per unit of proton-normalized area (`integral / N`).
        calibration_factor_mmol_per_area: f64,
        /// Total sample volume in which the analyte is dissolved (mL).
        sample_volume_ml: f64,
    },
}

/// One integrated analyte multiplet.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrSignal {
    /// Signal label (e.g. `"H-3"`).
    pub label: String,
    /// Chemical shift (ppm).
    pub ppm: f64,
    /// Protons contributing to this signal.
    pub num_protons: f64,
    /// Integral, on the same scale as the reference.
    pub integral: f64,
}

/// Weighed analyte and its integrated signals.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrAnalyteInput {
    /// Analyte name.
    pub analyte_name: String,
    /// Weighed analyte mass (mg).
    pub analyte_mass_mg: f64,
    /// Analyte average molecular weight (g/mol).
    pub analyte_mw: f64,
    /// Integrated analyte signals (at least one).
    pub signals: Vec<QnmrSignal>,
}

/// Complete `qNMR` calculation input combining [`QnmrMode`], [`QnmrAnalyteInput`], and optional
/// acquisition relaxation parameters (`#[serde(default)]` backwards-compatible) for
/// `D1 + AQ < 5 * T1` Ernst-equation saturation auditing.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrInput {
    /// Calibration mode (`InternalStandard` or `ExternalCalibration`).
    pub mode: QnmrMode,
    /// Weighed analyte and integrated signals.
    pub analyte: QnmrAnalyteInput,
    /// Optional relaxation delay `D1` in seconds (`$D[1]` from Bruker `acqus`).
    #[serde(default)]
    pub d1_s: Option<f64>,
    /// Optional acquisition duration `AQ` in seconds (`TD / (2 * SW_h)` or `$AQ` from Bruker `acqus`).
    #[serde(default)]
    pub aq_s: Option<f64>,
    /// Optional estimated longest `T1` relaxation time in seconds (defaults to [`QNMR_DEFAULT_CONSERVATIVE_T1_S`] = `5.0 s`).
    #[serde(default)]
    pub estimated_t1_s: Option<f64>,
    /// Optional RF pulse flip angle in degrees (defaults to [`QNMR_DEFAULT_FLIP_ANGLE_DEG`] = `90.0°`).
    #[serde(default)]
    pub flip_angle_deg: Option<f64>,
}

impl QnmrInput {
    /// Construct a [`QnmrInput`] automatically populated with `d1_s`, `aq_s`, and pulse-program
    /// flip angle (`30°` for `*30*` sequences like `zg30`, else `90°`) from a [`spectra_io::Bruker1D`].
    #[must_use]
    pub fn from_bruker(
        mode: QnmrMode,
        analyte: QnmrAnalyteInput,
        exp: &spectra_io::Bruker1D,
        estimated_t1_s: Option<f64>,
    ) -> Self {
        let pp = exp.acqus.pulprog.to_ascii_lowercase();
        let flip = if pp.contains("30") { 30.0 } else { 90.0 };
        Self {
            mode,
            analyte,
            d1_s: exp.acq_params.d1_s,
            aq_s: exp.acq_params.aq_s,
            estimated_t1_s,
            flip_angle_deg: Some(flip),
        }
    }

    /// Evaluate `qNMR` purity, concentration, and relaxation-delay saturation audit.
    ///
    /// # Errors
    /// Propagates validation or numerical errors from [`compute_qnmr_purity_with_input`].
    pub fn compute(&self) -> Result<QnmrResult, NmrDspError> {
        compute_qnmr_purity_with_input(self)
    }
}

/// Purity estimate from a single analyte signal.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrSignalResult {
    /// Signal label.
    pub label: String,
    /// Chemical shift (ppm).
    pub ppm: f64,
    /// Amount of pure analyte implied by this signal (mmol).
    pub analyte_mmol: f64,
    /// Purity implied by this signal (% w/w).
    pub purity_pct: f64,
}

/// Quality flag attached to a [`QnmrResult`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum QnmrWarning {
    /// Signals disagree by more than [`QNMR_MAX_RSD_PCT`].
    HighRsd {
        /// Observed RSD (%).
        rsd_pct: f64,
    },
    /// Mean purity exceeds [`QNMR_MAX_PURITY_PCT`].
    MeanPurityAboveLimit {
        /// Observed mean purity (%).
        purity_pct: f64,
    },
    /// One signal exceeds [`QNMR_MAX_PURITY_PCT`] although the mean does not.
    SignalPurityAboveLimit {
        /// Signal label.
        label: String,
        /// Observed signal purity (%).
        purity_pct: f64,
    },
    /// Only one signal was supplied, so its consistency cannot be assessed.
    SingleSignal,
    /// Total repetition time `D1 + AQ` is shorter than `5 * T1`, causing longitudinal saturation bias.
    InsufficientRelaxationDelay {
        /// Observed recycle time `D1 + AQ` in seconds.
        recycle_time_s: f64,
        /// Minimum recommended `5 * T1` recycle time in seconds.
        required_recycle_s: f64,
        /// Spin-lattice relaxation time `T1` used for the audit (seconds).
        assumed_t1_s: f64,
        /// Excitation pulse flip angle used for the Ernst calculation (degrees).
        flip_angle_deg: f64,
        /// Analytical Ernst-equation fractional steady-state saturation loss
        /// `1 - (1 - exp(-TR/T1)) / (1 - exp(-TR/T1) * cos(alpha))` in `[0.0, 1.0]`.
        ernst_saturation_fraction: f64,
    },
}

impl fmt::Display for QnmrWarning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::HighRsd { rsd_pct } => write!(
                f,
                "RSD {rsd_pct:.2}% exceeds {QNMR_MAX_RSD_PCT:.1}%: check for overlap, incomplete relaxation, or a wrong proton count"
            ),
            Self::MeanPurityAboveLimit { purity_pct } => write!(
                f,
                "mean purity {purity_pct:.2}% exceeds {QNMR_MAX_PURITY_PCT:.0}%: check masses, proton counts, and reference relaxation"
            ),
            Self::SignalPurityAboveLimit { label, purity_pct } => write!(
                f,
                "signal {label} gives {purity_pct:.2}% purity, above {QNMR_MAX_PURITY_PCT:.0}%: likely overlap with an impurity"
            ),
            Self::SingleSignal => {
                f.write_str("only one analyte signal: signal-to-signal consistency (RSD) is undefined")
            }
            Self::InsufficientRelaxationDelay {
                recycle_time_s,
                required_recycle_s,
                assumed_t1_s,
                flip_angle_deg,
                ernst_saturation_fraction,
            } => write!(
                f,
                "recycle time D1 + AQ = {recycle_time_s:.2} s is below 5*T1 = {required_recycle_s:.2} s (T1 = {assumed_t1_s:.2} s, flip = {flip_angle_deg:.0} deg): Ernst fractional saturation risk is {:.2}%",
                ernst_saturation_fraction * 100.0
            ),
        }
    }
}

/// Result of [`compute_qnmr_purity`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrResult {
    /// Analyte name.
    pub analyte_name: String,
    /// Per-signal results, in input order.
    pub signals: Vec<QnmrSignalResult>,
    /// Mean purity across signals (% w/w).
    pub mean_purity_pct: f64,
    /// Sample (`n - 1`) standard deviation of purity (percentage points); `None` for one signal.
    pub sd_purity_pct: Option<f64>,
    /// Relative standard deviation (%); `None` for one signal.
    pub rsd_pct: Option<f64>,
    /// Mean amount of pure analyte in the sample (mmol).
    pub analyte_mmol: f64,
    /// Analyte concentration (mmol/L); `None` in internal-standard mode, which needs no volume.
    pub concentration_mmol_per_l: Option<f64>,
    /// Quality flags.
    pub warnings: Vec<QnmrWarning>,
}

/// Compute analyte purity (and, with external calibration, concentration) from `¹H` integrals.
///
/// # Errors
/// [`NmrDspError::EmptyInput`] without analyte signals, [`NmrDspError::InvalidParameter`] for any
/// non-finite or non-positive quantity (or a standard purity above 100%), and
/// [`NmrDspError::Numerical`] if extreme inputs overflow or underflow the result.
pub fn compute_qnmr_purity(
    mode: &QnmrMode,
    analyte: &QnmrAnalyteInput,
) -> Result<QnmrResult, NmrDspError> {
    require_positive("analyte_mass_mg", analyte.analyte_mass_mg)?;
    require_positive("analyte_mw", analyte.analyte_mw)?;
    if analyte.signals.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "qNMR analyte signal" });
    }
    let (mmol_per_area, sample_volume_ml) = calibrate(mode)?;

    let mut signals = Vec::with_capacity(analyte.signals.len());
    for s in &analyte.signals {
        if !s.ppm.is_finite() {
            return Err(NmrDspError::InvalidParameter {
                param: "ppm",
                reason: format!("signal {:?}: must be finite, got {}", s.label, s.ppm),
            });
        }
        require_positive_signal("num_protons", &s.label, s.num_protons)?;
        require_positive_signal("integral", &s.label, s.integral)?;
        let analyte_mmol = mmol_per_area * s.integral / s.num_protons;
        let purity_pct = 100.0 * analyte_mmol * analyte.analyte_mw / analyte.analyte_mass_mg;
        if !(analyte_mmol.is_finite()
            && analyte_mmol > 0.0
            && purity_pct.is_finite()
            && purity_pct > 0.0)
        {
            return Err(NmrDspError::Numerical {
                stage: "qNMR purity",
                detail: format!("signal {:?}: purity {purity_pct} is out of range", s.label),
            });
        }
        signals.push(QnmrSignalResult {
            label: s.label.clone(),
            ppm: s.ppm,
            analyte_mmol,
            purity_pct,
        });
    }

    // Divide per-term before summing and scale deviations by max_dev to prevent f64 overflow.
    let n = signals.len() as f64;
    let mean_purity_pct = signals.iter().map(|s| s.purity_pct / n).sum::<f64>();
    let analyte_mmol = signals.iter().map(|s| s.analyte_mmol / n).sum::<f64>();
    let sd_purity_pct = (signals.len() > 1).then(|| {
        let max_dev = signals
            .iter()
            .fold(0.0_f64, |m, s| m.max((s.purity_pct - mean_purity_pct).abs()));
        if max_dev == 0.0 {
            0.0
        } else {
            let ss: f64 = signals
                .iter()
                .map(|s| ((s.purity_pct - mean_purity_pct) / max_dev).powi(2))
                .sum();
            max_dev * (ss / (n - 1.0)).sqrt()
        }
    });
    let rsd_pct = sd_purity_pct.map(|sd| (sd / mean_purity_pct) * 100.0);

    if !(mean_purity_pct.is_finite()
        && mean_purity_pct > 0.0
        && analyte_mmol.is_finite()
        && analyte_mmol > 0.0
        && sd_purity_pct.is_none_or(|sd| sd.is_finite() && sd >= 0.0)
        && rsd_pct.is_none_or(|rsd| rsd.is_finite() && rsd >= 0.0))
    {
        return Err(NmrDspError::Numerical {
            stage: "qNMR purity",
            detail: "aggregate purity or spread statistics overflowed f64".to_owned(),
        });
    }

    let concentration_mmol_per_l = match sample_volume_ml {
        Some(ml) => {
            let c = (analyte_mmol / ml) * 1000.0;
            if !(c.is_finite() && c > 0.0) {
                return Err(NmrDspError::Numerical {
                    stage: "qNMR purity",
                    detail: format!("concentration {c} mmol/L is out of range"),
                });
            }
            Some(c)
        }
        None => None,
    };

    let mut warnings = Vec::new();
    match rsd_pct {
        None => warnings.push(QnmrWarning::SingleSignal),
        Some(rsd_pct) if rsd_pct > QNMR_MAX_RSD_PCT => {
            warnings.push(QnmrWarning::HighRsd { rsd_pct });
        }
        Some(_) => {}
    }
    if mean_purity_pct > QNMR_MAX_PURITY_PCT {
        warnings.push(QnmrWarning::MeanPurityAboveLimit { purity_pct: mean_purity_pct });
    } else {
        warnings.extend(signals.iter().filter(|s| s.purity_pct > QNMR_MAX_PURITY_PCT).map(|s| {
            QnmrWarning::SignalPurityAboveLimit {
                label: s.label.clone(),
                purity_pct: s.purity_pct,
            }
        }));
    }

    Ok(QnmrResult {
        analyte_name: analyte.analyte_name.clone(),
        signals,
        mean_purity_pct,
        sd_purity_pct,
        rsd_pct,
        analyte_mmol,
        concentration_mmol_per_l,
        warnings,
    })
}

/// Compute the analytical Ernst-equation fractional steady-state saturation loss:
/// `S = 1 - (1 - E1) / (1 - E1 * cos(alpha)) = E1 * (1 - cos(alpha)) / (1 - E1 * cos(alpha))`,
/// where `E1 = exp(-recycle_time_s / t1_s)` and `alpha = flip_angle_deg.to_radians()`.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] if `recycle_time_s < 0`, `t1_s <= 0`, or
/// `flip_angle_deg` is outside `(0.0, 180.0]`, or if any input is non-finite.
pub fn ernst_fractional_saturation(
    recycle_time_s: f64,
    t1_s: f64,
    flip_angle_deg: f64,
) -> Result<f64, NmrDspError> {
    if !(recycle_time_s.is_finite() && recycle_time_s >= 0.0) {
        return Err(NmrDspError::InvalidParameter {
            param: "recycle_time_s",
            reason: format!("must be finite and >= 0, got {recycle_time_s}"),
        });
    }
    require_positive("estimated_t1_s", t1_s)?;
    if !(flip_angle_deg.is_finite() && flip_angle_deg > 0.0 && flip_angle_deg <= 180.0) {
        return Err(NmrDspError::InvalidParameter {
            param: "flip_angle_deg",
            reason: format!("must be finite and in (0, 180], got {flip_angle_deg}"),
        });
    }
    let e1 = (-recycle_time_s / t1_s).exp();
    let cos_a = flip_angle_deg.to_radians().cos();
    let denom = 1.0 - e1 * cos_a;
    if !(denom.is_finite() && denom > 0.0) {
        return Ok(1.0);
    }
    let sat = (e1 * (1.0 - cos_a) / denom).clamp(0.0, 1.0);
    Ok(sat)
}

/// Audit `D1 + AQ < 5 * T1` steady-state relaxation delay sufficiency, returning
/// `Some(QnmrWarning::InsufficientRelaxationDelay { .. })` when under-relaxed.
///
/// If both `d1_s` and `aq_s` are `None`, no timing audit was requested and `Ok(None)` is returned.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] if any supplied delay, `T1`, or flip angle is out of range.
pub fn audit_qnmr_relaxation_delay(
    d1_s: Option<f64>,
    aq_s: Option<f64>,
    estimated_t1_s: Option<f64>,
    flip_angle_deg: Option<f64>,
) -> Result<Option<QnmrWarning>, NmrDspError> {
    if d1_s.is_none() && aq_s.is_none() {
        // Still validate estimated_t1_s / flip_angle_deg if explicitly supplied.
        if let Some(t1) = estimated_t1_s {
            require_positive("estimated_t1_s", t1)?;
        }
        if let Some(fl) = flip_angle_deg
            && !(fl.is_finite() && fl > 0.0 && fl <= 180.0)
        {
            return Err(NmrDspError::InvalidParameter {
                param: "flip_angle_deg",
                reason: format!("must be finite and in (0, 180], got {fl}"),
            });
        }
        return Ok(None);
    }
    let d1 = match d1_s {
        Some(v) if v.is_finite() && v >= 0.0 => v,
        Some(v) => {
            return Err(NmrDspError::InvalidParameter {
                param: "d1_s",
                reason: format!("must be finite and >= 0, got {v}"),
            });
        }
        None => 0.0,
    };
    let aq = match aq_s {
        Some(v) if v.is_finite() && v >= 0.0 => v,
        Some(v) => {
            return Err(NmrDspError::InvalidParameter {
                param: "aq_s",
                reason: format!("must be finite and >= 0, got {v}"),
            });
        }
        None => 0.0,
    };
    let recycle_time_s = d1 + aq;
    if !recycle_time_s.is_finite() {
        return Err(NmrDspError::Numerical {
            stage: "qNMR relaxation audit",
            detail: "D1 + AQ overflowed f64".to_owned(),
        });
    }
    let assumed_t1_s = match estimated_t1_s {
        Some(t1) => {
            require_positive("estimated_t1_s", t1)?;
            t1
        }
        None => QNMR_DEFAULT_CONSERVATIVE_T1_S,
    };
    let eff_flip = flip_angle_deg.unwrap_or(QNMR_DEFAULT_FLIP_ANGLE_DEG);
    let ernst_saturation_fraction =
        ernst_fractional_saturation(recycle_time_s, assumed_t1_s, eff_flip)?;
    let required_recycle_s = QNMR_REQUIRED_T1_MULTIPLIER * assumed_t1_s;

    if recycle_time_s < required_recycle_s {
        Ok(Some(QnmrWarning::InsufficientRelaxationDelay {
            recycle_time_s,
            required_recycle_s,
            assumed_t1_s,
            flip_angle_deg: eff_flip,
            ernst_saturation_fraction,
        }))
    } else {
        Ok(None)
    }
}

/// Compute analyte purity, concentration, and `D1 + AQ < 5 * T1` Ernst saturation warnings from a [`QnmrInput`].
///
/// # Errors
/// Propagates validation or numerical errors from [`compute_qnmr_purity`] and [`audit_qnmr_relaxation_delay`].
pub fn compute_qnmr_purity_with_input(input: &QnmrInput) -> Result<QnmrResult, NmrDspError> {
    let relax_warn = audit_qnmr_relaxation_delay(
        input.d1_s,
        input.aq_s,
        input.estimated_t1_s,
        input.flip_angle_deg,
    )?;
    let mut res = compute_qnmr_purity(&input.mode, &input.analyte)?;
    if let Some(w) = relax_warn {
        res.warnings.push(w);
    }
    Ok(res)
}

/// Validate `mode` and reduce it to mmol per proton-normalized area plus an optional volume (mL).
fn calibrate(mode: &QnmrMode) -> Result<(f64, Option<f64>), NmrDspError> {
    match *mode {
        QnmrMode::InternalStandard {
            std_mass_mg,
            std_mw,
            std_purity_pct,
            std_protons,
            std_integral,
            ..
        } => {
            require_positive("std_mass_mg", std_mass_mg)?;
            require_positive("std_mw", std_mw)?;
            require_positive("std_purity_pct", std_purity_pct)?;
            require_positive("std_protons", std_protons)?;
            require_positive("std_integral", std_integral)?;
            if std_purity_pct > 100.0 {
                return Err(NmrDspError::InvalidParameter {
                    param: "std_purity_pct",
                    reason: format!("must not exceed 100, got {std_purity_pct}"),
                });
            }
            let std_mmol = std_mass_mg / std_mw * (std_purity_pct / 100.0);
            Ok((std_mmol * std_protons / std_integral, None))
        }
        QnmrMode::ExternalCalibration { calibration_factor_mmol_per_area, sample_volume_ml } => {
            require_positive("calibration_factor_mmol_per_area", calibration_factor_mmol_per_area)?;
            require_positive("sample_volume_ml", sample_volume_ml)?;
            Ok((calibration_factor_mmol_per_area, Some(sample_volume_ml)))
        }
    }
}

fn require_positive(param: &'static str, value: f64) -> Result<(), NmrDspError> {
    if value.is_finite() && value > 0.0 {
        return Ok(());
    }
    Err(NmrDspError::InvalidParameter {
        param,
        reason: format!("must be finite and positive, got {value}"),
    })
}

fn require_positive_signal(
    param: &'static str,
    label: &str,
    value: f64,
) -> Result<(), NmrDspError> {
    if value.is_finite() && value > 0.0 {
        return Ok(());
    }
    Err(NmrDspError::InvalidParameter {
        param,
        reason: format!("signal {label:?}: must be finite and positive, got {value}"),
    })
}

/// Characteristic `¹H` signal of a [`QnmrStandard`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct QnmrStandardSignal {
    /// Chemical shift (ppm) in [`QnmrStandard::solvent`].
    pub ppm: f64,
    /// Number of equivalent protons.
    pub num_protons: u8,
}

/// Reference compound suitable as a `¹H` qNMR standard.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct QnmrStandard {
    /// Compound name.
    pub name: &'static str,
    /// Hill-order molecular formula.
    pub formula: &'static str,
    /// Average molecular weight (g/mol) from IUPAC abridged standard atomic weights.
    pub mw: f64,
    /// Solvent in which the listed shifts apply.
    pub solvent: Solvent,
    /// Characteristic signals; weaker or overlapped aromatic multiplets may be omitted.
    pub signals: &'static [QnmrStandardSignal],
}

const fn sig(ppm: f64, num_protons: u8) -> QnmrStandardSignal {
    QnmrStandardSignal { ppm, num_protons }
}

/// Curated `¹H` qNMR reference standards.
///
/// Shifts are guides for locating a signal, not calibration values: they move with solvent,
/// concentration, and (for the acids) pH. Sources: university-published qNMR standard list
/// (Hintermann group, TU Munich, v1.7, 2021) for all entries except 1,4-dinitrobenzene (300 MHz
/// catalogue spectrum) and 4-nitrobenzaldehyde (published supporting-information spectra).
pub const COMMON_QNMR_STANDARDS: &[QnmrStandard] = &[
    QnmrStandard {
        name: "1,3,5-Trimethoxybenzene",
        formula: "C9H12O3",
        mw: 168.192,
        solvent: Solvent::CdCl3,
        signals: &[sig(6.08, 3), sig(3.75, 9)],
    },
    // Insoluble in CDCl3.
    QnmrStandard {
        name: "Maleic acid",
        formula: "C4H4O4",
        mw: 116.072,
        solvent: Solvent::DmsoD6,
        signals: &[sig(6.29, 2)],
    },
    QnmrStandard {
        name: "Dimethyl sulfone (DMSO2)",
        formula: "C2H6O2S",
        mw: 94.128,
        solvent: Solvent::CdCl3,
        signals: &[sig(2.94, 6)],
    },
    QnmrStandard {
        name: "1,4-Dinitrobenzene",
        formula: "C6H4N2O4",
        mw: 168.108,
        solvent: Solvent::CdCl3,
        signals: &[sig(8.46, 4)],
    },
    // Insoluble in CDCl3.
    QnmrStandard {
        name: "Potassium hydrogen phthalate",
        formula: "C8H5KO4",
        mw: 204.222,
        solvent: Solvent::D2O,
        signals: &[sig(7.71, 2), sig(7.56, 2)],
    },
    QnmrStandard {
        name: "Benzyl benzoate",
        formula: "C14H12O2",
        mw: 212.248,
        solvent: Solvent::CdCl3,
        signals: &[sig(5.35, 2)],
    },
    QnmrStandard {
        name: "Methyl 3,5-dinitrobenzoate",
        formula: "C8H6N2O6",
        mw: 226.144,
        solvent: Solvent::CdCl3,
        signals: &[sig(9.23, 1), sig(9.17, 2), sig(4.07, 3)],
    },
    QnmrStandard {
        name: "Trichloroethylene",
        formula: "C2HCl3",
        mw: 131.380,
        solvent: Solvent::CdCl3,
        signals: &[sig(6.45, 1)],
    },
    QnmrStandard {
        name: "1,2,4,5-Tetrachloro-3-nitrobenzene",
        formula: "C6HCl4NO2",
        mw: 260.879,
        solvent: Solvent::CdCl3,
        signals: &[sig(7.74, 1)],
    },
    QnmrStandard {
        name: "4-Nitrobenzaldehyde",
        formula: "C7H5NO3",
        mw: 151.121,
        solvent: Solvent::CdCl3,
        signals: &[sig(10.16, 1), sig(8.40, 2), sig(8.08, 2)],
    },
];
