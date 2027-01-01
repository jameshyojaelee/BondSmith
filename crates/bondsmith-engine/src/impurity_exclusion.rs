//! Keeps the signals of known impurities out of the integrated signals of a 1D spectrum.

use chem_model::study::MultipletRecord;
use serde::{Deserialize, Serialize};

use crate::backend::{EngineCore, MultipletDto};

const MAX_REGIONS: usize = 512;

/// Where a signal of an impurity was found, and how far its lines may lie from there.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExcludedSignal {
    pub ppm: f64,
    pub half_width_ppm: f64,
}

/// How automatic integration set the numbers, so that they can be set again without the impurities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum AutoScale {
    /// All signals together are this many protons.
    Total(f64),
    /// The smallest signal is one proton.
    Smallest,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct ImpurityExclusion {
    /// Spectrum and position of its axis that the places below belong to.
    spectrum: Option<(Option<String>, f64)>,
    signals: Vec<ExcludedSignal>,
    /// Multiplets taken out, to bring back when the impurity is no longer excluded.
    parked: Vec<MultipletRecord>,
    /// `None` once the user set an integral by hand.
    scale: Option<AutoScale>,
}

/// The whole multiplet belongs to the impurity: its shift lies in it and no line is farther away
/// than the signal of an impurity can be. A wider one is (also) a signal of the compound.
fn is_impurity(m: &MultipletRecord, sf_mhz: f64, signals: &[ExcludedSignal]) -> bool {
    let (lo, hi) = (m.ppm_low.min(m.ppm_high), m.ppm_low.max(m.ppm_high));
    signals.iter().any(|s| {
        let near = |ppm: f64| (ppm - s.ppm).abs() <= s.half_width_ppm;
        s.ppm >= lo
            && s.ppm <= hi
            && near(m.ppm_center)
            && m.lines_hz.iter().filter(|hz| hz.is_finite()).all(|hz| near(hz / sf_mhz))
    })
}

impl EngineCore {
    /// Leaves these signals out of the integrated ones, now and in the next automatic integration
    /// of this spectrum; what was left out before and is not named any more comes back.
    pub fn exclude_impurity_signals(
        &mut self,
        signals: Vec<ExcludedSignal>,
    ) -> Result<Vec<MultipletDto>, String> {
        if signals.len() > MAX_REGIONS
            || signals
                .iter()
                .any(|s| !s.ppm.is_finite() || !s.half_width_ppm.is_finite() || s.half_width_ppm <= 0.0)
        {
            return Err("the impurity signals to leave out are not valid".to_owned());
        }
        self.use_exclusion_of_active_spectrum();
        self.exclusion.signals = signals;
        let sf = self.active_sf_mhz();
        let moves = self.multiplets.iter().any(|m| is_impurity(m, sf, &self.exclusion.signals))
            || self.exclusion.parked.iter().any(|m| !is_impurity(m, sf, &self.exclusion.signals));
        if moves {
            self.push_nmr_undo("Impurities in the integration");
            self.apply_exclusion();
            self.mark_dirty();
        }
        Ok(self.get_multiplets())
    }

    /// After automatic integration, whose result is in `self.multiplets`.
    pub(crate) fn exclude_after_analysis(&mut self, scale: Option<AutoScale>) {
        self.use_exclusion_of_active_spectrum();
        self.exclusion.parked.clear();
        self.exclusion.scale = scale;
        if !self.exclusion.signals.is_empty() {
            self.apply_exclusion();
        }
    }

    pub(crate) fn integrals_set_by_hand(&mut self) {
        self.exclusion.scale = None;
    }

    fn use_exclusion_of_active_spectrum(&mut self) {
        let axis = self.bruker.as_ref().map_or(0.0, |s| s.processed.offset_ppm);
        let active = Some((self.active_1d_spectrum_id().map(str::to_owned), axis));
        if self.exclusion.spectrum != active {
            self.exclusion = ImpurityExclusion { spectrum: active, ..ImpurityExclusion::default() };
        }
    }

    fn apply_exclusion(&mut self) {
        let sf = self.active_sf_mhz();
        let signals = std::mem::take(&mut self.exclusion.signals);
        let (gone, kept): (Vec<_>, Vec<_>) =
            self.multiplets.iter().cloned().partition(|m| is_impurity(m, sf, &signals));
        let (still, mut back): (Vec<_>, Vec<_>) =
            std::mem::take(&mut self.exclusion.parked).into_iter().partition(|m| is_impurity(m, sf, &signals));
        self.exclusion.signals = signals;
        // Undo or a new pick may have put a signal there in the meantime.
        back.retain(|b| !kept.iter().any(|k| k.id == b.id || (k.ppm_low < b.ppm_high && b.ppm_low < k.ppm_high)));
        if gone.is_empty() && back.is_empty() {
            self.exclusion.parked = still;
            return;
        }
        if let Some(scale) = self.calibration_factor {
            for m in back.iter_mut().filter(|m| m.n_h.is_some()) {
                m.n_h = Some(m.raw_area * scale);
            }
        }
        let ids: Vec<String> = gone.iter().map(|m| m.id.to_string()).collect();
        self.remove_multiplets(&ids);
        self.exclusion.parked = still;
        self.exclusion.parked.extend(gone);
        self.multiplets.extend(back);
        self.multiplets.sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));

        let areas = || self.multiplets.iter().map(|m| m.raw_area).filter(|a| a.is_finite() && *a > 1e-30);
        let factor = match self.exclusion.scale {
            Some(AutoScale::Total(h)) => h / areas().sum::<f64>(),
            Some(AutoScale::Smallest) => 1.0 / areas().fold(f64::INFINITY, f64::min),
            None => return,
        };
        if factor.is_finite() && factor > 0.0 {
            self.apply_integral_scale(factor, None);
            self.calibration_factor = Some(factor);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use uuid::Uuid;

    fn multiplet(ppm: f64, half: f64, lines: &[f64], area: f64) -> MultipletRecord {
        MultipletRecord {
            fit: None,
            id: Uuid::now_v7(),
            k_start: 0,
            k_end: 1,
            ppm_center: ppm,
            ppm_high: ppm + half,
            ppm_low: ppm - half,
            raw_area: area,
            n_h: Some(area),
            lines_hz: lines.iter().map(|l| l * 400.0).collect(),
            multiplicity: "m".into(),
            j_hz: Vec::new(),
            label: None,
        }
    }

    fn numbers(list: &[MultipletDto]) -> Vec<(f64, f64)> {
        list.iter()
            .map(|m| (m.ppm_center, (m.n_h.unwrap() * 100.0).round() / 100.0))
            .collect()
    }

    #[test]
    fn impurities_leave_the_integration_and_come_back() {
        let mut e = EngineCore::new();
        e.multiplets = vec![
            multiplet(7.30, 0.10, &[7.34, 7.26], 50.0),
            multiplet(3.48, 0.04, &[3.506, 3.489, 3.471, 3.454], 10.0),
            multiplet(1.25, 0.15, &[1.36, 1.26, 1.14], 30.0),
        ];
        e.calibration_factor = Some(1.0);
        e.exclude_after_analysis(Some(AutoScale::Total(8.0)));
        let ether = |ppm| ExcludedSignal { ppm, half_width_ppm: 0.06 };

        // The quartet is ether alone; under the triplet lies a wider signal of the compound.
        let list = e.exclude_impurity_signals(vec![ether(3.489), ether(1.21)]).unwrap();
        assert_eq!(numbers(&list), [(7.30, 5.0), (1.25, 3.0)]);
        let list = e.exclude_impurity_signals(Vec::new()).unwrap();
        assert_eq!(numbers(&list), [(7.30, 4.44), (3.48, 0.89), (1.25, 2.67)]);

        // An integral set by hand keeps its number.
        let id = list[0].id.clone();
        e.calibrate_integral(&id, 5.0).unwrap();
        let list = e.exclude_impurity_signals(vec![ether(3.489)]).unwrap();
        assert_eq!(numbers(&list), [(7.30, 5.0), (1.25, 3.0)]);
        assert!(e.exclude_impurity_signals(vec![ether(f64::NAN)]).is_err());
    }
}
