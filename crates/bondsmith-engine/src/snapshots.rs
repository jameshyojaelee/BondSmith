//! Lock-free-from-engine-mutex read-only viewport snapshot slots (`RwLock<Option<Arc<...>>>`).
//!
//! High-frequency 120 Hz viewport reads (`draw_get_scene_binary` BSDS frames, `drag_phase_frame`
//! NMR1 envelopes, and `nmr_render_2d_frame_nmr2` NMR2 contour tiles) read exclusively from
//! immutable `Arc` snapshots published here, so interactive rendering NEVER stalls behind lazy
//! RDKit initialization, ZIP archive I/O, or heavy analysis holding the main `EngineCore` mutex.

use std::sync::{Arc, RwLock};

use nmr_dsp::{PhaseParams, Processed1D};

use crate::backend::SpectraFrameRequest;
use crate::v05_dto::{Nmr2FrameResponseDto, Render2DFrameRequestDto};
use crate::v05_engine::{Loaded2DSession, render_2d_frame_from_session};

/// Immutable compiled `BSDS` wire buffer cached for lock-free 120 Hz canvas reads.
#[derive(Debug, Clone)]
pub struct CachedBsdsSnapshot {
    pub style_id: String,
    pub show_cip_labels: bool,
    pub show_atom_numbers: bool,
    pub bytes: Arc<Vec<u8>>,
}

/// Shared read-only viewport snapshots updated atomically on engine mutations.
#[derive(Debug, Default)]
pub struct ViewportSnapshots {
    bsds: RwLock<Option<Arc<CachedBsdsSnapshot>>>,
    nmr1: RwLock<Option<Arc<Processed1D>>>,
    nmr2: RwLock<Option<Arc<Loaded2DSession>>>,
}

impl ViewportSnapshots {
    /// Creates empty snapshot slots.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    // -------------------------------------------------------------------------
    // BSDS (Draw Canvas Scene)
    // -------------------------------------------------------------------------

    /// Publishes a newly compiled `BSDS` buffer for the active scene.
    pub fn publish_bsds(
        &self,
        style_id: String,
        show_cip_labels: bool,
        show_atom_numbers: bool,
        bytes: Vec<u8>,
    ) -> Arc<Vec<u8>> {
        let bytes_arc = Arc::new(bytes);
        let snap = Arc::new(CachedBsdsSnapshot {
            style_id,
            show_cip_labels,
            show_atom_numbers,
            bytes: Arc::clone(&bytes_arc),
        });
        if let Ok(mut guard) = self.bsds.write() {
            *guard = Some(snap);
        }
        bytes_arc
    }

    /// Invalidates the cached `BSDS` buffer (called when the scene changes before re-compile).
    pub fn invalidate_bsds(&self) {
        if let Ok(mut guard) = self.bsds.write() {
            *guard = None;
        }
    }

    /// Reads the cached `BSDS` buffer without acquiring the `EngineCore` mutex.
    ///
    /// When `requested_style_id` is `None`, any current snapshot for the active style is returned.
    /// When `requested_style_id` is `Some(id)`, it returns `Some(bytes)` only if `id` matches.
    #[must_use]
    pub fn read_bsds(&self, requested_style_id: Option<&str>) -> Option<Arc<Vec<u8>>> {
        let guard = self.bsds.read().ok()?;
        let snap = guard.as_ref()?;
        match requested_style_id {
            None => Some(Arc::clone(&snap.bytes)),
            Some(req_id) if req_id == snap.style_id => Some(Arc::clone(&snap.bytes)),
            Some(_) => None,
        }
    }

    /// Returns the full cached `BSDS` snapshot metadata if populated.
    #[must_use]
    pub fn current_bsds_snapshot(&self) -> Option<Arc<CachedBsdsSnapshot>> {
        self.bsds.read().ok().and_then(|g| g.clone())
    }

    // -------------------------------------------------------------------------
    // NMR1 (1D Spectrum Viewport & Interactive Phase Drag)
    // -------------------------------------------------------------------------

    /// Publishes the active processed 1D NMR spectrum for lock-free phase-drag rendering.
    pub fn publish_nmr1(&self, processed: Arc<Processed1D>) {
        if let Ok(mut guard) = self.nmr1.write() {
            *guard = Some(processed);
        }
    }

    /// Clears the active 1D NMR snapshot (when switching to a compound with no 1D spectrum).
    pub fn clear_nmr1(&self) {
        if let Ok(mut guard) = self.nmr1.write() {
            *guard = None;
        }
    }

    /// Returns a cloned `Arc<Processed1D>` without locking `EngineCore`.
    #[must_use]
    pub fn read_nmr1(&self) -> Option<Arc<Processed1D>> {
        self.nmr1.read().ok().and_then(|g| g.clone())
    }

    /// Renders a Tier-2 `NMR1` raw binary frame directly from the read-only `Processed1D`
    /// snapshot without acquiring the `EngineCore` mutex.
    #[must_use]
    pub fn render_nmr1_frame(&self, req: &SpectraFrameRequest) -> Option<Vec<u8>> {
        let processed = self.read_nmr1()?;
        render_nmr1_frame_from_processed(&processed, req)
    }

    // -------------------------------------------------------------------------
    // NMR2 (2D Spectrum Viewport & Contour Tile Streaming)
    // -------------------------------------------------------------------------

    /// Publishes the active 2D NMR session (`Processed2D` + `TilePyramid2D`) for lock-free reads.
    pub fn publish_nmr2(&self, session: Arc<Loaded2DSession>) {
        if let Ok(mut guard) = self.nmr2.write() {
            *guard = Some(session);
        }
    }

    /// Clears the active 2D NMR snapshot (on study switch/clear).
    pub fn clear_nmr2(&self) {
        if let Ok(mut guard) = self.nmr2.write() {
            *guard = None;
        }
    }

    /// Returns a cloned `Arc<Loaded2DSession>` without locking `EngineCore` or `V05SessionState`.
    #[must_use]
    pub fn read_nmr2(&self) -> Option<Arc<Loaded2DSession>> {
        self.nmr2.read().ok().and_then(|g| g.clone())
    }

    /// Renders a Tier-2 `NMR2` binary contour frame directly from the read-only 2D snapshot
    /// without acquiring either `EngineCore` or `V05SessionState` mutexes.
    #[must_use]
    pub fn render_nmr2_frame(
        &self,
        req: &Render2DFrameRequestDto,
    ) -> Option<Result<Nmr2FrameResponseDto, String>> {
        let session = self.read_nmr2()?;
        Some(render_2d_frame_from_session(&session, req))
    }
}

/// Pure function rendering an `NMR1` frame from an immutable [`Processed1D`].
#[must_use]
pub fn render_nmr1_frame_from_processed(
    p: &Processed1D,
    req: &SpectraFrameRequest,
) -> Option<Vec<u8>> {
    let n = p.real.len();
    if n == 0 {
        return None;
    }
    let num_bins = req.num_bins.clamp(128, 4096) as usize;
    let sw = p.sw_ppm.max(1e-6);

    let k_start_f = ((p.offset_ppm - f64::from(req.ppm_left)) / sw) * (n as f64);
    let k_end_f = ((p.offset_ppm - f64::from(req.ppm_right)) / sw) * (n as f64);
    let k_start = (k_start_f.floor().max(0.0) as usize).min(n.saturating_sub(1));
    let k_end = (k_end_f.ceil().max((k_start + 1) as f64) as usize).min(n);

    let pivot_frac = ((p.offset_ppm - f64::from(req.pivot_ppm)) / sw).clamp(0.0, 1.0);
    let pivot_differs = (pivot_frac - p.phase.pivot_frac).abs() > 1e-5
        && (f64::from(req.ph1_deg).abs() > 1e-4 || p.phase.ph1_deg.abs() > 1e-4);
    let phase_differs = (f64::from(req.ph0_deg) - p.phase.ph0_deg).abs() > 1e-3
        || (f64::from(req.ph1_deg) - p.phase.ph1_deg).abs() > 1e-3
        || pivot_differs;

    if req.dragging_phase || phase_differs {
        let params = PhaseParams {
            ph0_deg: f64::from(req.ph0_deg),
            ph1_deg: f64::from(req.ph1_deg),
            pivot_frac,
        };
        Some(p.drag_phase_to_nmr1(k_start, k_end, num_bins, params))
    } else {
        Some(p.viewport_to_nmr1(k_start, k_end, num_bins))
    }
}
