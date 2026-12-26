//! Runtime capability discovery across Desktop, iOS plugin, CLI, and WASM hosts.
//!
//! Honors the enterprise IT zero-egress lock (`BONDSMITH_ZERO_EGRESS=1`), disabling cloud AI
//! network egress deterministically when enabled.

use serde::{Deserialize, Serialize};

/// Environment variable enforcing enterprise zero-egress policy (`1`, `true`, `yes`, `on`).
pub const ZERO_EGRESS_ENV_VAR: &str = "BONDSMITH_ZERO_EGRESS";

/// Explicit runtime capabilities exposed via `get_runtime_capabilities` across Desktop,
/// `tauri-plugin-bondsmith`, and `bondsmith-wasm`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct RuntimeCapabilities {
    /// Native RDKit C++ bridge (CoordGen, canonical SMILES, InChIKey, CIP, ETKDG) is active.
    pub rdkit: bool,
    /// Pure-Rust 2D NMR processing, IST-S NUS reconstruction, and `NMR2` tile contouring.
    pub nmr2d: bool,
    /// Pure-Rust `.mzML` LC-MS / HRMS / UV-DAD / chiral `%ee` analysis.
    pub mzml: bool,
    /// Native host OS filesystem access (`false` in sandboxed browser WASM).
    pub native_fs: bool,
    /// AI assistant / CASE referee availability (strictly `false` under `zero_egress_policy`
    /// or when compiled without the `ai` feature).
    pub ai: bool,
    /// Enterprise zero-egress lock (`BONDSMITH_ZERO_EGRESS=1` on native, or always-local WASM).
    pub zero_egress_policy: bool,
    /// Local offline-first open chemistry lookup SQLite shards (`true` on Desktop/Plugin/CLI,
    /// `false` on `wasm32`).
    #[serde(default)]
    pub open_lookup: bool,
}

/// Parses an environment variable value for `BONDSMITH_ZERO_EGRESS`.
#[must_use]
pub fn parse_zero_egress_flag(raw: Option<&str>) -> bool {
    let Some(val) = raw.map(str::trim) else {
        return false;
    };
    val == "1"
        || val.eq_ignore_ascii_case("true")
        || val.eq_ignore_ascii_case("yes")
        || val.eq_ignore_ascii_case("on")
}

/// Returns `true` when `BONDSMITH_ZERO_EGRESS` is actively locking out external network egress.
#[must_use]
pub fn is_zero_egress_enforced() -> bool {
    #[cfg(target_arch = "wasm32")]
    {
        true
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let raw = std::env::var(ZERO_EGRESS_ENV_VAR).ok();
        parse_zero_egress_flag(raw.as_deref())
    }
}

impl RuntimeCapabilities {
    /// Detects capabilities for the current process, combining compile-time features, live RDKit
    /// load state, target platform, and `BONDSMITH_ZERO_EGRESS=1`.
    #[must_use]
    pub fn detect(rdkit_loaded: bool) -> Self {
        let zero_egress = is_zero_egress_enforced();
        Self::from_flags(
            cfg!(feature = "rdkit") && rdkit_loaded && !cfg!(target_arch = "wasm32"),
            !cfg!(feature = "viewer-only"),
            !cfg!(feature = "viewer-only"),
            !cfg!(target_arch = "wasm32"),
            cfg!(feature = "ai") && !cfg!(target_arch = "wasm32") && !cfg!(feature = "viewer-only"),
            zero_egress,
        )
    }

    /// Constructs capabilities from explicit booleans while enforcing the zero-egress invariant
    /// (`zero_egress_policy == true` forces `ai == false`).
    #[must_use]
    pub const fn from_flags(
        rdkit: bool,
        nmr2d: bool,
        mzml: bool,
        native_fs: bool,
        ai: bool,
        zero_egress_policy: bool,
    ) -> Self {
        Self {
            rdkit,
            nmr2d,
            mzml,
            native_fs,
            ai: if zero_egress_policy { false } else { ai },
            zero_egress_policy,
            open_lookup: native_fs && !cfg!(target_arch = "wasm32"),
        }
    }

    /// Capability matrix for the full browser / WASM engine (pure-Rust 2D NMR2 & `.mzML`
    /// unlocked; zero native FS, zero RDKit C++ bridge, zero network egress).
    #[must_use]
    pub const fn for_wasm() -> Self {
        Self {
            rdkit: false,
            nmr2d: !cfg!(feature = "viewer-only"),
            mzml: !cfg!(feature = "viewer-only"),
            native_fs: false,
            ai: false,
            zero_egress_policy: true,
            open_lookup: false,
        }
    }

    /// Capability matrix for the compact `viewer-only` browser build.
    #[must_use]
    pub const fn for_viewer_only() -> Self {
        Self {
            rdkit: false,
            nmr2d: false,
            mzml: false,
            native_fs: false,
            ai: false,
            zero_egress_policy: true,
            open_lookup: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_egress_flag_parses_truthy_and_falsy_values() {
        assert!(parse_zero_egress_flag(Some("1")));
        assert!(parse_zero_egress_flag(Some("true")));
        assert!(parse_zero_egress_flag(Some("TRUE")));
        assert!(parse_zero_egress_flag(Some(" yes ")));
        assert!(parse_zero_egress_flag(Some("on")));
        assert!(!parse_zero_egress_flag(Some("0")));
        assert!(!parse_zero_egress_flag(Some("false")));
        assert!(!parse_zero_egress_flag(Some("")));
        assert!(!parse_zero_egress_flag(None));
    }

    #[test]
    fn zero_egress_policy_forces_ai_disabled() {
        let locked = RuntimeCapabilities::from_flags(true, true, true, true, true, true);
        assert!(locked.zero_egress_policy);
        assert!(!locked.ai);
        assert!(locked.rdkit);
        assert!(locked.nmr2d);
        assert!(locked.mzml);
        assert_eq!(locked.open_lookup, !cfg!(target_arch = "wasm32"));

        let open = RuntimeCapabilities::from_flags(true, true, true, true, true, false);
        assert!(!open.zero_egress_policy);
        assert!(open.ai);
        assert_eq!(open.open_lookup, !cfg!(target_arch = "wasm32"));
    }

    #[test]
    fn wasm_capabilities_unlock_nmr2d_and_mzml_with_zero_egress() {
        let caps = RuntimeCapabilities::for_wasm();
        assert!(!caps.rdkit);
        assert!(caps.nmr2d);
        assert!(caps.mzml);
        assert!(!caps.native_fs);
        assert!(!caps.ai);
        assert!(caps.zero_egress_policy);
        assert!(!caps.open_lookup);
    }
}
