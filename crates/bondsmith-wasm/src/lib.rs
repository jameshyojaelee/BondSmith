//! BondSmith engine for the browser / iOS Safari PWA.
//!
//! `client.ts` calls [`dispatch_json`] and [`dispatch_binary`] with the command names, argument
//! names and JSON shapes of `plugin:bondsmith|*` whenever no native backend is present.
//!
//! # Shared engine
//! Like `tauri-plugin-bondsmith`, this crate includes the desktop app's own source files by path,
//! so every platform runs the same CAD / NMR code. Those files use a few things a page does not
//! have, which are provided here instead of being changed there:
//! * `std::fs`, clocks, the temp directory: `bondsmith-memfs` takes the place of `std`;
//! * `tauri::ipc` and `bondsmith_ai::LiveNmrSnapshot`, named by two functions that are never
//!   called here: this crate stands in for both crates (see [`ipc`] and [`LiveNmrSnapshot`]).
//!
//! `cargo fmt` follows the paths and would reformat the desktop files: run `rustfmt` on this
//! crate's own files instead.
//!
//! # Differences from the native apps
//! RDKit is not included. Structures from SMILES use the 2D layout of `chem_model::naming`, and
//! copied SMILES are valid but not canonical. InChIKeys, CIP labels and "Clean up 2D" are missing.

extern crate self as bondsmith_ai;
#[cfg(target_arch = "wasm32")]
extern crate bondsmith_memfs as std;
extern crate self as tauri;

#[path = "../../../apps/desktop/src-tauri/src/backend.rs"]
pub mod backend;
#[path = "../../../apps/desktop/src-tauri/src/bruker_import.rs"]
pub mod bruker_import;
#[path = "../../../apps/desktop/src-tauri/src/draw_ops.rs"]
pub mod draw_ops;
#[path = "../../../apps/desktop/src-tauri/src/examples.rs"]
pub mod examples;
#[path = "../../../apps/desktop/src-tauri/src/ipc_wire.rs"]
pub mod ipc_wire;
#[path = "../../../apps/desktop/src-tauri/src/multi_spectra_import.rs"]
pub mod multi_spectra_import;
#[path = "../../tauri-plugin-bondsmith/src/payload.rs"]
pub mod payload;
#[path = "../../../apps/desktop/src-tauri/src/scheme_ops.rs"]
pub mod scheme_ops;
#[path = "../../../apps/desktop/src-tauri/src/scheme_templates.rs"]
pub mod scheme_templates;
#[path = "../../../apps/desktop/src-tauri/src/v04_dto.rs"]
pub mod v04_dto;
#[path = "../../tauri-plugin-bondsmith/src/v05_pure.rs"]
pub mod v05_pure;

pub mod commands;
#[cfg(target_arch = "wasm32")]
pub mod samples;

pub use commands::WasmCapabilities;

use std::cell::RefCell;

use js_sys::Uint8Array;
use wasm_bindgen::prelude::*;

use crate::backend::EngineCore;

/// `tauri::ipc` as far as `ipc_wire.rs` names it.
pub mod ipc {
    #[derive(Debug)]
    pub enum InvokeResponseBody {
        Raw(Vec<u8>),
    }

    #[derive(Debug)]
    pub struct Response(pub InvokeResponseBody);

    impl Response {
        #[must_use]
        pub fn new(body: InvokeResponseBody) -> Self {
            Self(body)
        }
    }
}

/// `payload.rs` resolves iOS container symlinks through this; the in-memory filesystem has none.
pub mod state {
    use std::path::{Path, PathBuf};

    #[must_use]
    pub fn resolve_system_symlink(path: &Path) -> PathBuf {
        path.to_path_buf()
    }
}

/// `bondsmith_ai::LiveNmrSnapshot` as far as `backend.rs` fills it in. Only AI chats read it.
#[derive(Debug, Clone)]
pub struct LiveNmrSnapshot {
    pub ppm_axis: Vec<f64>,
    pub intensity: Vec<f64>,
    pub offset_ppm: Option<f64>,
    pub sw_ppm: Option<f64>,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: String,
    pub ph0_deg: f64,
    pub ph1_deg: f64,
    pub manual_shift_delta_ppm: f64,
    pub baseline_applied: bool,
    pub experiment_title: Option<String>,
    pub is_dept_or_phase_edited: bool,
    pub temperature_k: Option<f64>,
}

thread_local! {
    static ENGINE: RefCell<Option<EngineCore>> = const { RefCell::new(None) };
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = console, js_name = error)]
    fn console_error(message: &str);
}

/// Runs once when the module is instantiated.
#[wasm_bindgen(start)]
pub fn start() {
    #[cfg(target_arch = "wasm32")]
    std::time::set_clock(js_sys::Date::now);
    std::panic::set_hook(Box::new(|info| {
        console_error(&format!("bondsmith-wasm: {info}"));
    }));
    #[cfg(target_arch = "wasm32")]
    if let Err(e) = samples::mount() {
        console_error(&format!("bondsmith-wasm: sample spectra unavailable: {e}"));
    }
}

fn with_engine<T>(run: impl FnOnce(&mut EngineCore) -> Result<T, String>) -> Result<T, JsValue> {
    ENGINE.with(|cell| {
        // A panic aborts the call without releasing the borrow. The document may be half-edited
        // then, so refuse further commands instead of continuing with it.
        let mut slot = cell.try_borrow_mut().map_err(|_| {
            JsValue::from_str(
                "The BondSmith engine stopped after an internal error. Reload the page.",
            )
        })?;
        run(slot.get_or_insert_with(EngineCore::new)).map_err(|e| JsValue::from_str(&e))
    })
}

/// Runs a command and returns its reply as JSON. Rejects with the message the native apps show.
#[wasm_bindgen]
pub fn dispatch_json(cmd: &str, args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_json(engine, cmd, args_json))
}

/// Runs one of the raw-bytes commands: `draw_get_scene_binary` (`BSDS`) or `drag_phase_frame`
/// (`NMR1`). The array owns its buffer: it is a copy, not a view into WASM memory.
#[wasm_bindgen]
pub fn dispatch_binary(cmd: &str, args_json: &str) -> Result<Uint8Array, JsValue> {
    with_engine(|engine| commands::run_binary(engine, cmd, args_json))
        .map(|bytes| Uint8Array::from(bytes.as_slice()))
}

/// JSON array of every command name [`dispatch_json`] and [`dispatch_binary`] accept.
#[wasm_bindgen]
#[must_use]
pub fn supported_commands() -> String {
    let names: Vec<&str> = commands::JSON_COMMANDS
        .iter()
        .chain(commands::BINARY_COMMANDS)
        .copied()
        .collect();
    serde_json::json!(names).to_string()
}

/// JSON object of explicit chemistry capability flags for the browser / WASM build so callers
/// never confuse the pure-Rust fallback engine with native RDKit.
#[wasm_bindgen]
#[must_use]
pub fn wasm_capabilities() -> String {
    serde_json::json!(WasmCapabilities::current()).to_string()
}

/// Pure-Rust v0.5 LaTeX `chemfig` / standalone TikZ exporter.
///
/// Accepts either `{ "req": { ... } }` or direct [`v05_pure::ExportChemfigRequest`] JSON (empty
/// string / `"{}"` exports the active canvas with default `chemfig` options).
#[wasm_bindgen]
pub fn chemfig(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_export_chemfig", args_json))
}

/// Pure-Rust v0.5 FAIR NMReData v2.0 `.sdf` exporter.
///
/// Accepts either `{ "req": { ... } }` or direct [`v05_pure::ExportNmreDataRequest`] JSON.
#[wasm_bindgen]
pub fn nmredata(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_export_nmredata", args_json))
}

/// Pure-Rust v0.5 Fulmer (2010) 1D NMR trace-impurity detector.
///
/// Accepts either `{ "req": { ... } }` or direct [`v05_pure::DetectNmrImpuritiesRequest`] JSON
/// (uses the loaded 1D spectrum or an explicit `peaks` array).
#[wasm_bindgen]
pub fn detect_trace_impurities(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "nmr_detect_impurities", args_json))
}

/// Pure-Rust v0.5 bounded nonlinear least-squares 1D NMR line-shape deconvolution.
///
/// Accepts either `{ "req": { ... } }` or direct [`v05_pure::DeconvolveNmrRegionRequest`] JSON.
#[wasm_bindgen]
pub fn deconvolve_region(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "nmr_deconvolve_region", args_json))
}

/// Pure-Rust v0.5 peptide, DNA, RNA, and modified oligonucleotide (HELM) builder.
///
/// Accepts either `{ "req": { ... } }` or direct [`v05_pure::BuildHelmBiopolymerRequest`] JSON.
#[wasm_bindgen]
pub fn build_biopolymer_helm(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_build_helm_biopolymer", args_json))
}
