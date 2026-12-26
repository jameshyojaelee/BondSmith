//! BondSmith engine for the browser / iOS Safari PWA.
//!
//! `client.ts` calls [`dispatch_json`] and [`dispatch_binary`] with the command names, argument
//! names and JSON shapes of `plugin:bondsmith|*` whenever no native backend is present.
//!
//! # Shared engine
//! Imports [`bondsmith_engine`] directly via Cargo dependency (zero cross-crate `#[path]`
//! splices). Pure-Rust 2D `NMR2` (`IST-S` NUS & `IN0` phase), qNMR (`D1/T1` audit), TLC,
//! mechanism checking, pseudo-2D, `.mzML` MS-Numpress/UV-DAD/Chiral `%ee`, Spectroscopy CLI,
//! Reviewer #2 Pre-Submission Audit, Overleaf `compounds.sty`, Track-Changes `.docx` patching,
//! and native `CDX`/`CDXML` clipboard payloads are unlocked directly in the browser.
//!
//! # Differences from the native apps
//! RDKit C++ bridge is not included. Structures from SMILES use the pure-Rust 2D layout of
//! `chem_model::naming`, and InChIKeys / CIP / CoordGen are absent (surfaced honestly via
//! [`runtime_capabilities`]).

#[cfg(target_arch = "wasm32")]
extern crate bondsmith_memfs as std;

pub use bondsmith_engine::{
    RuntimeCapabilities, backend, bruker_import, capabilities, draw_ops, examples, ipc_wire,
    multi_spectra_import, organic_ops, payload, scheme_ops, scheme_templates, snapshots,
    superatoms, v04_dto, v05_dto, v05_engine, v05_pure, v12_ops, v13_ops,
};

pub mod commands;
#[cfg(target_arch = "wasm32")]
pub mod samples;

pub use commands::WasmCapabilities;

use std::cell::RefCell;

use js_sys::Uint8Array;
use wasm_bindgen::prelude::*;

use bondsmith_engine::EngineCore;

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

/// JSON object of unified [`RuntimeCapabilities`] (`rdkit`, `nmr2d`, `mzml`, `native_fs`, `ai`,
/// `zero_egress_policy`) for the active browser / WASM profile (`full` vs `viewer-only`).
#[wasm_bindgen]
#[must_use]
pub fn runtime_capabilities() -> String {
    serde_json::json!(RuntimeCapabilities::for_wasm()).to_string()
}

/// Pure-Rust v0.5 LaTeX `chemfig` / standalone TikZ exporter.
#[wasm_bindgen]
pub fn chemfig(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_export_chemfig", args_json))
}

/// Pure-Rust v0.5 FAIR NMReData v2.0 `.sdf` exporter.
#[wasm_bindgen]
pub fn nmredata(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_export_nmredata", args_json))
}

/// Pure-Rust v0.5 Fulmer (2010) 1D NMR trace-impurity detector.
#[wasm_bindgen]
pub fn detect_trace_impurities(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "nmr_detect_impurities", args_json))
}

/// Pure-Rust v0.5 bounded nonlinear least-squares 1D NMR line-shape deconvolution.
#[wasm_bindgen]
pub fn deconvolve_region(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "nmr_deconvolve_region", args_json))
}

/// Pure-Rust v0.5 peptide, DNA, RNA, and modified oligonucleotide (HELM) builder.
#[wasm_bindgen]
pub fn build_biopolymer_helm(args_json: &str) -> Result<String, JsValue> {
    with_engine(|engine| commands::run_v05_direct(engine, "chem_build_helm_biopolymer", args_json))
}
