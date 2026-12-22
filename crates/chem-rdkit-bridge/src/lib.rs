//! `chem-rdkit-bridge`: lazy, run-time-loaded bridge to BondSmith's single bundled
//! `libchem_rdkit` (pinned RDKit + Schrodinger CoordGen + IUPAC InChI, see
//! `native/rdkit-bridge/`), plus pure-Rust formula / mass math.
//!
//! * Nothing native is linked at build time: `cargo check` never touches CMake or RDKit.
//! * The library is located and loaded on first use ([`bridge`]) or eagerly on a worker
//!   thread ([`init_in_background`]) so app start-up never waits for it.
//! * Search order: `$BONDSMITH_RDKIT_LIB` (file or directory), then next to the executable
//!   (`./`, `lib/`, `../Frameworks/`, `../lib/`, `Frameworks/`), then, in debug builds, the
//!   in-repo dev build `native/rdkit-bridge/build/dist/lib/`.
//!
//! ```no_run
//! let rd = chem_rdkit_bridge::bridge()?;
//! let mol = rd.from_smiles("CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O")?; // (S)-ibuprofen
//! let props = mol.properties()?;
//! println!("{} {:.6} {:?}", props.hill_formula, props.monoisotopic_mass, props.inchikey);
//! # Ok::<(), chem_rdkit_bridge::BridgeError>(())
//! ```

pub mod descriptors;
mod error;
mod ffi;
pub mod isotope;
pub mod mass;
mod types;

use std::sync::OnceLock;
use std::thread::JoinHandle;

pub use error::{BridgeError, MassError, StatusCode};
pub use ffi::{EXPECTED_ABI_VERSION, LIB_ENV_VAR, RdkitBridge, candidate_paths, library_file_name};
pub use mass::{AdductMasses, Composition, ELECTRON_MASS_U, Nuclide};
pub use types::{
    Atom2D, Bond2D, BondKind, BondStereo, ChiralTag, CipAssignment, CipLabel, Layout, Molecule2D,
    MoleculeProperties, StereoElement, StereoKind, StereoSpecified, WedgeKind,
};

static BRIDGE: OnceLock<Result<RdkitBridge, String>> = OnceLock::new();

/// The process-wide bridge, loading `libchem_rdkit` on first call.
///
/// The outcome of the first attempt (success or failure) is cached for the lifetime of the
/// process; use [`RdkitBridge::load`] directly to retry with an explicit path.
pub fn bridge() -> Result<&'static RdkitBridge, BridgeError> {
    BRIDGE
        .get_or_init(|| RdkitBridge::discover().map_err(|e| e.to_string()))
        .as_ref()
        .map_err(|e| BridgeError::Unavailable(e.clone()))
}

/// True once the bridge has been loaded successfully (never blocks).
pub fn is_loaded() -> bool {
    matches!(BRIDGE.get(), Some(Ok(_)))
}

/// Starts loading the library on a background thread (call after the first window
/// paint). Joining the handle is optional; [`bridge`] blocks only if loading is still in
/// flight.
pub fn init_in_background() -> JoinHandle<()> {
    std::thread::Builder::new()
        .name("chem-rdkit-init".into())
        .spawn(|| {
            let _ = bridge();
        })
        .expect("failed to spawn chem-rdkit-init thread")
}
