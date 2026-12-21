//! Locating, loading and calling `libchem_rdkit` through its pure C ABI.
//!
//! This is the only module that contains `unsafe` code. Invariants relied upon:
//! * every function pointer is resolved from `RdkitBridge::lib`, which is stored in the
//!   same struct and therefore outlives the pointers;
//! * every pointer the library hands out is released with the library's own
//!   `chem_bridge_free_string` / `chem_bridge_free_buffer` (no cross-allocator frees);
//! * the library catches all C++ exceptions, so no unwinding crosses the boundary.
#![allow(unsafe_code)]

use std::ffi::{CStr, CString, c_char};
use std::path::{Path, PathBuf};

use libloading::Library;

use crate::error::{BridgeError, StatusCode};
use crate::types::Molecule2D;

/// C ABI revision this crate understands (`CHEM_BRIDGE_ABI_VERSION`).
pub const EXPECTED_ABI_VERSION: u32 = 1;

/// Environment variable that overrides library discovery (file or directory).
pub const LIB_ENV_VAR: &str = "BONDSMITH_RDKIT_LIB";

type AbiFn = unsafe extern "C" fn() -> u32;
type VersionFn = unsafe extern "C" fn() -> *const c_char;
type InfoFn = unsafe extern "C" fn(*mut *mut c_char, *mut *mut c_char) -> i32;
type JsonFn = unsafe extern "C" fn(*const c_char, *mut *mut c_char, *mut *mut c_char) -> i32;
type CoordsFn =
    unsafe extern "C" fn(*const c_char, *mut *mut u8, *mut usize, *mut *mut c_char) -> i32;
type FreeStrFn = unsafe extern "C" fn(*mut c_char);
type FreeBufFn = unsafe extern "C" fn(*mut u8);

/// Platform file name: `libchem_rdkit.dylib`, `libchem_rdkit.so` or `chem_rdkit.dll`.
pub fn library_file_name() -> String {
    libloading::library_filename("chem_rdkit")
        .to_string_lossy()
        .into_owned()
}

/// Candidate locations, in search order:
/// 1. `$BONDSMITH_RDKIT_LIB` (a file, or a directory containing the library);
/// 2. next to the canonicalized executable: `<exe dir>/`, `<exe dir>/lib/`,
///    `<exe dir>/../Frameworks/` (macOS `.app`), `<exe dir>/../lib/` (Linux `$ORIGIN/../lib`),
///    `<exe dir>/Frameworks/`;
/// 3. Linux AppImage: `$APPDIR/usr/lib/libchem_rdkit.so`;
/// 4. debug builds only: the in-repo dev build `native/rdkit-bridge/build/dist/lib/`.
pub fn candidate_paths() -> Vec<PathBuf> {
    let name = library_file_name();
    let mut out = Vec::new();
    if let Some(v) = std::env::var_os(LIB_ENV_VAR).filter(|v| !v.is_empty()) {
        let p = PathBuf::from(v);
        if p.is_dir() {
            out.push(p.join(&name));
        } else {
            out.push(p);
        }
    }
    if let Some(dir) = std::env::current_exe()
        .ok()
        .map(|e| e.canonicalize().unwrap_or(e))
        .and_then(|e| e.parent().map(Path::to_path_buf))
    {
        out.push(dir.join(&name));
        out.push(dir.join("lib").join(&name));
        out.push(dir.join("..").join("Frameworks").join(&name));
        out.push(dir.join("..").join("lib").join(&name));
        out.push(dir.join("Frameworks").join(&name));
    }
    if cfg!(target_os = "linux")
        && let Some(appdir) = std::env::var_os("APPDIR").filter(|v| !v.is_empty())
    {
        out.push(PathBuf::from(appdir).join("usr").join("lib").join(&name));
    }
    if cfg!(debug_assertions) {
        out.push(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../native/rdkit-bridge/build/dist/lib")
                .join(&name),
        );
    }
    out
}

/// A loaded `libchem_rdkit` with all entry points resolved.
pub struct RdkitBridge {
    path: PathBuf,
    rdkit_version: String,
    abi_version: u32,
    build_info: InfoFn,
    from_smiles: JsonFn,
    clean_2d: JsonFn,
    props_from_molblock: JsonFn,
    smiles_coords: CoordsFn,
    free_string: FreeStrFn,
    free_buffer: FreeBufFn,
    // Must be declared last so it is dropped after nothing else can use the pointers.
    _lib: Library,
}

impl std::fmt::Debug for RdkitBridge {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RdkitBridge")
            .field("path", &self.path)
            .field("rdkit_version", &self.rdkit_version)
            .field("abi_version", &self.abi_version)
            .finish_non_exhaustive()
    }
}

fn sym<T: Copy>(lib: &Library, path: &Path, name: &'static str) -> Result<T, BridgeError> {
    let cname = format!("{name}\0");
    // SAFETY: `T` is the exact `extern "C"` signature declared in chem_bridge.h for
    // `name`; the pointer is copied out and only used while `lib` is alive.
    unsafe { lib.get::<T>(cname.as_bytes()) }
        .map(|s| *s)
        .map_err(|source| BridgeError::Symbol {
            name,
            path: path.to_path_buf(),
            source,
        })
}

impl RdkitBridge {
    /// Searches [`candidate_paths`] and loads the first library that exists.
    pub fn discover() -> Result<Self, BridgeError> {
        let candidates = candidate_paths();
        match candidates.iter().find(|p| p.is_file()) {
            Some(p) => Self::load(p),
            None => Err(BridgeError::LibraryNotFound {
                searched: candidates,
            }),
        }
    }

    /// Loads the library at `path` and verifies its ABI revision.
    pub fn load(path: impl AsRef<Path>) -> Result<Self, BridgeError> {
        let path = path.as_ref().to_path_buf();
        // SAFETY: loading runs the library's static initialisers. libchem_rdkit's are
        // RDKit's own (periodic table, loggers) and have no preconditions.
        let lib = unsafe { Library::new(&path) }.map_err(|source| BridgeError::Load {
            path: path.clone(),
            source,
        })?;
        let abi: AbiFn = sym(&lib, &path, "chem_bridge_abi_version")?;
        // SAFETY: no arguments, returns a plain integer.
        let abi_version = unsafe { abi() };
        if abi_version != EXPECTED_ABI_VERSION {
            return Err(BridgeError::AbiMismatch {
                expected: EXPECTED_ABI_VERSION,
                found: abi_version,
            });
        }
        let version: VersionFn = sym(&lib, &path, "chem_bridge_rdkit_version")?;
        // SAFETY: returns a static NUL-terminated string owned by the library.
        let rdkit_version = unsafe { CStr::from_ptr(version()) }
            .to_string_lossy()
            .into_owned();
        Ok(Self {
            rdkit_version,
            abi_version,
            build_info: sym(&lib, &path, "chem_bridge_build_info_json")?,
            from_smiles: sym(&lib, &path, "chem_bridge_from_smiles_json")?,
            clean_2d: sym(&lib, &path, "chem_bridge_clean_2d_molblock")?,
            props_from_molblock: sym(&lib, &path, "chem_bridge_mol_properties_from_molblock")?,
            smiles_coords: sym(&lib, &path, "chem_bridge_smiles_coords_f32")?,
            free_string: sym(&lib, &path, "chem_bridge_free_string")?,
            free_buffer: sym(&lib, &path, "chem_bridge_free_buffer")?,
            path,
            _lib: lib,
        })
    }

    /// Path the library was loaded from.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// RDKit version compiled into the library, e.g. `"2026.03.6"`.
    pub fn rdkit_version(&self) -> &str {
        &self.rdkit_version
    }

    /// C ABI revision reported by the library.
    pub fn abi_version(&self) -> u32 {
        self.abi_version
    }

    /// Takes ownership of a library-allocated string and frees it with the library.
    fn take_string(&self, p: *mut c_char) -> Option<String> {
        if p.is_null() {
            return None;
        }
        // SAFETY: `p` is a NUL-terminated string allocated by libchem_rdkit and not yet
        // freed; it is freed exactly once, by the library's own allocator.
        let s = unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned();
        unsafe { (self.free_string)(p) };
        Some(s)
    }

    fn finish(
        &self,
        status: i32,
        out: *mut c_char,
        err: *mut c_char,
    ) -> Result<String, BridgeError> {
        let out = self.take_string(out);
        let err = self.take_string(err);
        if status != 0 {
            return Err(BridgeError::Native {
                code: StatusCode::from_raw(status),
                message: err.unwrap_or_else(|| "no message".to_owned()),
            });
        }
        out.ok_or_else(|| BridgeError::Native {
            code: StatusCode::Internal,
            message: "OK status without payload".to_owned(),
        })
    }

    fn call_json(&self, f: JsonFn, input: &str) -> Result<String, BridgeError> {
        let c = CString::new(input)
            .map_err(|_| BridgeError::InvalidInput("input contains an interior NUL byte".into()))?;
        let mut out: *mut c_char = std::ptr::null_mut();
        let mut err: *mut c_char = std::ptr::null_mut();
        // SAFETY: `c` is a valid NUL-terminated string for the duration of the call and
        // both out-pointers point at writable locals.
        let status = unsafe { f(c.as_ptr(), &mut out, &mut err) };
        self.finish(status, out, err)
    }

    /// Component versions compiled into the library (RDKit, CoordGen, maeparser, InChI, Boost).
    pub fn build_info(&self) -> Result<serde_json::Value, BridgeError> {
        let mut out: *mut c_char = std::ptr::null_mut();
        let mut err: *mut c_char = std::ptr::null_mut();
        // SAFETY: both out-pointers point at writable locals.
        let status = unsafe { (self.build_info)(&mut out, &mut err) };
        Ok(serde_json::from_str(&self.finish(status, out, err)?)?)
    }

    /// Raw JSON for [`Self::from_smiles`].
    pub fn from_smiles_json(&self, smiles: &str) -> Result<String, BridgeError> {
        self.call_json(self.from_smiles, smiles)
    }

    /// SMILES -> CoordGen 2D + CIP + wedges + canonical SMILES + InChI/InChIKey.
    pub fn from_smiles(&self, smiles: &str) -> Result<Molecule2D, BridgeError> {
        Ok(serde_json::from_str(&self.from_smiles_json(smiles)?)?)
    }

    /// V2000/V3000 molblock -> CoordGen 2D clean-up (atom order preserved).
    pub fn clean_2d_molblock(&self, molblock: &str) -> Result<Molecule2D, BridgeError> {
        Ok(serde_json::from_str(
            &self.call_json(self.clean_2d, molblock)?,
        )?)
    }

    /// V2000/V3000 molblock -> identifiers and CIP labels, keeping the input geometry.
    pub fn properties_from_molblock(&self, molblock: &str) -> Result<Molecule2D, BridgeError> {
        Ok(serde_json::from_str(
            &self.call_json(self.props_from_molblock, molblock)?,
        )?)
    }

    /// SMILES -> CoordGen coordinates only (`[x, y]` per atom, SMILES atom order).
    pub fn smiles_coords(&self, smiles: &str) -> Result<Vec<[f32; 2]>, BridgeError> {
        let c = CString::new(smiles)
            .map_err(|_| BridgeError::InvalidInput("input contains an interior NUL byte".into()))?;
        let mut buf: *mut u8 = std::ptr::null_mut();
        let mut len: usize = 0;
        let mut err: *mut c_char = std::ptr::null_mut();
        // SAFETY: valid C string and writable out-pointers.
        let status = unsafe { (self.smiles_coords)(c.as_ptr(), &mut buf, &mut len, &mut err) };
        let err = self.take_string(err);
        if status != 0 {
            if !buf.is_null() {
                // SAFETY: library-allocated buffer, freed once by the library.
                unsafe { (self.free_buffer)(buf) };
            }
            return Err(BridgeError::Native {
                code: StatusCode::from_raw(status),
                message: err.unwrap_or_default(),
            });
        }
        let coords = if buf.is_null() || len == 0 {
            Vec::new()
        } else {
            // SAFETY: the library guarantees `len` readable bytes at `buf`.
            let bytes = unsafe { std::slice::from_raw_parts(buf, len) };
            bytes
                .as_chunks::<8>().0.iter()
                .map(|c| {
                    [
                        f32::from_le_bytes([c[0], c[1], c[2], c[3]]),
                        f32::from_le_bytes([c[4], c[5], c[6], c[7]]),
                    ]
                })
                .collect()
        };
        if !buf.is_null() {
            // SAFETY: library-allocated buffer, freed once by the library.
            unsafe { (self.free_buffer)(buf) };
        }
        Ok(coords)
    }
}

// `RdkitBridge` is Send + Sync automatically (Library, fn pointers, owned strings). That
// is sound because chem_bridge.h documents every entry point as safe to call
// concurrently (CoordGen and InChI are serialised inside the library).
