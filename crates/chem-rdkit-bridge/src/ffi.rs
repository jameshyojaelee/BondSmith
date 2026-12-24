//! Locating, loading and calling `libchem_rdkit` through its pure C ABI.
//!
//! This is the only module that contains `unsafe` code. Invariants relied upon:
//! * on desktop, every function pointer is resolved from `RdkitBridge::lib`, which is stored in
//!   the same struct and therefore outlives the pointers;
//! * on iOS with `bondsmith_ios_static_rdkit`, the C ABI entry points are statically linked
//!   from `ChemRdkit.xcframework` (`libchem_rdkit.a`) (with `chem_bridge_embed_conformers_json`
//!   enabled automatically when `bondsmith_ios_static_etkdg` is detected in the archive);
//! * every pointer the library hands out is released with the library's own
//!   `chem_bridge_free_string` / `chem_bridge_free_buffer` (no cross-allocator frees);
//! * the library catches all C++ exceptions, so no unwinding crosses the boundary.
#![allow(unsafe_code)]

/// C ABI revision this crate understands (`CHEM_BRIDGE_ABI_VERSION`).
pub const EXPECTED_ABI_VERSION: u32 = 1;

/// Environment variable that overrides library discovery (file or directory).
pub const LIB_ENV_VAR: &str = "BONDSMITH_RDKIT_LIB";

/// Normalizes a Rust `u32` seed into a strictly positive `c_int` for RDKit ETKDGv3.
///
/// RDKit treats negative seeds as unseeded and computes per-conformer seeds as
/// `(ci + 1) * randomSeed`, which collapses `randomSeed == 0` to a single unique conformer.
/// Mapping `0` (and `0x8000_0000` after masking) to `0x517c_c1b7` matches `chem_bridge.cpp`
/// and guarantees strictly positive deterministic multi-conformer sampling.
#[cfg(any(
    not(any(target_os = "ios", target_arch = "wasm32")),
    bondsmith_ios_static_etkdg
))]
fn normalize_etkdg_seed(seed: u32) -> std::ffi::c_int {
    let masked = seed & 0x7fff_ffff;
    let positive = if masked == 0 { 0x517c_c1b7 } else { masked };
    positive as std::ffi::c_int
}

#[cfg(not(any(target_os = "ios", target_arch = "wasm32")))]
mod desktop {
    use std::ffi::{CStr, CString, c_char, c_int};
    use std::path::{Path, PathBuf};

    use libloading::Library;

    use super::{EXPECTED_ABI_VERSION, LIB_ENV_VAR};
    use crate::error::{BridgeError, StatusCode};
    use crate::types::Molecule2D;

    type AbiFn = unsafe extern "C" fn() -> u32;
    type VersionFn = unsafe extern "C" fn() -> *const c_char;
    type InfoFn = unsafe extern "C" fn(*mut *mut c_char, *mut *mut c_char) -> i32;
    type JsonFn = unsafe extern "C" fn(*const c_char, *mut *mut c_char, *mut *mut c_char) -> i32;
    type CoordsFn =
        unsafe extern "C" fn(*const c_char, *mut *mut u8, *mut usize, *mut *mut c_char) -> i32;
    type EmbedConformersFn = unsafe extern "C" fn(
        *const c_char,
        c_int,
        c_int,
        c_int,
        *mut *mut c_char,
        *mut *mut c_char,
    ) -> i32;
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
        embed_conformers_json: Option<EmbedConformersFn>,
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
                .field("has_etkdg_conformers", &self.embed_conformers_json.is_some())
                .finish_non_exhaustive()
        }
    }

    /// # Safety
    ///
    /// `T` must match the exact `extern "C"` function pointer signature exported as `name`
    /// in `chem_bridge.h`, and the returned pointer must never be invoked after `lib` is dropped.
    unsafe fn sym<T: Copy>(lib: &Library, path: &Path, name: &'static str) -> Result<T, BridgeError> {
        let cname = format!("{name}\0");
        // SAFETY: caller upholds that `T` matches the exact C ABI signature of `name`
        // and that the copied function pointer does not outlive `lib`.
        unsafe { lib.get::<T>(cname.as_bytes()) }
            .map(|s| *s)
            .map_err(|source| BridgeError::Symbol {
                name,
                path: path.to_path_buf(),
                source,
            })
    }

    /// # Safety
    ///
    /// `T` must match the exact `extern "C"` function pointer signature exported as `name`
    /// in `chem_bridge.h`, and any returned pointer must never be invoked after `lib` is dropped.
    unsafe fn opt_sym<T: Copy>(lib: &Library, name: &'static str) -> Option<T> {
        let cname = format!("{name}\0");
        // SAFETY: caller upholds that `T` matches the exact C ABI signature of `name`
        // and that the copied function pointer does not outlive `lib`.
        unsafe { lib.get::<T>(cname.as_bytes()) }.ok().map(|s| *s)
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
            // SAFETY: `AbiFn` matches `chem_bridge_abi_version` in chem_bridge.h; `lib` stays alive.
            let abi: AbiFn = unsafe { sym(&lib, &path, "chem_bridge_abi_version") }?;
            // SAFETY: no arguments, returns a plain integer.
            let abi_version = unsafe { abi() };
            if abi_version != EXPECTED_ABI_VERSION {
                return Err(BridgeError::AbiMismatch {
                    expected: EXPECTED_ABI_VERSION,
                    found: abi_version,
                });
            }
            // SAFETY: `VersionFn` matches `chem_bridge_rdkit_version` in chem_bridge.h.
            let version: VersionFn = unsafe { sym(&lib, &path, "chem_bridge_rdkit_version") }?;
            // SAFETY: returns a static NUL-terminated string owned by the library.
            let rdkit_version = unsafe { CStr::from_ptr(version()) }
                .to_string_lossy()
                .into_owned();
            // SAFETY: each symbol type alias matches the exact C ABI declaration in chem_bridge.h
            // (verified for ABI 1 above), and `_lib` is stored last in `Self` so it outlives all
            // copied function pointers.
            unsafe {
                Ok(Self {
                    rdkit_version,
                    abi_version,
                    build_info: sym(&lib, &path, "chem_bridge_build_info_json")?,
                    from_smiles: sym(&lib, &path, "chem_bridge_from_smiles_json")?,
                    clean_2d: sym(&lib, &path, "chem_bridge_clean_2d_molblock")?,
                    props_from_molblock: sym(
                        &lib,
                        &path,
                        "chem_bridge_mol_properties_from_molblock",
                    )?,
                    smiles_coords: sym(&lib, &path, "chem_bridge_smiles_coords_f32")?,
                    embed_conformers_json: opt_sym(&lib, "chem_bridge_embed_conformers_json"),
                    free_string: sym(&lib, &path, "chem_bridge_free_string")?,
                    free_buffer: sym(&lib, &path, "chem_bridge_free_buffer")?,
                    path,
                    _lib: lib,
                })
            }
        }

        /// Whether the loaded `libchem_rdkit` exports the optional ETKDGv3 conformer
        /// embedding symbol (`chem_bridge_embed_conformers_json`).
        pub fn has_etkdg_conformers(&self) -> bool {
            self.embed_conformers_json.is_some()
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
            let c = CString::new(input).map_err(|_| {
                BridgeError::InvalidInput("input contains an interior NUL byte".into())
            })?;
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
            let c = CString::new(smiles).map_err(|_| {
                BridgeError::InvalidInput("input contains an interior NUL byte".into())
            })?;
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
                    .as_chunks::<8>()
                    .0
                    .iter()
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

        /// SMILES -> RDKit ETKDGv3 multi-conformer ensemble + MMFF94s/UFF optimization as JSON.
        ///
        /// Returns `Ok(None)` when the loaded `libchem_rdkit` binary lacks the additive
        /// `chem_bridge_embed_conformers_json` symbol so callers can fall back cleanly.
        pub fn embed_conformers_etkdg(
            &self,
            smiles: &str,
            max_confs: usize,
            seed: u32,
            use_mmff94s: bool,
        ) -> Result<Option<String>, BridgeError> {
            let Some(f) = self.embed_conformers_json else {
                return Ok(None);
            };
            if max_confs == 0 {
                return Err(BridgeError::InvalidInput(
                    "max_confs must be at least 1".into(),
                ));
            }
            let c = CString::new(smiles).map_err(|_| {
                BridgeError::InvalidInput("input contains an interior NUL byte".into())
            })?;
            let max_c = c_int::try_from(max_confs).unwrap_or(c_int::MAX);
            let seed_c = super::normalize_etkdg_seed(seed);
            let mmff94s_c = c_int::from(use_mmff94s);
            let mut out: *mut c_char = std::ptr::null_mut();
            let mut err: *mut c_char = std::ptr::null_mut();
            // SAFETY: `c` is a valid NUL-terminated C string for the duration of the call,
            // and both `out` and `err` point to writable local pointers.
            let status = unsafe { f(c.as_ptr(), max_c, seed_c, mmff94s_c, &mut out, &mut err) };
            Ok(Some(self.finish(status, out, err)?))
        }
    }
}

#[cfg(any(target_os = "ios", target_arch = "wasm32"))]
mod ios {
    use std::path::{Path, PathBuf};

    use crate::error::BridgeError;
    use crate::types::Molecule2D;

    #[cfg(bondsmith_ios_static_rdkit)]
    use std::ffi::{CStr, CString, c_char};
    #[cfg(bondsmith_ios_static_etkdg)]
    use std::ffi::c_int;

    #[cfg(bondsmith_ios_static_rdkit)]
    use super::EXPECTED_ABI_VERSION;
    #[cfg(bondsmith_ios_static_rdkit)]
    use crate::error::StatusCode;

    #[cfg(bondsmith_ios_static_rdkit)]
    type JsonFn = unsafe extern "C" fn(*const c_char, *mut *mut c_char, *mut *mut c_char) -> i32;

    #[cfg(bondsmith_ios_static_rdkit)]
    unsafe extern "C" {
        fn chem_bridge_abi_version() -> u32;
        fn chem_bridge_rdkit_version() -> *const c_char;
        fn chem_bridge_build_info_json(
            out_json: *mut *mut c_char,
            out_err: *mut *mut c_char,
        ) -> i32;
        fn chem_bridge_from_smiles_json(
            smiles: *const c_char,
            out_json: *mut *mut c_char,
            out_err: *mut *mut c_char,
        ) -> i32;
        fn chem_bridge_clean_2d_molblock(
            molblock: *const c_char,
            out_json: *mut *mut c_char,
            out_err: *mut *mut c_char,
        ) -> i32;
        fn chem_bridge_mol_properties_from_molblock(
            molblock: *const c_char,
            out_json: *mut *mut c_char,
            out_err: *mut *mut c_char,
        ) -> i32;
        fn chem_bridge_smiles_coords_f32(
            smiles: *const c_char,
            out_buf: *mut *mut u8,
            out_len: *mut usize,
            out_err: *mut *mut c_char,
        ) -> i32;
        #[cfg(bondsmith_ios_static_etkdg)]
        fn chem_bridge_embed_conformers_json(
            smiles: *const c_char,
            max_confs: c_int,
            random_seed: c_int,
            use_mmff94s: c_int,
            out_json: *mut *mut c_char,
            out_err: *mut *mut c_char,
        ) -> i32;
        fn chem_bridge_free_string(ptr: *mut c_char);
        fn chem_bridge_free_buffer(ptr: *mut u8);
    }

    #[cfg(all(not(bondsmith_ios_static_rdkit), not(target_arch = "wasm32")))]
    const UNAVAILABLE_MSG: &str = "ChemRdkit.xcframework not linked in this iOS build";
    #[cfg(all(not(bondsmith_ios_static_rdkit), target_arch = "wasm32"))]
    const UNAVAILABLE_MSG: &str = "RDKit is not included in the browser version";

    /// Platform archive name on iOS (`libchem_rdkit.a` inside `ChemRdkit.xcframework`).
    pub fn library_file_name() -> String {
        "libchem_rdkit.a".to_owned()
    }

    /// iOS uses static linking (`ChemRdkit.xcframework`) rather than runtime dynamic discovery.
    pub fn candidate_paths() -> Vec<PathBuf> {
        Vec::new()
    }

    /// Statically linked `libchem_rdkit` bridge on iOS.
    pub struct RdkitBridge {
        path: PathBuf,
        rdkit_version: String,
        abi_version: u32,
    }

    impl std::fmt::Debug for RdkitBridge {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.debug_struct("RdkitBridge")
                .field("path", &self.path)
                .field("rdkit_version", &self.rdkit_version)
                .field("abi_version", &self.abi_version)
                .field("has_etkdg_conformers", &self.has_etkdg_conformers())
                .finish_non_exhaustive()
        }
    }

    impl RdkitBridge {
        /// Initializes the statically linked iOS bridge and verifies its ABI revision.
        pub fn discover() -> Result<Self, BridgeError> {
            Self::load("static://libchem_rdkit.a")
        }

        /// Initializes the statically linked iOS bridge (ignoring dynamic paths) and verifies its
        /// ABI revision.
        pub fn load(path: impl AsRef<Path>) -> Result<Self, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                // SAFETY: no arguments, returns a plain integer.
                let abi_version = unsafe { chem_bridge_abi_version() };
                if abi_version != EXPECTED_ABI_VERSION {
                    return Err(BridgeError::AbiMismatch {
                        expected: EXPECTED_ABI_VERSION,
                        found: abi_version,
                    });
                }
                // SAFETY: returns a static NUL-terminated string owned by the library.
                let rdkit_version = unsafe { CStr::from_ptr(chem_bridge_rdkit_version()) }
                    .to_string_lossy()
                    .into_owned();
                let resolved_path = if path.as_ref().as_os_str().is_empty() {
                    PathBuf::from("static://libchem_rdkit.a")
                } else {
                    path.as_ref().to_path_buf()
                };
                Ok(Self {
                    path: resolved_path,
                    rdkit_version,
                    abi_version,
                })
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                let _ = path;
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }

        /// Logical path of the static library.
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

        /// Whether the statically linked library exposes `chem_bridge_embed_conformers_json`.
        pub fn has_etkdg_conformers(&self) -> bool {
            cfg!(bondsmith_ios_static_etkdg)
        }

        /// SMILES -> RDKit ETKDGv3 multi-conformer ensemble + MMFF94s/UFF optimization as JSON.
        ///
        /// Calls the statically linked `chem_bridge_embed_conformers_json` symbol when present
        /// in `ChemRdkit.xcframework` (`bondsmith_ios_static_etkdg`), or returns `Ok(None)` on
        /// older static archives / WASM builds so callers fall back cleanly.
        pub fn embed_conformers_etkdg(
            &self,
            smiles: &str,
            max_confs: usize,
            seed: u32,
            use_mmff94s: bool,
        ) -> Result<Option<String>, BridgeError> {
            if max_confs == 0 {
                return Err(BridgeError::InvalidInput(
                    "max_confs must be at least 1".into(),
                ));
            }
            #[cfg(bondsmith_ios_static_etkdg)]
            {
                let c = CString::new(smiles).map_err(|_| {
                    BridgeError::InvalidInput("input contains an interior NUL byte".into())
                })?;
                let max_c = c_int::try_from(max_confs).unwrap_or(c_int::MAX);
                let seed_c = super::normalize_etkdg_seed(seed);
                let mmff94s_c = c_int::from(use_mmff94s);
                let mut out: *mut c_char = std::ptr::null_mut();
                let mut err: *mut c_char = std::ptr::null_mut();
                // SAFETY: `c` is a valid NUL-terminated C string for the duration of the call,
                // and both `out` and `err` point to writable local pointers.
                let status = unsafe {
                    chem_bridge_embed_conformers_json(
                        c.as_ptr(),
                        max_c,
                        seed_c,
                        mmff94s_c,
                        &mut out,
                        &mut err,
                    )
                };
                Ok(Some(Self::finish(status, out, err)?))
            }
            #[cfg(not(bondsmith_ios_static_etkdg))]
            {
                let _ = (smiles, seed, use_mmff94s);
                Ok(None)
            }
        }

        #[cfg(bondsmith_ios_static_rdkit)]
        fn take_string(p: *mut c_char) -> Option<String> {
            if p.is_null() {
                return None;
            }
            // SAFETY: `p` is a NUL-terminated string allocated by libchem_rdkit and freed once.
            let s = unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned();
            unsafe { chem_bridge_free_string(p) };
            Some(s)
        }

        #[cfg(bondsmith_ios_static_rdkit)]
        fn finish(
            status: i32,
            out: *mut c_char,
            err: *mut c_char,
        ) -> Result<String, BridgeError> {
            let out = Self::take_string(out);
            let err = Self::take_string(err);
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

        #[cfg(bondsmith_ios_static_rdkit)]
        fn call_json(f: JsonFn, input: &str) -> Result<String, BridgeError> {
            let c = CString::new(input).map_err(|_| {
                BridgeError::InvalidInput("input contains an interior NUL byte".into())
            })?;
            let mut out: *mut c_char = std::ptr::null_mut();
            let mut err: *mut c_char = std::ptr::null_mut();
            // SAFETY: `c` is a valid NUL-terminated string and out-pointers point at locals.
            let status = unsafe { f(c.as_ptr(), &mut out, &mut err) };
            Self::finish(status, out, err)
        }

        /// Component versions compiled into the library (RDKit, CoordGen, maeparser, InChI, Boost).
        pub fn build_info(&self) -> Result<serde_json::Value, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                let mut out: *mut c_char = std::ptr::null_mut();
                let mut err: *mut c_char = std::ptr::null_mut();
                // SAFETY: both out-pointers point at writable locals.
                let status = unsafe { chem_bridge_build_info_json(&mut out, &mut err) };
                Ok(serde_json::from_str(&Self::finish(status, out, err)?)?)
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }

        /// Raw JSON for [`Self::from_smiles`].
        pub fn from_smiles_json(&self, smiles: &str) -> Result<String, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                Self::call_json(chem_bridge_from_smiles_json, smiles)
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                let _ = smiles;
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }

        /// SMILES -> CoordGen 2D + CIP + wedges + canonical SMILES + InChI/InChIKey.
        pub fn from_smiles(&self, smiles: &str) -> Result<Molecule2D, BridgeError> {
            Ok(serde_json::from_str(&self.from_smiles_json(smiles)?)?)
        }

        /// V2000/V3000 molblock -> CoordGen 2D clean-up (atom order preserved).
        pub fn clean_2d_molblock(&self, molblock: &str) -> Result<Molecule2D, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                Ok(serde_json::from_str(&Self::call_json(
                    chem_bridge_clean_2d_molblock,
                    molblock,
                )?)?)
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                let _ = molblock;
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }

        /// V2000/V3000 molblock -> identifiers and CIP labels, keeping the input geometry.
        pub fn properties_from_molblock(&self, molblock: &str) -> Result<Molecule2D, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                Ok(serde_json::from_str(&Self::call_json(
                    chem_bridge_mol_properties_from_molblock,
                    molblock,
                )?)?)
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                let _ = molblock;
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }

        /// SMILES -> CoordGen coordinates only (`[x, y]` per atom, SMILES atom order).
        pub fn smiles_coords(&self, smiles: &str) -> Result<Vec<[f32; 2]>, BridgeError> {
            #[cfg(bondsmith_ios_static_rdkit)]
            {
                let c = CString::new(smiles).map_err(|_| {
                    BridgeError::InvalidInput("input contains an interior NUL byte".into())
                })?;
                let mut buf: *mut u8 = std::ptr::null_mut();
                let mut len: usize = 0;
                let mut err: *mut c_char = std::ptr::null_mut();
                // SAFETY: valid C string and writable out-pointers.
                let status =
                    unsafe { chem_bridge_smiles_coords_f32(c.as_ptr(), &mut buf, &mut len, &mut err) };
                let err = Self::take_string(err);
                if status != 0 {
                    if !buf.is_null() {
                        // SAFETY: library-allocated buffer, freed once by the library.
                        unsafe { chem_bridge_free_buffer(buf) };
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
                        .as_chunks::<8>()
                        .0
                        .iter()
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
                    unsafe { chem_bridge_free_buffer(buf) };
                }
                Ok(coords)
            }
            #[cfg(not(bondsmith_ios_static_rdkit))]
            {
                let _ = smiles;
                Err(BridgeError::Unavailable(UNAVAILABLE_MSG.to_owned()))
            }
        }
    }
}

#[cfg(not(any(target_os = "ios", target_arch = "wasm32")))]
pub use desktop::{RdkitBridge, candidate_paths, library_file_name};

#[cfg(any(target_os = "ios", target_arch = "wasm32"))]
pub use ios::{RdkitBridge, candidate_paths, library_file_name};

// `RdkitBridge` is Send + Sync automatically (Library/static symbols, fn pointers, owned strings).
// That is sound because chem_bridge.h documents every entry point as safe to call concurrently
// (CoordGen, InChI, CIP labeling, and 3D conformer embedding/dedup are serialized inside the library).
