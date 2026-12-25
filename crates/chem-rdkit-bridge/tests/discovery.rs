//! Library discovery and load-failure behaviour (no native library required).

use chem_rdkit_bridge::{BridgeError, RdkitBridge, candidate_paths, library_file_name};

#[test]
fn platform_file_name() {
    let name = library_file_name();
    if cfg!(target_os = "macos") {
        assert_eq!(name, "libchem_rdkit.dylib");
    } else if cfg!(windows) {
        assert_eq!(name, "chem_rdkit.dll");
    } else {
        assert_eq!(name, "libchem_rdkit.so");
    }
}

#[test]
fn candidates_cover_bundle_layouts_and_dev_build() {
    let c = candidate_paths();
    let name = library_file_name();
    assert!(
        c.iter()
            .all(|p| p.ends_with(&name) || std::env::var_os("BONDSMITH_RDKIT_LIB").is_some())
    );
    let s: Vec<String> = c
        .iter()
        .map(|p| p.to_string_lossy().replace('\\', "/"))
        .collect();
    // On Windows, canonicalized verbatim `\\?\` paths collapse `..` lexically, so
    // `dir.join("..").join("Frameworks")` resolves to `<parent>/Frameworks/<name>`
    // without a literal `/../` segment; verify both parent and sibling `Frameworks/`.
    assert!(
        s.iter().filter(|p| p.contains("/Frameworks/")).count() >= 2,
        "{s:?}"
    );
    assert!(s.iter().any(|p| p.contains("/lib/")), "{s:?}");
    if cfg!(debug_assertions) {
        assert!(
            s.iter()
                .any(|p| p.contains("native/rdkit-bridge/build/dist/lib")),
            "{s:?}"
        );
    }
}

#[test]
fn loading_a_missing_file_is_a_typed_error() {
    let missing = if cfg!(windows) {
        r"C:\nonexistent\dir\chem_rdkit.dll"
    } else {
        "/nonexistent/dir/libchem_rdkit.so"
    };
    let err = RdkitBridge::load(missing).unwrap_err();
    assert!(matches!(err, BridgeError::Load { .. }), "{err:?}");
}
