use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rustc-check-cfg=cfg(bondsmith_ios_static_rdkit)");
    println!("cargo:rustc-check-cfg=cfg(bondsmith_ios_static_etkdg)");
    println!("cargo:rerun-if-env-changed=BONDSMITH_RDKIT_XCFRAMEWORK");

    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("ios") {
        return;
    }

    let xcframework_env =
        std::env::var_os("BONDSMITH_RDKIT_XCFRAMEWORK").filter(|v| !v.is_empty());
    let static_feature = std::env::var_os("CARGO_FEATURE_IOS_STATIC_RDKIT").is_some();

    if xcframework_env.is_none() && !static_feature {
        return;
    }

    let base_dir = xcframework_env.map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").unwrap_or_default())
            .join("../../native/rdkit-bridge/build-ios/ChemRdkit.xcframework")
    });

    let target = std::env::var("TARGET").unwrap_or_default();
    let slice_dir = if base_dir.join("libchem_rdkit.a").is_file() {
        base_dir
    } else if target.ends_with("-sim") {
        let primary = base_dir.join("ios-arm64-simulator");
        let fallback = base_dir.join("ios-arm64_x86_64-simulator");
        if primary.join("libchem_rdkit.a").is_file() || primary.is_dir() || !fallback.is_dir() {
            primary
        } else {
            fallback
        }
    } else {
        base_dir.join("ios-arm64")
    };

    println!("cargo:rustc-cfg=bondsmith_ios_static_rdkit");
    println!("cargo:rustc-link-search=native={}", slice_dir.display());
    println!("cargo:rustc-link-lib=static=chem_rdkit");
    println!("cargo:rustc-link-lib=c++");

    let archive = slice_dir.join("libchem_rdkit.a");
    if archive.is_file() {
        println!("cargo:rerun-if-changed={}", archive.display());
        if let Ok(output) = Command::new("nm").args(["-gU"]).arg(&archive).output()
            && output.status.success()
        {
            let stdout = String::from_utf8_lossy(&output.stdout);
            let has_etkdg = stdout.lines().any(|line| {
                let parts: Vec<&str> = line.split_whitespace().collect();
                parts.len() >= 2
                    && parts[parts.len() - 2] == "T"
                    && matches!(
                        parts[parts.len() - 1],
                        "_chem_bridge_embed_conformers_json" | "chem_bridge_embed_conformers_json"
                    )
            });
            if has_etkdg {
                println!("cargo:rustc-cfg=bondsmith_ios_static_etkdg");
            }
        }
    }
}
