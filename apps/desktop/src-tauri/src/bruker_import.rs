//! Smart Bruker 1D import resolver: accepts whatever a chemist drops or picks in Finder.
//!
//! - an experiment folder (`acqus` + `fid`, or `acqus` + `pdata/1/1r`)
//! - a file inside it (`fid`, `acqus`, `ser`, `pdata/1/1r`, `pdata/1/procs`, ...)
//! - `pdata/` or `pdata/<n>/`
//! - a parent sample folder holding several expnos (depth <= 4), `1H` experiments listed first
//! - a `.zip` of any of the above (zip-slip-safe, size-capped extraction to a temp folder)

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use serde::Serialize;

const MAX_DEPTH: usize = 4;
const MAX_ZIP_BYTES: u64 = 1 << 30;

#[derive(Debug, Clone, Serialize)]
pub struct BrukerExperimentDto {
    pub id: String,
    pub label: String,
    pub path: String,
    pub nucleus: String,
}

#[must_use]
pub fn is_experiment_dir(p: &Path) -> bool {
    p.join("acqus").is_file() && (p.join("fid").is_file() || p.join("pdata").join("1").join("1r").is_file())
}

/// `NUC1` from `acqus` (`<1H>` -> `1H`), without reading the FID.
#[must_use]
pub fn read_nucleus(exp: &Path) -> String {
    fs::read_to_string(exp.join("acqus"))
        .ok()
        .and_then(|t| {
            t.lines()
                .find(|l| l.starts_with("##$NUC1="))
                .map(|l| l["##$NUC1=".len()..].trim().trim_matches(|c| c == '<' || c == '>').to_owned())
        })
        .unwrap_or_else(|| "?".into())
}

fn climb_to_experiment(start: &Path) -> Option<PathBuf> {
    let mut cur = Some(start);
    for _ in 0..4 {
        let p = cur?;
        if p.is_dir() && is_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    None
}

fn discover(root: &Path, depth: usize, out: &mut Vec<PathBuf>) {
    if depth > MAX_DEPTH || out.len() > 256 {
        return;
    }
    if is_experiment_dir(root) {
        out.push(root.to_path_buf());
        return;
    }
    let Ok(rd) = fs::read_dir(root) else {
        return;
    };
    let mut children: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            p.is_dir()
                && p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| !n.starts_with('.') && n != "pdata" && n != "__MACOSX")
        })
        .collect();
    children.sort();
    for c in children {
        discover(&c, depth + 1, out);
    }
}

/// Extracts a `.zip` with zip-slip protection (`enclosed_name`) and a 1 GiB size cap.
pub fn extract_zip(zip_path: &Path) -> Result<PathBuf, String> {
    let file = fs::File::open(zip_path).map_err(|e| format!("cannot open {}: {e}", zip_path.display()))?;
    let mut archive = zip::ZipArchive::new(file).map_err(|e| format!("not a readable .zip archive: {e}"))?;
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let dest = std::env::temp_dir().join(format!("bondsmith-bruker-{}-{stamp}", std::process::id()));
    fs::create_dir_all(&dest).map_err(|e| format!("temp dir: {e}"))?;
    let mut total: u64 = 0;
    for i in 0..archive.len() {
        let mut entry = archive.by_index(i).map_err(|e| format!("zip entry {i}: {e}"))?;
        let Some(rel) = entry.enclosed_name() else {
            continue; // zip-slip / absolute path: skipped
        };
        let out = dest.join(rel);
        if entry.is_dir() {
            fs::create_dir_all(&out).map_err(|e| format!("{e}"))?;
            continue;
        }
        total = total.saturating_add(entry.size());
        if total > MAX_ZIP_BYTES {
            return Err("zip archive exceeds the 1 GiB import limit".into());
        }
        if let Some(parent) = out.parent() {
            fs::create_dir_all(parent).map_err(|e| format!("{e}"))?;
        }
        let mut buf = Vec::with_capacity(usize::try_from(entry.size()).unwrap_or(0));
        entry.read_to_end(&mut buf).map_err(|e| format!("read zip entry: {e}"))?;
        fs::write(&out, buf).map_err(|e| format!("write {}: {e}", out.display()))?;
    }
    Ok(dest)
}

fn unsupported(path: &Path) -> String {
    format!(
        "No Bruker 1D experiment found in `{}`. BondSmith v0.1 imports Bruker 1D folders \
         (fid + acqus, or pdata/1/1r), their parent sample folders, or a .zip of them.",
        path.display()
    )
}

/// Resolves any dropped / picked path into Bruker 1D experiment folders (`1H` first).
pub fn resolve_bruker_1d_experiments(path: &Path) -> Result<Vec<PathBuf>, String> {
    if !path.exists() {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("zip"));
    let root = if is_zip {
        extract_zip(path)?
    } else if path.is_file() {
        return climb_to_experiment(path.parent().unwrap_or(path))
            .map(|p| vec![p])
            .ok_or_else(|| unsupported(path));
    } else {
        path.to_path_buf()
    };

    if let Some(exp) = climb_to_experiment(&root) {
        return Ok(vec![exp]);
    }
    let mut found = Vec::new();
    discover(&root, 0, &mut found);
    if found.is_empty() {
        return Err(unsupported(path));
    }
    found.sort_by_key(|p| {
        let nuc = read_nucleus(p);
        (u8::from(nuc != "1H"), p.clone())
    });
    Ok(found)
}

/// Sidebar entries for discovered experiments (relative ids under the dropped root).
#[must_use]
pub fn describe_experiments(root: &Path, exps: &[PathBuf]) -> Vec<BrukerExperimentDto> {
    let base = if root.is_file() { root.parent().unwrap_or(root) } else { root };
    exps.iter()
        .map(|p| {
            let rel = p
                .strip_prefix(base)
                .ok()
                .map(|r| r.to_string_lossy().into_owned())
                .filter(|r| !r.is_empty())
                .unwrap_or_else(|| {
                    p.file_name()
                        .map(|n| n.to_string_lossy().into_owned())
                        .unwrap_or_default()
                });
            let nucleus = read_nucleus(p);
            BrukerExperimentDto {
                id: rel.clone(),
                label: format!("{rel} · {nucleus}"),
                path: p.to_string_lossy().into_owned(),
                nucleus,
            }
        })
        .collect()
}
