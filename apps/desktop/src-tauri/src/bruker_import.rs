//! Smart Bruker 1D import resolver: accepts whatever a chemist drops or picks in Finder.
//!
//! - an experiment folder (`acqus` + `fid`, or `acqus` + `pdata/1/1r`)
//! - a file inside it (`fid`, `acqus`, `pdata/1/1r`, `pdata/1/procs`, ...)
//! - `pdata/` or `pdata/<n>/`
//! - a parent sample folder holding several expnos (depth <= 6), `1H` experiments listed first
//! - a `.zip` of any of the above (zip-slip-safe, entry-capped, streaming size-capped extraction)

use std::fs;
use std::io::Read;
use std::path::{Component, Path, PathBuf};

use serde::Serialize;
use spectra_io::{path_exists, path_is_dir, path_is_file};

const MAX_DEPTH: usize = 6;
const MAX_ZIP_BYTES: u64 = 1 << 30;
const MAX_ZIP_ENTRIES: usize = 4_096;

#[derive(Debug, Clone, Serialize)]
pub struct BrukerExperimentDto {
    pub id: String,
    pub label: String,
    pub path: String,
    pub nucleus: String,
}

#[derive(Debug, Clone)]
pub struct ResolvedBrukerImport {
    pub effective_root: PathBuf,
    pub experiments: Vec<PathBuf>,
    pub temp_dir: Option<PathBuf>,
}

/// Finds a child file matching `target` (exact match fast-path, then case-insensitive fallback
/// for uppercase `FID`/`ACQUS`/`PROCS`/`1R` on case-sensitive Linux/APFS/SMB volumes).
fn find_child_ci(dir: &Path, target: &str) -> Option<PathBuf> {
    let exact = dir.join(target);
    if path_exists(&exact) {
        return Some(exact);
    }
    let rd = fs::read_dir(dir).ok()?;
    for entry in rd.filter_map(Result::ok) {
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| n.eq_ignore_ascii_case(target))
        {
            return Some(entry.path());
        }
    }
    None
}

fn has_file_ci(dir: &Path, target: &str) -> bool {
    find_child_ci(dir, target).is_some_and(|p| path_is_file(&p))
}

fn has_processed_1r(dir: &Path) -> bool {
    let Some(pdata) = find_child_ci(dir, "pdata").filter(|p| path_is_dir(p)) else {
        return false;
    };
    if let Some(p1) = find_child_ci(&pdata, "1").filter(|p| path_is_dir(p))
        && has_file_ci(&p1, "1r")
        && has_file_ci(&p1, "procs")
    {
        return true;
    }
    let Ok(rd) = fs::read_dir(&pdata) else {
        return false;
    };
    rd.filter_map(Result::ok).any(|e| {
        let p = e.path();
        path_is_dir(&p) && has_file_ci(&p, "1r") && has_file_ci(&p, "procs")
    })
}

#[must_use]
pub fn is_experiment_dir(p: &Path) -> bool {
    has_file_ci(p, "acqus") && (has_file_ci(p, "fid") || has_processed_1r(p))
}

/// `NUC1` from `acqus` (`<1H>` -> `1H`), without reading the FID.
#[must_use]
pub fn read_nucleus(exp: &Path) -> String {
    find_child_ci(exp, "acqus")
        .and_then(|p| fs::read_to_string(p).ok())
        .and_then(|t| {
            t.lines()
                .find(|l| l.starts_with("##$NUC1="))
                .map(|l| {
                    l["##$NUC1=".len()..]
                        .trim()
                        .trim_matches(|c| c == '<' || c == '>')
                        .to_owned()
                })
        })
        .unwrap_or_else(|| "?".into())
}

fn climb_to_experiment(start: &Path) -> Option<PathBuf> {
    let mut cur = Some(start);
    for _ in 0..4 {
        let p = cur?;
        if path_is_dir(p) && is_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    None
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum NatPart {
    Text(String),
    Num(u64),
}

/// Splits a path into natural-sort segments so expnos `2, 10, 100` sort in numeric order.
fn natural_path_key(path: &Path) -> Vec<Vec<NatPart>> {
    path.components()
        .map(|comp| {
            let s = comp.as_os_str().to_string_lossy();
            let mut parts = Vec::new();
            let mut chars = s.chars().peekable();
            while let Some(&c) = chars.peek() {
                if c.is_ascii_digit() {
                    let mut num = String::new();
                    while let Some(&d) = chars.peek() {
                        if d.is_ascii_digit() {
                            num.push(d);
                            chars.next();
                        } else {
                            break;
                        }
                    }
                    if let Ok(v) = num.parse::<u64>() {
                        parts.push(NatPart::Num(v));
                    } else {
                        parts.push(NatPart::Text(num));
                    }
                } else {
                    let mut txt = String::new();
                    while let Some(&ch) = chars.peek() {
                        if !ch.is_ascii_digit() {
                            txt.push(ch.to_ascii_lowercase());
                            chars.next();
                        } else {
                            break;
                        }
                    }
                    parts.push(NatPart::Text(txt));
                }
            }
            parts
        })
        .collect()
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
            path_is_dir(p)
                && p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| !n.starts_with('.') && n != "pdata" && n != "__MACOSX")
        })
        .collect();
    children.sort_by_key(|p| natural_path_key(p));
    for c in children {
        discover(&c, depth + 1, out);
    }
}

/// Extracts a `.zip` with zip-slip protection (`enclosed_name`), symlink/macOS-metadata filtering,
/// an entry-count limit (4,096), and streaming byte-counted decompression capped at 1 GiB.
/// Cleans up the destination temp directory automatically on any error.
pub fn extract_zip(zip_path: &Path) -> Result<PathBuf, String> {
    let file =
        fs::File::open(zip_path).map_err(|e| format!("cannot open {}: {e}", zip_path.display()))?;
    let mut archive =
        zip::ZipArchive::new(file).map_err(|e| format!("not a readable .zip archive: {e}"))?;
    if archive.len() > MAX_ZIP_ENTRIES {
        return Err(format!(
            "zip archive contains {} entries (limit is {MAX_ZIP_ENTRIES})",
            archive.len()
        ));
    }
    let dest = std::env::temp_dir().join(format!("bondsmith-bruker-{}", uuid::Uuid::now_v7()));
    let mut dir_builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt as _;
        dir_builder.mode(0o700);
    }
    dir_builder
        .create(&dest)
        .map_err(|e| format!("temp dir: {e}"))?;

    let result = (|| -> Result<(), String> {
        let mut total: u64 = 0;
        for i in 0..archive.len() {
            let entry = archive
                .by_index(i)
                .map_err(|e| format!("zip entry {i}: {e}"))?;
            if entry.is_symlink() {
                continue;
            }
            let Some(rel) = entry.enclosed_name() else {
                continue; // zip-slip / absolute path: skipped
            };
            if rel.components().any(|c| {
                matches!(c, Component::Normal(name) if name == "__MACOSX" || name.to_string_lossy().starts_with("._"))
            }) {
                continue;
            }
            let out = dest.join(&rel);
            if entry.is_dir() {
                fs::create_dir_all(&out).map_err(|e| format!("{e}"))?;
                continue;
            }
            if let Some(parent) = out.parent() {
                fs::create_dir_all(parent).map_err(|e| format!("{e}"))?;
            }
            let remaining = MAX_ZIP_BYTES.saturating_sub(total);
            let mut out_file =
                fs::File::create(&out).map_err(|e| format!("write {}: {e}", out.display()))?;
            let copied = std::io::copy(&mut entry.take(remaining.saturating_add(1)), &mut out_file)
                .map_err(|e| format!("extract {}: {e}", out.display()))?;
            total = total.saturating_add(copied);
            if total > MAX_ZIP_BYTES {
                return Err("zip archive exceeds the 1 GiB import limit".into());
            }
        }
        Ok(())
    })();

    if let Err(err) = result {
        let _ = fs::remove_dir_all(&dest);
        return Err(err);
    }
    Ok(dest)
}

fn dir_contains_hint(root: &Path, name: &str, depth: usize) -> bool {
    if has_file_ci(root, name) {
        return true;
    }
    if depth == 0 {
        return false;
    }
    let Ok(rd) = fs::read_dir(root) else {
        return false;
    };
    for entry in rd.filter_map(Result::ok).take(32) {
        let p = entry.path();
        if path_is_dir(&p)
            && p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| !n.starts_with('.') && n != "__MACOSX")
            && dir_contains_hint(&p, name, depth - 1)
        {
            return true;
        }
    }
    false
}

fn unsupported(original: &Path, inspected: &Path) -> String {
    let ext = original
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    let fname = original
        .file_name()
        .and_then(|n| n.to_str())
        .map(str::to_ascii_lowercase);

    if matches!(ext.as_deref(), Some("jdf")) {
        return format!(
            "`{}` is a JEOL (.jdf) spectrum. JEOL binary import is not supported yet; export as JCAMP-DX (.jdx) or CSV, or drop a Bruker 1D / Varian .fid folder or .zip archive.",
            original.display()
        );
    }
    if matches!(ext.as_deref(), Some("jdx" | "dx" | "jcamp")) {
        return format!(
            "`{}` is a JCAMP-DX file, not a Bruker 1D folder. Use Open 1D Spectrum (or drag-and-drop it onto the Spectra pane) to load JCAMP-DX spectra.",
            original.display()
        );
    }
    if ext
        .as_deref()
        .is_some_and(|e| e.len() == 5 && e.starts_with('m') && e.ends_with("nova"))
    {
        return format!(
            "`{}` is a proprietary third-party NMR workspace file, which cannot be imported directly. Export as JCAMP-DX (.jdx) / CSV, or drop the raw Bruker 1D or Varian .fid folder (or a .zip of it) instead.",
            original.display()
        );
    }
    let check_dir = if path_is_dir(inspected) {
        Some(inspected)
    } else {
        inspected.parent()
    };
    if matches!(fname.as_deref(), Some("procpar"))
        || matches!(ext.as_deref(), Some("fid"))
        || check_dir.is_some_and(|d| dir_contains_hint(d, "procpar", 2))
    {
        return format!(
            "`{}` is a Varian / Agilent NMR dataset (procpar), not a Bruker 1D folder. Use Open 1D Spectrum (or drag-and-drop the .fid folder or .zip) to load Varian/Agilent datasets.",
            original.display()
        );
    }
    if matches!(fname.as_deref(), Some("ser" | "acqu2s" | "acqu2"))
        || check_dir
            .is_some_and(|d| dir_contains_hint(d, "ser", 2) || dir_contains_hint(d, "acqu2s", 2))
    {
        return format!(
            "`{}` looks like a Bruker 2D NMR dataset (ser / acqu2s). 2D NMR import is not supported yet; BondSmith imports 1D spectra from Bruker, Varian/Agilent (.fid), JCAMP-DX (.jdx), and CSV/TSV.",
            original.display()
        );
    }
    format!(
        "No Bruker 1D experiment found in `{}`. BondSmith imports 1D spectra from Bruker folders \
         (fid + acqus, or pdata/1/1r), Varian/Agilent (.fid), JCAMP-DX (.jdx/.dx), CSV/TSV, or .zip archives.",
        original.display()
    )
}

/// Resolves any dropped / picked path into `(effective_root, experiments, temp_dir)` (`1H` first,
/// natural numeric expno sort). On error, any extracted temp dir is removed automatically.
pub fn resolve_bruker_1d_experiments(path: &Path) -> Result<ResolvedBrukerImport, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let (root, temp_dir) = if is_zip {
        let dir = extract_zip(path)?;
        (dir.clone(), Some(dir))
    } else if path_is_file(path) {
        let exp = climb_to_experiment(path.parent().unwrap_or(path))
            .ok_or_else(|| unsupported(path, path))?;
        let effective_root = exp.parent().unwrap_or(&exp).to_path_buf();
        return Ok(ResolvedBrukerImport {
            effective_root,
            experiments: vec![exp],
            temp_dir: None,
        });
    } else {
        (path.to_path_buf(), None)
    };

    if let Some(exp) = climb_to_experiment(&root) {
        return Ok(ResolvedBrukerImport {
            effective_root: root,
            experiments: vec![exp],
            temp_dir,
        });
    }
    let mut found = Vec::new();
    discover(&root, 0, &mut found);
    if found.is_empty() {
        let msg = unsupported(path, &root);
        if let Some(td) = temp_dir {
            let _ = fs::remove_dir_all(td);
        }
        return Err(msg);
    }
    found.sort_by_key(|p| {
        let nuc = read_nucleus(p);
        (u8::from(nuc != "1H"), natural_path_key(p))
    });
    Ok(ResolvedBrukerImport {
        effective_root: root,
        experiments: found,
        temp_dir,
    })
}

/// Sidebar entries for discovered experiments (relative ids under the effective root).
#[must_use]
pub fn describe_experiments(effective_root: &Path, exps: &[PathBuf]) -> Vec<BrukerExperimentDto> {
    let base = if path_is_file(effective_root) {
        effective_root.parent().unwrap_or(effective_root)
    } else {
        effective_root
    };
    exps.iter()
        .map(|p| {
            let rel = p
                .strip_prefix(base)
                .ok()
                .map(|r| r.to_string_lossy().replace('\\', "/"))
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r2_p2_13_has_processed_1r_requires_both_procs_and_1r() {
        let dir = std::env::temp_dir().join(format!(
            "bondsmith-bruker-import-test-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        let p1 = dir.join("pdata").join("1");
        fs::create_dir_all(&p1).expect("create pdata/1");
        fs::write(dir.join("acqus"), "##$NUC1= <1H>\n").expect("write acqus");
        fs::write(p1.join("1r"), [0u8; 16]).expect("write 1r");

        assert!(
            !is_experiment_dir(&dir),
            "pdata/1/1r without procs must not be accepted as a Bruker experiment"
        );

        fs::write(p1.join("procs"), "##$SI= 4\n").expect("write procs");
        assert!(
            is_experiment_dir(&dir),
            "pdata/1 with both procs and 1r must be accepted"
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
