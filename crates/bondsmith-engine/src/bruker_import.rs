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
    if path_exists(&exact) && !is_symlink_path(&exact) {
        return Some(exact);
    }
    let rd = fs::read_dir(dir).ok()?;
    for entry in rd.filter_map(Result::ok) {
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| n.eq_ignore_ascii_case(target))
        {
            let p = entry.path();
            if !is_symlink_path(&p) {
                return Some(p);
            }
        }
    }
    None
}

fn has_file_ci(dir: &Path, target: &str) -> bool {
    find_child_ci(dir, target).is_some_and(|p| !is_symlink_path(&p) && path_is_file(&p))
}

fn has_processed_1r(dir: &Path) -> bool {
    let Some(pdata) =
        find_child_ci(dir, "pdata").filter(|p| !is_symlink_path(p) && path_is_dir(p))
    else {
        return false;
    };
    if let Some(p1) =
        find_child_ci(&pdata, "1").filter(|p| !is_symlink_path(p) && path_is_dir(p))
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
        !is_symlink_path(&p) && path_is_dir(&p) && has_file_ci(&p, "1r") && has_file_ci(&p, "procs")
    })
}

#[must_use]
pub fn is_experiment_dir(p: &Path) -> bool {
    has_file_ci(p, "acqus") && (has_file_ci(p, "fid") || has_processed_1r(p))
}

fn open_regular_file_nofollow(path: &Path) -> Result<fs::File, String> {
    let mut opts = fs::OpenOptions::new();
    opts.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = opts
        .open(path)
        .map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let meta = file
        .metadata()
        .map_err(|e| format!("cannot stat {}: {e}", path.display()))?;
    if !meta.is_file() {
        return Err(format!("`{}` is not a regular file", path.display()));
    }
    Ok(file)
}

/// `NUC1` from `acqus` (`<1H>` -> `1H`), without reading the FID (bounded, nofollow).
#[must_use]
pub fn read_nucleus(exp: &Path) -> String {
    const MAX_ACQUS_PROBE_BYTES: u64 = 1024 * 1024;
    find_child_ci(exp, "acqus")
        .and_then(|p| open_regular_file_nofollow(&p).ok())
        .and_then(|file| {
            let mut buf = Vec::new();
            file.take(MAX_ACQUS_PROBE_BYTES + 1)
                .read_to_end(&mut buf)
                .ok()?;
            if buf.len() as u64 > MAX_ACQUS_PROBE_BYTES {
                return None;
            }
            String::from_utf8(buf).ok()
        })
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

fn is_symlink_path(p: &Path) -> bool {
    fs::symlink_metadata(p)
        .map(|m| m.file_type().is_symlink())
        .unwrap_or(true)
}

fn climb_to_experiment(start: &Path, canon_confinement: Option<&Path>) -> Option<PathBuf> {
    let mut cur = Some(start);
    for _ in 0..4 {
        let p = cur?;
        if let Some(conf_root) = canon_confinement {
            let Ok(canon_p) = fs::canonicalize(p) else {
                return None;
            };
            if !canon_p.starts_with(conf_root) {
                return None;
            }
        }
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
    if depth > 0 && is_symlink_path(root) {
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
            !is_symlink_path(p)
                && path_is_dir(p)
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
    let file = open_regular_file_nofollow(zip_path)?;
    let mut archive =
        zip::ZipArchive::new(file).map_err(|e| format!("not a readable .zip archive: {e}"))?;
    if archive.len() > MAX_ZIP_ENTRIES {
        return Err(format!(
            "zip archive contains {} entries (limit is {MAX_ZIP_ENTRIES})",
            archive.len()
        ));
    }
    let dest = std::env::temp_dir().join(format!("bondsmith-bruker-{}", uuid::Uuid::now_v7()));
    #[allow(unused_mut)]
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
        if !is_symlink_path(&p)
            && path_is_dir(&p)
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
    resolve_bruker_1d_experiments_confined(path, None)
}

/// Like [`resolve_bruker_1d_experiments`], but when `confinement_root` is `Some(root)`, bounds
/// both input resolution and parent-directory climbing strictly inside `root` (and never follows
/// child symlinks inside discovered folders).
pub fn resolve_bruker_1d_experiments_confined(
    path: &Path,
    confinement_root: Option<&Path>,
) -> Result<ResolvedBrukerImport, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let canon_confinement = match confinement_root {
        Some(root) => {
            let canon_root = fs::canonicalize(root)
                .map_err(|e| format!("invalid confinement root `{}`: {e}", root.display()))?;
            let canon_input = fs::canonicalize(path)
                .map_err(|e| format!("cannot resolve `{}`: {e}", path.display()))?;
            if !canon_input.starts_with(&canon_root) {
                return Err(format!(
                    "`{}` escapes confinement root `{}`",
                    path.display(),
                    root.display()
                ));
            }
            Some(canon_root)
        }
        None => None,
    };
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let (root, temp_dir) = if is_zip {
        let dir = extract_zip(path)?;
        (dir.clone(), Some(dir))
    } else if path_is_file(path) {
        let exp = climb_to_experiment(path.parent().unwrap_or(path), canon_confinement.as_deref())
            .ok_or_else(|| unsupported(path, path))?;
        let effective_root = match exp.parent() {
            Some(parent)
                if canon_confinement.as_deref().is_none_or(|conf| {
                    fs::canonicalize(parent)
                        .map(|cp| cp.starts_with(conf))
                        .unwrap_or(false)
                }) =>
            {
                parent.to_path_buf()
            }
            _ => exp.clone(),
        };
        return Ok(ResolvedBrukerImport {
            effective_root,
            experiments: vec![exp],
            temp_dir: None,
        });
    } else {
        (path.to_path_buf(), None)
    };

    let direct_exp = if temp_dir.is_some() {
        is_experiment_dir(&root).then(|| root.clone())
    } else {
        climb_to_experiment(&root, canon_confinement.as_deref())
    };
    if let Some(exp) = direct_exp {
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

    #[test]
    fn w4_red15_p1_9_zip_never_climbs_out_of_extracted_temp_dir() {
        use std::io::Write as _;

        let scratch = std::env::temp_dir().join(format!(
            "bondsmith-bruker-zip-noclimb-{}",
            uuid::Uuid::now_v7().simple()
        ));
        fs::create_dir_all(&scratch).unwrap();

        // Build a ZIP with a nested Bruker experiment (`dataset/10/{acqus,fid}`) NOT at ZIP root.
        let zip_path = scratch.join("nested_bruker.zip");
        {
            let f = fs::File::create(&zip_path).unwrap();
            let mut w = zip::ZipWriter::new(f);
            let opts = zip::write::SimpleFileOptions::default();
            w.start_file("dataset/10/acqus", opts).unwrap();
            w.write_all(b"##$NUC1= <1H>\n").unwrap();
            w.start_file("dataset/10/fid", opts).unwrap();
            w.write_all(&[0u8; 32]).unwrap();
            w.finish().unwrap();
        }

        let resolved =
            resolve_bruker_1d_experiments(&zip_path).expect("resolve nested Bruker ZIP");
        let td = resolved
            .temp_dir
            .as_ref()
            .expect("ZIP import creates temp_dir");
        assert_eq!(resolved.experiments.len(), 1);
        assert!(
            resolved.experiments[0].starts_with(td),
            "resolved experiment {} must stay strictly inside extracted temp_dir {}",
            resolved.experiments[0].display(),
            td.display()
        );
        let _ = fs::remove_dir_all(td);

        // An empty/non-Bruker ZIP must return Err and never climb to parent/TMPDIR.
        let empty_zip = scratch.join("not_bruker.zip");
        {
            let f = fs::File::create(&empty_zip).unwrap();
            let mut w = zip::ZipWriter::new(f);
            let opts = zip::write::SimpleFileOptions::default();
            w.start_file("readme.txt", opts).unwrap();
            w.write_all(b"hello").unwrap();
            w.finish().unwrap();
        }
        assert!(resolve_bruker_1d_experiments(&empty_zip).is_err());

        let _ = fs::remove_dir_all(&scratch);
    }

    #[test]
    fn w5_vfy08_p1_1_discover_skips_child_symlinks_and_confined_climb_never_escapes() {
        let scratch = std::env::temp_dir().join(format!(
            "bondsmith-bruker-vfy08-{}",
            uuid::Uuid::now_v7().simple()
        ));
        fs::create_dir_all(&scratch).unwrap();

        let write_exp = |dir: &Path, nuc: &str| {
            fs::create_dir_all(dir).unwrap();
            fs::write(dir.join("acqus"), format!("##$NUC1= <{nuc}>\n")).unwrap();
            fs::write(dir.join("fid"), [0u8; 32]).unwrap();
        };

        // 1. Child symlink inside a Bruker sample folder (`sample/10 -> /outside/secret_nmr`)
        //    must NEVER be traversed or returned by `discover`.
        #[cfg(unix)]
        {
            use std::os::unix::fs::symlink;

            let outside_secret = scratch.join("outside_secret_nmr");
            write_exp(&outside_secret, "1H");

            let sample_dir = scratch.join("sample_with_symlink");
            fs::create_dir_all(&sample_dir).unwrap();
            symlink(&outside_secret, sample_dir.join("10")).expect("create child symlink 10");
            write_exp(&sample_dir.join("20"), "13C");

            let resolved =
                resolve_bruker_1d_experiments(&sample_dir).expect("resolve real child 20");
            assert_eq!(
                resolved.experiments,
                vec![sample_dir.join("20")],
                "child symlink `10 -> outside_secret_nmr` must be skipped"
            );

            // Folder containing ONLY a child symlink must fail rather than traverse outside.
            let only_symlink_dir = scratch.join("only_symlink_sample");
            fs::create_dir_all(&only_symlink_dir).unwrap();
            symlink(&outside_secret, only_symlink_dir.join("10")).unwrap();
            assert!(
                resolve_bruker_1d_experiments(&only_symlink_dir).is_err(),
                "folder containing only symlinked experiment must not succeed"
            );

            // Direct input symlink escaping confinement_root must be rejected.
            let conf_root = scratch.join("confined_sym_root");
            fs::create_dir_all(&conf_root).unwrap();
            let escape_link = conf_root.join("escape_exp");
            symlink(&outside_secret, &escape_link).unwrap();
            assert!(
                resolve_bruker_1d_experiments_confined(&escape_link, Some(&conf_root)).is_err(),
                "input symlink pointing outside confinement_root must be rejected"
            );
        }

        // 2. Confined parent climb must NEVER climb above `confinement_root` into a parent
        //    directory that happens to be a Bruker experiment.
        let parent_exp = scratch.join("outer_parent_exp");
        write_exp(&parent_exp, "1H");
        let confined_root = parent_exp.join("allowed_sandbox");
        let nested_sub = confined_root.join("sub");
        fs::create_dir_all(&nested_sub).unwrap();
        let nested_file = nested_sub.join("notes.txt");
        fs::write(&nested_file, b"not a bruker experiment").unwrap();

        // Unconfined call climbs up to `parent_exp` (backwards-compatible behavior).
        let unconfined =
            resolve_bruker_1d_experiments(&nested_file).expect("unconfined climb finds parent");
        assert_eq!(unconfined.experiments, vec![parent_exp.clone()]);

        // Confined calls (directory and file) must NOT climb out of `confined_root`.
        assert!(
            resolve_bruker_1d_experiments_confined(&nested_sub, Some(&confined_root)).is_err(),
            "confined dir climb must never escape confinement_root"
        );
        assert!(
            resolve_bruker_1d_experiments_confined(&nested_file, Some(&confined_root)).is_err(),
            "confined file climb must never escape confinement_root"
        );

        // An experiment strictly INSIDE `confined_root` resolves cleanly.
        let inner_exp = confined_root.join("exp_inside");
        write_exp(&inner_exp, "1H");
        let ok_inner =
            resolve_bruker_1d_experiments_confined(&inner_exp.join("fid"), Some(&confined_root))
                .expect("experiment inside confinement_root resolves");
        assert_eq!(ok_inner.experiments, vec![inner_exp.clone()]);
        assert!(
            fs::canonicalize(&ok_inner.effective_root)
                .unwrap()
                .starts_with(fs::canonicalize(&confined_root).unwrap())
        );

        // An experiment AT `confined_root` keeps `effective_root` inside `confined_root`.
        let direct_confined = scratch.join("direct_confined_exp");
        write_exp(&direct_confined, "1H");
        let ok_direct = resolve_bruker_1d_experiments_confined(
            &direct_confined.join("fid"),
            Some(&direct_confined),
        )
        .expect("experiment at confinement_root resolves");
        assert_eq!(ok_direct.experiments, vec![direct_confined.clone()]);
        assert_eq!(ok_direct.effective_root, direct_confined);

        let _ = fs::remove_dir_all(&scratch);
    }
}
