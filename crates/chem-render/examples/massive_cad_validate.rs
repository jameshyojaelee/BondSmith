//! Massive public diverse CAD / Layout / Render / `.chem` / `.chemz` / Clipboard validator.
//!
//! Reads `tests/oracle/massive_cache/pubchem_5000.json` (>= 5,000 real PubChem CC0 molecules):
//! - Tier A (ALL molecules): `chem-rdkit-bridge` -> `chem-layout` (ACS 14.4 pt) -> `BSDS` wire round-trip
//!   checking zero panics, median bond length error (< 0.01 pt), bond/label ink overlaps, and latency.
//! - Tier B (Stratified >= 500 diverse molecules across all 5 canonical `styles/*.toml`):
//!   `krilla` PDF 1.4, SVG + `< 30 KB` `preview.svg`, 600-DPI PNG (`pHYs` + zstd `iTXt`),
//!   `.chem/` <-> `.chemz` atomic package round-trip, and isolated macOS `NSPasteboard` clipboard QA.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use chem_clipboard::ClipboardPayload;
#[cfg(target_os = "macos")]
use chem_clipboard::{
    ClipboardReadResult, CopyProfile, UTI_PDF, UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SVG,
    UTI_TIFF_FORBIDDEN,
};
use chem_layout::{
    FontRegistry, LayoutOptions, compile_scene, decode_bsds_binary, encode_bsds_binary,
    median_bond_length_pt, scene_from_molecule_2d,
};
use chem_model::{
    Compound, JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneGraph, Study, convert_chem_dir_to_chemz,
    load_chem_dir, load_chemz, load_styles_dir, save_chem_dir,
};
use chem_rdkit_bridge::RdkitBridge;
use chem_render::{
    DPI_600_PIXELS_PER_METER, extract_scene_from_pdf, extract_scene_from_png,
    extract_scene_from_svg, read_png_phys_dpi, render_bundle, render_preview_svg,
};
use serde::Serialize;
use serde_json::Value;
use uuid::Uuid;

#[derive(Clone, Debug)]
struct CorpusMol {
    cid: String,
    smiles: String,
}

#[derive(Clone, Debug, Serialize)]
struct FailureRecord {
    cid: String,
    smiles: String,
    stage: String,
    detail: String,
}

#[derive(Clone, Debug, Serialize)]
struct OverlapRecord {
    cid: String,
    smiles: String,
    overlaps: usize,
    atoms: usize,
    bonds: usize,
}

#[derive(Clone, Debug)]
struct TierAMolMeta {
    idx: usize,
    cid: String,
    smiles: String,
    atoms: usize,
    stereo_count: usize,
    cyclomatic: usize,
    has_charge_or_frag: bool,
    has_exotic: bool,
    scene: SceneGraph,
}

#[derive(Clone, Debug, Serialize)]
struct LatencyStatsMs {
    p50_ms: f64,
    p95_ms: f64,
    p99_ms: f64,
    max_ms: f64,
    mean_ms: f64,
}

#[derive(Clone, Debug, Serialize)]
struct TierASummary {
    total_corpus: usize,
    rdkit_parsed: usize,
    rdkit_errors: usize,
    panics: usize,
    layout_compiled: usize,
    bond_len_checked: usize,
    bond_len_failures: usize,
    max_bond_len_err_pt: f64,
    zero_overlap_count: usize,
    nonzero_overlap_count: usize,
    max_overlap_count: usize,
    bsds_roundtrip_passed: usize,
    bsds_roundtrip_failed: usize,
    total_wall_s: f64,
    throughput_mol_per_s: f64,
    compile_latency: LatencyStatsMs,
    overlap_examples: Vec<OverlapRecord>,
    failures: Vec<FailureRecord>,
}

#[derive(Clone, Debug, Serialize)]
struct TierBSummary {
    selected_count: usize,
    per_style_counts: BTreeMap<String, usize>,
    pdf_1_4_passed: usize,
    pdf_1_4_failed: usize,
    svg_passed: usize,
    svg_failed: usize,
    preview_svg_passed: usize,
    preview_svg_failed: usize,
    max_preview_svg_bytes: usize,
    png_600dpi_passed: usize,
    png_600dpi_failed: usize,
    package_roundtrip_passed: usize,
    package_roundtrip_failed: usize,
    clipboard_tested: usize,
    clipboard_passed: usize,
    clipboard_failed: usize,
    total_wall_s: f64,
    render_bundle_latency: LatencyStatsMs,
    failures: Vec<FailureRecord>,
}

#[derive(Clone, Debug, Serialize)]
struct MassiveCadReport {
    corpus_path: String,
    tier_a: TierASummary,
    tier_b: TierBSummary,
}

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates/")
        .parent()
        .expect("workspace root")
        .to_path_buf()
}

fn load_corpus(path: &Path) -> Vec<CorpusMol> {
    let text = fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("failed to read corpus `{}`: {e}", path.display()));
    let root: Value = serde_json::from_str(&text)
        .unwrap_or_else(|e| panic!("failed to parse JSON `{}`: {e}", path.display()));

    let arr = if let Some(a) = root.as_array() {
        a.as_slice()
    } else if let Some(a) = root.get("molecules").and_then(Value::as_array) {
        a.as_slice()
    } else if let Some(a) = root.get("entries").and_then(Value::as_array) {
        a.as_slice()
    } else if let Some(a) = root.get("compounds").and_then(Value::as_array) {
        a.as_slice()
    } else {
        panic!("corpus JSON must be an array or object containing `molecules`/`entries`/`compounds`");
    };

    let mut out = Vec::with_capacity(arr.len());
    for (i, item) in arr.iter().enumerate() {
        let cid = item
            .get("cid")
            .or_else(|| item.get("pubchem_cid"))
            .or_else(|| item.get("id"))
            .map(|v| match v {
                Value::Number(n) => n.to_string(),
                Value::String(s) => s.clone(),
                other => other.to_string(),
            })
            .unwrap_or_else(|| format!("row_{i}"));

        let smiles = item
            .get("smiles")
            .or_else(|| item.get("isomeric_smiles"))
            .or_else(|| item.get("canonical_smiles"))
            .or_else(|| item.get("input_smiles"))
            .and_then(Value::as_str)
            .unwrap_or("")
            .trim()
            .to_owned();
        if smiles.is_empty() {
            continue;
        }

        out.push(CorpusMol { cid, smiles });
    }
    out
}

fn compute_latency_stats(mut us: Vec<f64>) -> LatencyStatsMs {
    if us.is_empty() {
        return LatencyStatsMs {
            p50_ms: 0.0,
            p95_ms: 0.0,
            p99_ms: 0.0,
            max_ms: 0.0,
            mean_ms: 0.0,
        };
    }
    us.sort_by(|a, b| a.total_cmp(b));
    let n = us.len();
    let pct = |p: f64| -> f64 {
        let idx = ((n as f64 - 1.0) * p).round().clamp(0.0, (n - 1) as f64) as usize;
        us[idx] / 1000.0
    };
    let mean = (us.iter().sum::<f64>() / (n as f64)) / 1000.0;
    LatencyStatsMs {
        p50_ms: pct(0.50),
        p95_ms: pct(0.95),
        p99_ms: pct(0.99),
        max_ms: us[n - 1] / 1000.0,
        mean_ms: mean,
    }
}

fn select_stratified_tier_b(metas: &[TierAMolMeta], target: usize) -> Vec<usize> {
    let mut picked: BTreeSet<usize> = BTreeSet::new();
    let mut order: Vec<usize> = Vec::with_capacity(target.max(550));

    let mut add_sorted = |mut idxs: Vec<usize>, limit: usize| {
        let mut added = 0usize;
        for i in idxs.drain(..) {
            if added >= limit {
                break;
            }
            if picked.insert(i) {
                order.push(i);
                added += 1;
            }
        }
    };

    // 1. Largest molecules (macrocycles, peptides, complex natural products)
    let mut by_atoms: Vec<usize> = (0..metas.len()).collect();
    by_atoms.sort_by(|&a, &b| metas[b].atoms.cmp(&metas[a].atoms));
    add_sorted(by_atoms, 90);

    // 2. Densest stereocenters / wedges
    let mut by_stereo: Vec<usize> = (0..metas.len())
        .filter(|&i| metas[i].stereo_count > 0)
        .collect();
    by_stereo.sort_by(|&a, &b| metas[b].stereo_count.cmp(&metas[a].stereo_count));
    add_sorted(by_stereo, 90);

    // 3. Charged salts / zwitterions / multi-fragment
    let mut by_charge: Vec<usize> = (0..metas.len())
        .filter(|&i| metas[i].has_charge_or_frag)
        .collect();
    by_charge.sort_by(|&a, &b| metas[b].atoms.cmp(&metas[a].atoms));
    add_sorted(by_charge, 80);

    // 4. Exotic elements / isotopes (B, Si, P, Se, metals, halogens, isotopes)
    let mut by_exotic: Vec<usize> = (0..metas.len())
        .filter(|&i| metas[i].has_exotic)
        .collect();
    by_exotic.sort_by(|&a, &b| metas[b].atoms.cmp(&metas[a].atoms));
    add_sorted(by_exotic, 80);

    // 5. Polycyclic / bridged / spiro cages (high cyclomatic complexity)
    let mut by_rings: Vec<usize> = (0..metas.len()).collect();
    by_rings.sort_by(|&a, &b| metas[b].cyclomatic.cmp(&metas[a].cyclomatic));
    add_sorted(by_rings, 80);

    // 6. Uniformly fill remaining across the entire corpus to reach `target`.
    if order.len() < target && !metas.is_empty() {
        let remaining = target - order.len();
        let step = (metas.len() / remaining.max(1)).max(1);
        let mut i = 0;
        while order.len() < target && i < metas.len() {
            if picked.insert(i) {
                order.push(i);
            }
            i += step;
        }
        for j in 0..metas.len() {
            if order.len() >= target {
                break;
            }
            if picked.insert(j) {
                order.push(j);
            }
        }
    }

    order
}

fn is_exotic_scene(scene: &SceneGraph) -> bool {
    scene.atoms.iter().any(|a| {
        a.isotope.is_some()
            || !matches!(a.element.as_str(), "C" | "H" | "N" | "O")
    })
}

fn has_charge_or_fragment(smiles: &str, scene: &SceneGraph) -> bool {
    smiles.contains('.') || scene.atoms.iter().any(|a| a.formal_charge != 0)
}

fn main() {
    let root = workspace_root();
    let corpus_path = std::env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("tests/oracle/massive_cache/pubchem_5000.json"));
    let out_path = root.join("tests/oracle/massive_cache/massive_cad_results.json");

    let corpus = load_corpus(&corpus_path);
    assert!(
        !corpus.is_empty(),
        "corpus `{}` contained 0 molecules",
        corpus_path.display()
    );

    let styles = load_styles_dir(&root.join("styles")).expect("load all 5 canonical styles");
    assert_eq!(styles.len(), 5, "expected 5 canonical journal styles");
    let acs_style = styles["acs_journal_14_4pt"].clone();
    let style_list: Vec<(String, JournalStyle)> = styles
        .iter()
        .map(|(k, v)| (k.clone(), v.clone()))
        .collect();

    let bridge = RdkitBridge::discover().expect("discover libchem_rdkit");
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get().clamp(1, 8))
        .unwrap_or(4);

    println!(
        "=== BondSmith Massive CAD/Render/Package/Clipboard Validation ==="
    );
    println!(
        "Corpus: {} ({} molecules) | Threads: {} | RDKit: {}",
        corpus_path.display(),
        corpus.len(),
        n_threads,
        bridge.rdkit_version()
    );

    // =========================================================================
    // TIER A: ALL molecules through RDKit -> chem-layout (ACS 14.4 pt) -> BSDS
    // =========================================================================
    let tier_a_start = Instant::now();
    let chunk_size = corpus.len().div_ceil(n_threads);

    let tier_a_results: Mutex<Vec<TierAMolMeta>> = Mutex::new(Vec::with_capacity(corpus.len()));
    let tier_a_latencies: Mutex<Vec<f64>> = Mutex::new(Vec::with_capacity(corpus.len()));
    let tier_a_failures: Mutex<Vec<FailureRecord>> = Mutex::new(Vec::new());
    let tier_a_overlaps: Mutex<Vec<OverlapRecord>> = Mutex::new(Vec::new());

    struct WorkerCounters {
        rdkit_parsed: usize,
        rdkit_errors: usize,
        panics: usize,
        layout_compiled: usize,
        bond_len_checked: usize,
        bond_len_failures: usize,
        max_bond_len_err_pt: f64,
        zero_overlap_count: usize,
        nonzero_overlap_count: usize,
        max_overlap_count: usize,
        bsds_passed: usize,
        bsds_failed: usize,
    }

    let totals_a = Mutex::new(WorkerCounters {
        rdkit_parsed: 0,
        rdkit_errors: 0,
        panics: 0,
        layout_compiled: 0,
        bond_len_checked: 0,
        bond_len_failures: 0,
        max_bond_len_err_pt: 0.0,
        zero_overlap_count: 0,
        nonzero_overlap_count: 0,
        max_overlap_count: 0,
        bsds_passed: 0,
        bsds_failed: 0,
    });

    std::thread::scope(|scope| {
        for (chunk_idx, chunk) in corpus.chunks(chunk_size).enumerate() {
            let base_idx = chunk_idx * chunk_size;
            let bridge_ref = &bridge;
            let acs_ref = &acs_style;
            let results_ref = &tier_a_results;
            let latencies_ref = &tier_a_latencies;
            let failures_ref = &tier_a_failures;
            let overlaps_ref = &tier_a_overlaps;
            let totals_ref = &totals_a;

            scope.spawn(move || {
                let mut fonts = FontRegistry::new();
                let mut local_metas = Vec::with_capacity(chunk.len());
                let mut local_lats = Vec::with_capacity(chunk.len());
                let mut local_fails = Vec::new();
                let mut local_overlaps = Vec::new();
                let mut c = WorkerCounters {
                    rdkit_parsed: 0,
                    rdkit_errors: 0,
                    panics: 0,
                    layout_compiled: 0,
                    bond_len_checked: 0,
                    bond_len_failures: 0,
                    max_bond_len_err_pt: 0.0,
                    zero_overlap_count: 0,
                    nonzero_overlap_count: 0,
                    max_overlap_count: 0,
                    bsds_passed: 0,
                    bsds_failed: 0,
                };

                for (offset, item) in chunk.iter().enumerate() {
                    let mol = match bridge_ref.from_smiles(&item.smiles) {
                        Ok(m) => {
                            c.rdkit_parsed += 1;
                            m
                        }
                        Err(e) => {
                            c.rdkit_errors += 1;
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "rdkit_from_smiles".to_owned(),
                                detail: e.to_string(),
                            });
                            continue;
                        }
                    };

                    let scene = scene_from_molecule_2d(&mol, acs_ref);

                    if !scene.bonds.is_empty()
                        && let Some(med) = median_bond_length_pt(&scene)
                    {
                        c.bond_len_checked += 1;
                        let err = (med - 14.4).abs();
                        if err > c.max_bond_len_err_pt {
                            c.max_bond_len_err_pt = err;
                        }
                        if err >= 0.01 {
                            c.bond_len_failures += 1;
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "median_bond_length".to_owned(),
                                detail: format!("median={med:.6} pt (err={err:.6} pt >= 0.01 pt)"),
                            });
                        }
                    }

                    let t0 = Instant::now();
                    let compile_res = catch_unwind(AssertUnwindSafe(|| {
                        compile_scene(&scene, acs_ref, &mut fonts, LayoutOptions::default())
                    }));
                    let elapsed_us = t0.elapsed().as_secs_f64() * 1_000_000.0;

                    let display = match compile_res {
                        Ok(Ok(d)) => {
                            c.layout_compiled += 1;
                            local_lats.push(elapsed_us);
                            d
                        }
                        Ok(Err(e)) => {
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "compile_scene".to_owned(),
                                detail: e.to_string(),
                            });
                            continue;
                        }
                        Err(_) => {
                            c.panics += 1;
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "compile_scene_panic".to_owned(),
                                detail: "panic during compile_scene".to_owned(),
                            });
                            continue;
                        }
                    };

                    let ov = display.count_bond_label_overlaps();
                    if ov == 0 {
                        c.zero_overlap_count += 1;
                    } else {
                        c.nonzero_overlap_count += 1;
                        c.max_overlap_count = c.max_overlap_count.max(ov);
                        local_overlaps.push(OverlapRecord {
                            cid: item.cid.clone(),
                            smiles: item.smiles.clone(),
                            overlaps: ov,
                            atoms: scene.atoms.len(),
                            bonds: scene.bonds.len(),
                        });
                    }

                    let bsds = encode_bsds_binary(&display);
                    match decode_bsds_binary(&bsds) {
                        Ok(dec)
                            if dec.lines == display.lines
                                && dec.polygons == display.polygons
                                && dec.glyph_runs == display.glyph_runs
                                && dec.hit_entries == display.hit_entries
                                && dec.bounds == display.bounds =>
                        {
                            c.bsds_passed += 1;
                        }
                        Ok(_) => {
                            c.bsds_failed += 1;
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "bsds_roundtrip".to_owned(),
                                detail: "decoded BSDS did not equal DisplayScene".to_owned(),
                            });
                        }
                        Err(e) => {
                            c.bsds_failed += 1;
                            local_fails.push(FailureRecord {
                                cid: item.cid.clone(),
                                smiles: item.smiles.clone(),
                                stage: "bsds_decode".to_owned(),
                                detail: e.to_string(),
                            });
                        }
                    }

                    let stereo_count = scene.atoms.iter().filter(|a| a.cip.is_some()).count()
                        + scene.bonds.iter().filter(|b| b.cip.is_some()).count()
                        + scene
                            .bonds
                            .iter()
                            .filter(|b| b.stereo != chem_model::BondStereo::None)
                            .count();
                    let cyclomatic = scene.bonds.len().saturating_sub(scene.atoms.len()) + 1;
                    let has_cf = has_charge_or_fragment(&item.smiles, &scene);
                    let has_ex = is_exotic_scene(&scene);

                    local_metas.push(TierAMolMeta {
                        idx: base_idx + offset,
                        cid: item.cid.clone(),
                        smiles: item.smiles.clone(),
                        atoms: scene.atoms.len(),
                        stereo_count,
                        cyclomatic,
                        has_charge_or_frag: has_cf,
                        has_exotic: has_ex,
                        scene,
                    });
                }

                results_ref.lock().unwrap().extend(local_metas);
                latencies_ref.lock().unwrap().extend(local_lats);
                failures_ref.lock().unwrap().extend(local_fails);
                overlaps_ref.lock().unwrap().extend(local_overlaps);

                let mut t = totals_ref.lock().unwrap();
                t.rdkit_parsed += c.rdkit_parsed;
                t.rdkit_errors += c.rdkit_errors;
                t.panics += c.panics;
                t.layout_compiled += c.layout_compiled;
                t.bond_len_checked += c.bond_len_checked;
                t.bond_len_failures += c.bond_len_failures;
                t.max_bond_len_err_pt = t.max_bond_len_err_pt.max(c.max_bond_len_err_pt);
                t.zero_overlap_count += c.zero_overlap_count;
                t.nonzero_overlap_count += c.nonzero_overlap_count;
                t.max_overlap_count = t.max_overlap_count.max(c.max_overlap_count);
                t.bsds_passed += c.bsds_passed;
                t.bsds_failed += c.bsds_failed;
            });
        }
    });

    let tier_a_wall = tier_a_start.elapsed().as_secs_f64();
    let mut metas = tier_a_results.into_inner().unwrap();
    metas.sort_by_key(|m| m.idx);
    let ta_totals = totals_a.into_inner().unwrap();
    let ta_lats = compute_latency_stats(tier_a_latencies.into_inner().unwrap());
    let ta_fails = tier_a_failures.into_inner().unwrap();
    let ta_overlaps = tier_a_overlaps.into_inner().unwrap();

    println!(
        "[Tier A] {}/{} parsed & compiled in {:.2}s ({:.1} mol/s) | panics={} | bond_len_err_max={:.6}pt (fails={}) | overlaps: 0-ov={} nonzero={} (max={}) | BSDS={}/{} | latency p50={:.3}ms p95={:.3}ms p99={:.3}ms max={:.3}ms",
        ta_totals.layout_compiled,
        corpus.len(),
        tier_a_wall,
        (ta_totals.layout_compiled as f64) / tier_a_wall.max(1e-6),
        ta_totals.panics,
        ta_totals.max_bond_len_err_pt,
        ta_totals.bond_len_failures,
        ta_totals.zero_overlap_count,
        ta_totals.nonzero_overlap_count,
        ta_totals.max_overlap_count,
        ta_totals.bsds_passed,
        ta_totals.bsds_passed + ta_totals.bsds_failed,
        ta_lats.p50_ms,
        ta_lats.p95_ms,
        ta_lats.p99_ms,
        ta_lats.max_ms
    );

    // =========================================================================
    // TIER B: Stratified >= 550 diverse molecules across all 5 styles
    // =========================================================================
    let tier_b_start = Instant::now();
    let selected_indices = select_stratified_tier_b(&metas, 550);
    let mut per_style_counts: BTreeMap<String, usize> = BTreeMap::new();
    let tier_b_jobs: Vec<(usize, usize)> = selected_indices
        .iter()
        .enumerate()
        .map(|(k, &meta_idx)| {
            let style_idx = k % style_list.len();
            *per_style_counts
                .entry(style_list[style_idx].0.clone())
                .or_insert(0) += 1;
            (meta_idx, style_idx)
        })
        .collect();

    struct TierBCounters {
        pdf_passed: usize,
        pdf_failed: usize,
        svg_passed: usize,
        svg_failed: usize,
        preview_passed: usize,
        preview_failed: usize,
        max_preview_bytes: usize,
        png_passed: usize,
        png_failed: usize,
        pkg_passed: usize,
        pkg_failed: usize,
    }

    let totals_b = Mutex::new(TierBCounters {
        pdf_passed: 0,
        pdf_failed: 0,
        svg_passed: 0,
        svg_failed: 0,
        preview_passed: 0,
        preview_failed: 0,
        max_preview_bytes: 0,
        png_passed: 0,
        png_failed: 0,
        pkg_passed: 0,
        pkg_failed: 0,
    });
    let tier_b_latencies: Mutex<Vec<f64>> = Mutex::new(Vec::with_capacity(tier_b_jobs.len()));
    let tier_b_failures: Mutex<Vec<FailureRecord>> = Mutex::new(Vec::new());
    let clipboard_samples: Mutex<Vec<(String, String, ClipboardPayload)>> = Mutex::new(Vec::new());

    let pkg_tmp_root =
        std::env::temp_dir().join(format!("bondsmith-massive-pkg-{}", Uuid::new_v4()));
    fs::create_dir_all(&pkg_tmp_root).expect("create temp dir for package tests");

    let b_chunk_size = tier_b_jobs.len().div_ceil(n_threads);
    std::thread::scope(|scope| {
        for (t_idx, job_chunk) in tier_b_jobs.chunks(b_chunk_size).enumerate() {
            let metas_ref = &metas;
            let styles_ref = &style_list;
            let totals_ref = &totals_b;
            let lats_ref = &tier_b_latencies;
            let fails_ref = &tier_b_failures;
            let clip_ref = &clipboard_samples;
            let tmp_root_ref = &pkg_tmp_root;

            scope.spawn(move || {
                let mut fonts = FontRegistry::new();
                let mut local_lats = Vec::with_capacity(job_chunk.len());
                let mut local_fails = Vec::new();
                let mut local_clip = Vec::new();
                let mut c = TierBCounters {
                    pdf_passed: 0,
                    pdf_failed: 0,
                    svg_passed: 0,
                    svg_failed: 0,
                    preview_passed: 0,
                    preview_failed: 0,
                    max_preview_bytes: 0,
                    png_passed: 0,
                    png_failed: 0,
                    pkg_passed: 0,
                    pkg_failed: 0,
                };

                let worker_dir = tmp_root_ref.join(format!("w_{t_idx}"));
                let _ = fs::create_dir_all(&worker_dir);

                for (j_off, &(meta_idx, style_idx)) in job_chunk.iter().enumerate() {
                    let meta = &metas_ref[meta_idx];
                    let (style_id, style) = &styles_ref[style_idx];

                    // Rescale scene to the target style's fixed_bond_length_pt cleanly.
                    let mut scene = meta.scene.clone();
                    scene.style_id = style_id.clone();
                    let factor = style.geometry.fixed_bond_length_pt / 14.4;
                    if (factor - 1.0).abs() > 1e-9 {
                        for a in &mut scene.atoms {
                            a.position.x *= factor;
                            a.position.y *= factor;
                        }
                    }

                    let t0 = Instant::now();
                    let bundle = match render_bundle(&scene, style, &mut fonts) {
                        Ok(b) => {
                            local_lats.push(t0.elapsed().as_secs_f64() * 1_000_000.0);
                            b
                        }
                        Err(e) => {
                            c.pdf_failed += 1;
                            c.svg_failed += 1;
                            c.png_failed += 1;
                            local_fails.push(FailureRecord {
                                cid: meta.cid.clone(),
                                smiles: meta.smiles.clone(),
                                stage: format!("render_bundle[{style_id}]"),
                                detail: e.to_string(),
                            });
                            continue;
                        }
                    };

                    let canonical_scene: SceneGraph = match serde_json::from_slice(&bundle.scene_json) {
                        Ok(s) => s,
                        Err(e) => {
                            local_fails.push(FailureRecord {
                                cid: meta.cid.clone(),
                                smiles: meta.smiles.clone(),
                                stage: "canonical_scene_json".to_owned(),
                                detail: e.to_string(),
                            });
                            continue;
                        }
                    };

                    // 1. PDF 1.4 check
                    if bundle.pdf_1_4.starts_with(b"%PDF-1.4")
                        && matches!(extract_scene_from_pdf(&bundle.pdf_1_4), Ok(Some(ref s)) if *s == canonical_scene)
                    {
                        c.pdf_passed += 1;
                    } else {
                        c.pdf_failed += 1;
                        local_fails.push(FailureRecord {
                            cid: meta.cid.clone(),
                            smiles: meta.smiles.clone(),
                            stage: format!("pdf_1_4[{style_id}]"),
                            detail: "missing %PDF-1.4 header or SceneIR metadata round-trip mismatch"
                                .to_owned(),
                        });
                    }

                    // 2. SVG check
                    let svg_ok = std::str::from_utf8(&bundle.svg).ok().is_some_and(|txt| {
                        txt.contains("pt\" height=\"")
                            && txt.contains("viewBox=\"0 0 ")
                            && matches!(extract_scene_from_svg(txt), Ok(Some(ref s)) if *s == canonical_scene)
                    });
                    if svg_ok {
                        c.svg_passed += 1;
                    } else {
                        c.svg_failed += 1;
                        local_fails.push(FailureRecord {
                            cid: meta.cid.clone(),
                            smiles: meta.smiles.clone(),
                            stage: format!("svg[{style_id}]"),
                            detail: "SVG explicit pt/viewBox or SceneIR round-trip failed".to_owned(),
                        });
                    }

                    // 3. preview.svg < 30 KB check
                    let preview_svg = match render_preview_svg(&scene, style, &mut fonts) {
                        Ok(p) => {
                            c.max_preview_bytes = c.max_preview_bytes.max(p.len());
                            if p.contains("<svg") && p.len() < MAX_PREVIEW_SVG_BYTES {
                                c.preview_passed += 1;
                                Some(p)
                            } else {
                                c.preview_failed += 1;
                                local_fails.push(FailureRecord {
                                    cid: meta.cid.clone(),
                                    smiles: meta.smiles.clone(),
                                    stage: format!("preview_svg[{style_id}]"),
                                    detail: format!(
                                        "preview.svg len={} bytes (cap={})",
                                        p.len(),
                                        MAX_PREVIEW_SVG_BYTES
                                    ),
                                });
                                None
                            }
                        }
                        Err(e) => {
                            c.preview_failed += 1;
                            local_fails.push(FailureRecord {
                                cid: meta.cid.clone(),
                                smiles: meta.smiles.clone(),
                                stage: format!("preview_svg[{style_id}]"),
                                detail: e.to_string(),
                            });
                            None
                        }
                    };

                    // 4. 600-DPI PNG pHYs + iTXt round-trip check
                    let png_ok = matches!(
                        read_png_phys_dpi(&bundle.png_600dpi),
                        Ok(Some((DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1)))
                    ) && matches!(
                        extract_scene_from_png(&bundle.png_600dpi),
                        Ok(Some(ref s)) if *s == canonical_scene
                    );
                    if png_ok {
                        c.png_passed += 1;
                    } else {
                        c.png_failed += 1;
                        local_fails.push(FailureRecord {
                            cid: meta.cid.clone(),
                            smiles: meta.smiles.clone(),
                            stage: format!("png_600dpi[{style_id}]"),
                            detail: "pHYs != (23622,23622,1) or iTXt SceneIR round-trip failed"
                                .to_owned(),
                        });
                    }

                    // 5. .chem/ <-> .chemz atomic package round-trip
                    let mut study = Study::new(format!("PubChem CID {}", meta.cid));
                    study.style.active_style_id = style_id.clone();
                    study.preview_svg = preview_svg;
                    let mut cmpd = Compound::new("cmpd_001", "1", scene.clone());
                    cmpd.meta.smiles = Some(meta.smiles.clone());
                    study.insert_compound(cmpd);

                    let chem_dir = worker_dir.join("study.chem");
                    let chemz_path = worker_dir.join("study.chemz");
                    let pkg_res: Result<(), String> = (|| {
                        save_chem_dir(&study, &chem_dir).map_err(|e| e.to_string())?;
                        if chem_dir.join("compounds/cmpd_001/structure.cdxml").exists() {
                            return Err("forbidden structure.cdxml written".to_owned());
                        }
                        let loaded_dir = load_chem_dir(&chem_dir).map_err(|e| e.to_string())?;
                        convert_chem_dir_to_chemz(&chem_dir, &chemz_path)
                            .map_err(|e| e.to_string())?;
                        let loaded_zip = load_chemz(&chemz_path).map_err(|e| e.to_string())?;
                        if loaded_dir != loaded_zip {
                            return Err(".chem/ != .chemz round-trip".to_owned());
                        }
                        Ok(())
                    })();
                    match pkg_res {
                        Ok(()) => c.pkg_passed += 1,
                        Err(detail) => {
                            c.pkg_failed += 1;
                            local_fails.push(FailureRecord {
                                cid: meta.cid.clone(),
                                smiles: meta.smiles.clone(),
                                stage: "chem_package_roundtrip".to_owned(),
                                detail,
                            });
                        }
                    }

                    // Collect ~10 diverse bundles per worker (50+ total) for main-thread NSPasteboard QA.
                    if j_off < 8 {
                        local_clip.push((
                            meta.cid.clone(),
                            meta.smiles.clone(),
                            ClipboardPayload {
                                scene_json: bundle.scene_json,
                                pdf_1_4: bundle.pdf_1_4,
                                svg: bundle.svg,
                                png_600dpi: bundle.png_600dpi,
                                emf_plus_dual: None,
                            },
                        ));
                    }
                }

                let mut t = totals_ref.lock().unwrap();
                t.pdf_passed += c.pdf_passed;
                t.pdf_failed += c.pdf_failed;
                t.svg_passed += c.svg_passed;
                t.svg_failed += c.svg_failed;
                t.preview_passed += c.preview_passed;
                t.preview_failed += c.preview_failed;
                t.max_preview_bytes = t.max_preview_bytes.max(c.max_preview_bytes);
                t.png_passed += c.png_passed;
                t.png_failed += c.png_failed;
                t.pkg_passed += c.pkg_passed;
                t.pkg_failed += c.pkg_failed;

                lats_ref.lock().unwrap().extend(local_lats);
                fails_ref.lock().unwrap().extend(local_fails);
                clip_ref.lock().unwrap().extend(local_clip);
            });
        }
    });

    let _ = fs::remove_dir_all(&pkg_tmp_root);

    // 6. Main-thread real macOS NSPasteboard QA (UniversalMac & MsOfficeSvgFirst + SMILES)
    let clip_bundles = clipboard_samples.into_inner().unwrap();
    let mut clipboard_tested = 0usize;
    let mut clipboard_passed = 0usize;
    let mut clipboard_failed = 0usize;
    let mut tb_fails = tier_b_failures.into_inner().unwrap();

    #[cfg(target_os = "macos")]
    {
        let pb = chem_clipboard::MacPasteboard::new_unique();
        for (cid, smiles, payload) in &clip_bundles {
            clipboard_tested += 1;
            let res: Result<(), String> = (|| {
                payload.validate().map_err(|e| e.to_string())?;

                let stats_u = pb
                    .write_vector(payload.clone(), CopyProfile::UniversalMac)
                    .map_err(|e| e.to_string())?;
                if stats_u.delivery_count() != 0 {
                    return Err("UniversalMac was not lazy (delivery_count != 0)".to_owned());
                }
                let types_u = pb.declared_types();
                if types_u != vec![UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG] {
                    return Err(format!("UniversalMac UTI order mismatch: {types_u:?}"));
                }
                if types_u.iter().any(|t| t == UTI_TIFF_FORBIDDEN || t == UTI_PLAIN_TEXT) {
                    return Err("UniversalMac leaked TIFF or plain-text UTI".to_owned());
                }
                if pb.read_type(UTI_PDF).as_deref() != Some(payload.pdf_1_4.as_slice()) {
                    return Err("UniversalMac PDF read-back mismatch".to_owned());
                }
                if stats_u.delivery_count() != 1 {
                    return Err("UniversalMac lazy delivery count != 1 after PDF read".to_owned());
                }

                let stats_o = pb
                    .write_vector(payload.clone(), CopyProfile::MsOfficeSvgFirst)
                    .map_err(|e| e.to_string())?;
                if stats_o.delivery_count() != 0 {
                    return Err("MsOfficeSvgFirst was not lazy".to_owned());
                }
                let types_o = pb.declared_types();
                if types_o != vec![UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG] {
                    return Err(format!("MsOfficeSvgFirst UTI order mismatch: {types_o:?}"));
                }
                if pb.read_type(UTI_SVG).as_deref() != Some(payload.svg.as_slice()) {
                    return Err("MsOfficeSvgFirst SVG read-back mismatch".to_owned());
                }
                if pb.read_smart_paste().map_err(|e| e.to_string())?
                    != ClipboardReadResult::SceneJson(payload.scene_json.clone())
                {
                    return Err("Smart Paste did not recover SceneJson".to_owned());
                }

                pb.write_smiles_text(smiles).map_err(|e| e.to_string())?;
                if pb.declared_types() != vec![UTI_PLAIN_TEXT] {
                    return Err("SMILES copy must declare ONLY public.utf8-plain-text".to_owned());
                }
                if pb.read_smart_paste().map_err(|e| e.to_string())?
                    != ClipboardReadResult::PlainText(smiles.clone())
                {
                    return Err("SMILES Smart Paste read-back mismatch".to_owned());
                }
                Ok(())
            })();

            match res {
                Ok(()) => clipboard_passed += 1,
                Err(detail) => {
                    clipboard_failed += 1;
                    tb_fails.push(FailureRecord {
                        cid: cid.clone(),
                        smiles: smiles.clone(),
                        stage: "macos_nspasteboard".to_owned(),
                        detail,
                    });
                }
            }
        }
    }

    #[cfg(not(target_os = "macos"))]
    {
        for (cid, smiles, payload) in &clip_bundles {
            clipboard_tested += 1;
            if payload.validate().is_ok() {
                clipboard_passed += 1;
            } else {
                clipboard_failed += 1;
                tb_fails.push(FailureRecord {
                    cid: cid.clone(),
                    smiles: smiles.clone(),
                    stage: "clipboard_validate".to_owned(),
                    detail: "payload.validate() failed".to_owned(),
                });
            }
        }
    }

    let tier_b_wall = tier_b_start.elapsed().as_secs_f64();
    let tb_totals = totals_b.into_inner().unwrap();
    let tb_lats = compute_latency_stats(tier_b_latencies.into_inner().unwrap());

    println!(
        "[Tier B] {} stratified molecules across 5 styles in {:.2}s | PDF 1.4={}/{} | SVG={}/{} | preview<30KB={}/{} (max={} B) | 600-DPI PNG={}/{} | .chem/.chemz={}/{} | NSPasteboard={}/{} | render p50={:.2}ms p95={:.2}ms max={:.2}ms",
        tier_b_jobs.len(),
        tier_b_wall,
        tb_totals.pdf_passed,
        tb_totals.pdf_passed + tb_totals.pdf_failed,
        tb_totals.svg_passed,
        tb_totals.svg_passed + tb_totals.svg_failed,
        tb_totals.preview_passed,
        tb_totals.preview_passed + tb_totals.preview_failed,
        tb_totals.max_preview_bytes,
        tb_totals.png_passed,
        tb_totals.png_passed + tb_totals.png_failed,
        tb_totals.pkg_passed,
        tb_totals.pkg_passed + tb_totals.pkg_failed,
        clipboard_passed,
        clipboard_tested,
        tb_lats.p50_ms,
        tb_lats.p95_ms,
        tb_lats.max_ms
    );

    let report = MassiveCadReport {
        corpus_path: corpus_path.display().to_string(),
        tier_a: TierASummary {
            total_corpus: corpus.len(),
            rdkit_parsed: ta_totals.rdkit_parsed,
            rdkit_errors: ta_totals.rdkit_errors,
            panics: ta_totals.panics,
            layout_compiled: ta_totals.layout_compiled,
            bond_len_checked: ta_totals.bond_len_checked,
            bond_len_failures: ta_totals.bond_len_failures,
            max_bond_len_err_pt: ta_totals.max_bond_len_err_pt,
            zero_overlap_count: ta_totals.zero_overlap_count,
            nonzero_overlap_count: ta_totals.nonzero_overlap_count,
            max_overlap_count: ta_totals.max_overlap_count,
            bsds_roundtrip_passed: ta_totals.bsds_passed,
            bsds_roundtrip_failed: ta_totals.bsds_failed,
            total_wall_s: tier_a_wall,
            throughput_mol_per_s: (ta_totals.layout_compiled as f64) / tier_a_wall.max(1e-6),
            compile_latency: ta_lats,
            overlap_examples: ta_overlaps.into_iter().take(50).collect(),
            failures: ta_fails,
        },
        tier_b: TierBSummary {
            selected_count: tier_b_jobs.len(),
            per_style_counts,
            pdf_1_4_passed: tb_totals.pdf_passed,
            pdf_1_4_failed: tb_totals.pdf_failed,
            svg_passed: tb_totals.svg_passed,
            svg_failed: tb_totals.svg_failed,
            preview_svg_passed: tb_totals.preview_passed,
            preview_svg_failed: tb_totals.preview_failed,
            max_preview_svg_bytes: tb_totals.max_preview_bytes,
            png_600dpi_passed: tb_totals.png_passed,
            png_600dpi_failed: tb_totals.png_failed,
            package_roundtrip_passed: tb_totals.pkg_passed,
            package_roundtrip_failed: tb_totals.pkg_failed,
            clipboard_tested,
            clipboard_passed,
            clipboard_failed,
            total_wall_s: tier_b_wall,
            render_bundle_latency: tb_lats,
            failures: tb_fails,
        },
    };

    if let Some(parent) = out_path.parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&out_path, serde_json::to_string_pretty(&report).unwrap())
        .expect("write massive_cad_results.json");
    println!("Saved detailed report to {}", out_path.display());

    let any_failure = report.tier_a.panics > 0
        || report.tier_a.bond_len_failures > 0
        || report.tier_a.bsds_roundtrip_failed > 0
        || report.tier_a.nonzero_overlap_count > 0
        || report.tier_b.pdf_1_4_failed > 0
        || report.tier_b.svg_failed > 0
        || report.tier_b.preview_svg_failed > 0
        || report.tier_b.png_600dpi_failed > 0
        || report.tier_b.package_roundtrip_failed > 0
        || report.tier_b.clipboard_failed > 0;

    if any_failure {
        eprintln!("WARNING: Massive CAD validation detected issues — inspect massive_cad_results.json!");
        std::process::exit(2);
    }
}
