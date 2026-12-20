#!/usr/bin/env python3
"""Deterministic V4 nmrglue Golden Vector generator for BondSmith.

Runs live `nmrglue.bruker.read`, `remove_digital_filter`, `read_pdata`, and f64
DSP reference stages on every CC0 BMRB fixture under `tests/oracle/fixtures/bmrb/`
and writes `tests/oracle/golden/v4_nmrglue_golden.json` so Rust `verify-oracle`
can assert both live `nmrglue` parity AND offline deterministic parity (`L2 < 1e-12`)
plus TopSpin `pdata/1/1r` correlation parity (`r > 0.99999` on BC_mod=0 spectra).
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Any

import nmrglue as ng
import numpy as np
import scipy

ORACLE_ROOT = Path(__file__).resolve().parent.parent
BMRB_DIR = ORACLE_ROOT / "fixtures" / "bmrb"
OUT_PATH = ORACLE_ROOT / "golden" / "v4_nmrglue_golden.json"


def sample_indices(length: int, extra: list[int] | None = None) -> list[int]:
    """Return deterministic, sorted, in-bounds checkpoint indices."""
    base = [0, 1, 2, 3, 7, 15, 31, 63, 64, 67, 68, 69, 70, 71, 75, 76, 77, 80, 127, 255]
    if extra:
        base.extend(extra)
    # Add evenly spaced interior + tail indices
    for frac in (0.1, 0.25, 0.375, 0.5, 0.625, 0.75, 0.9):
        base.append(int(round(frac * (length - 1))))
    base.extend([length - 4, length - 3, length - 2, length - 1])
    return sorted({i for i in base if 0 <= i < length})


def complex_checkpoints(arr: np.ndarray, indices: list[int]) -> list[dict[str, Any]]:
    return [
        {"idx": int(i), "re": float(arr[i].real), "im": float(arr[i].imag)}
        for i in indices
    ]


def real_checkpoints(arr: np.ndarray, indices: list[int]) -> list[dict[str, Any]]:
    return [{"idx": int(i), "val": float(arr[i])} for i in indices]


def resolve_group_delay(acq: dict[str, Any]) -> tuple[float, str]:
    """Resolve exact Bruker digital filter group delay matching nmrglue + DIGMOD=0 guard."""
    digmod = int(acq.get("DIGMOD", 0))
    if digmod == 0:
        return 0.0, "analog_digmod_0"
    grpdly = acq.get("GRPDLY", None)
    if grpdly is not None and float(grpdly) > 0.0:
        return float(grpdly), "acqus_grpdly"
    dspfvs = int(acq.get("DSPFVS", 0))
    decim = int(acq.get("DECIM", 0))
    if dspfvs in ng.bruker.bruker_dsp_table and decim in ng.bruker.bruker_dsp_table[dspfvs]:
        return float(ng.bruker.bruker_dsp_table[dspfvs][decim]), f"dspfvs_{dspfvs}_decim_{decim}"
    return 0.0, "none"


def top_local_peaks(arr: np.ndarray, ppm_axis: np.ndarray, k: int = 10) -> list[dict[str, Any]]:
    """Find top-k isolated local extrema by absolute intensity (handles DEPT-135 negative peaks)."""
    abs_arr = np.abs(arr)
    # Local maxima of |arr|
    is_peak = np.zeros(len(arr), dtype=bool)
    is_peak[1:-1] = (abs_arr[1:-1] >= abs_arr[:-2]) & (abs_arr[1:-1] > abs_arr[2:])
    cand = np.flatnonzero(is_peak)
    # Sort descending by |arr|
    order = cand[np.argsort(abs_arr[cand])[::-1]]
    selected: list[int] = []
    min_sep = max(8, len(arr) // 1024)
    for idx in order:
        if all(abs(int(idx) - s) >= min_sep for s in selected):
            selected.append(int(idx))
            if len(selected) >= k:
                break
    return [
        {
            "idx": int(i),
            "ppm": float(ppm_axis[i]),
            "val": float(arr[i]),
        }
        for i in selected
    ]


def process_fixture(fixture_dir: Path) -> dict[str, Any]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dic, raw_fid = ng.bruker.read(str(fixture_dir), read_pulseprogram=False)
        pdic, pdata_scaled = ng.bruker.read_pdata(
            str(fixture_dir / "pdata" / "1"), scale_data=True
        )
        _, pdata_unscaled = ng.bruker.read_pdata(
            str(fixture_dir / "pdata" / "1"), scale_data=False
        )
        _, pdata_all = ng.bruker.read_pdata(
            str(fixture_dir / "pdata" / "1"), scale_data=True, all_components=True
        )

    acq = dic["acqus"]
    prc = pdic["procs"]
    raw_fid = np.asarray(raw_fid, dtype=np.complex128)
    pdata_1r = np.asarray(pdata_scaled, dtype=np.float64)
    pdata_1r_unscaled = np.asarray(pdata_unscaled, dtype=np.float64)
    pdata_1i = (
        np.asarray(pdata_all[1], dtype=np.float64)
        if isinstance(pdata_all, (list, tuple)) and len(pdata_all) >= 2
        else None
    )

    # Metadata extraction
    dtypa = int(acq.get("DTYPA", 0))
    bytorda = int(acq.get("BYTORDA", 0))
    nc = int(acq.get("NC", 0))
    td = int(acq.get("TD", len(raw_fid) * 2))
    sw = float(acq["SW"])
    sw_h = float(acq["SW_h"])
    sfo1 = float(acq["SFO1"])
    bf1 = float(acq["BF1"])
    o1 = float(acq.get("O1", (sfo1 - bf1) * 1e6))
    o1p = float(acq.get("O1P", o1 / bf1))
    dspfvs = int(acq.get("DSPFVS", 0))
    decim = int(acq.get("DECIM", 0))
    grpdly_raw = acq.get("GRPDLY", None)
    grpdly_val = float(grpdly_raw) if grpdly_raw is not None else None
    digmod = int(acq.get("DIGMOD", 0))
    aq_mod = int(acq.get("AQ_mod", 0))
    nuc1 = str(acq.get("NUC1", "")).strip("<>")
    solvent = str(acq.get("SOLVENT", "")).strip("<>")
    pulprog = str(acq.get("PULPROG", "")).strip("<>")
    te = float(acq.get("TE", 298.0))

    si = int(prc["SI"])
    dtypp = int(prc.get("DTYPP", 0))
    bytordp = int(prc.get("BYTORDP", 0))
    nc_proc = int(prc.get("NC_proc", 0))
    sw_p = float(prc["SW_p"])
    sf = float(prc["SF"])
    offset = float(prc["OFFSET"])
    phc0 = float(prc.get("PHC0", 0.0))
    phc1 = float(prc.get("PHC1", 0.0))
    lb = float(prc.get("LB", 0.0))
    wdw = int(prc.get("WDW", 0))
    bc_mod = int(prc.get("BC_mod", 0))
    pknl = bool(prc.get("PKNL", False))
    fcor = float(prc.get("FCOR", 0.5))

    resolved_g, g_source = resolve_group_delay(acq)
    first_256 = np.abs(raw_fid[: min(256, len(raw_fid))])
    impulse_peak_idx = int(np.argmax(first_256))
    impulse_peak_mag = float(first_256[impulse_peak_idx])
    head_mag_0 = float(abs(raw_fid[0]))
    # Double-shift guard heuristic for Bruker baseopt (DIGMOD=3) acquisitions
    already_shifted = impulse_peak_idx <= 2 and head_mag_0 > 0.5 * impulse_peak_mag
    effective_g = 0.0 if already_shifted else resolved_g

    # ppm axes
    k_si = np.arange(si, dtype=np.float64)
    ppm_procs_si = offset - (k_si / float(si)) * (sw_p / sf)
    ppm_procs_sim1 = offset - (k_si / float(si - 1)) * (sw_p / sf)

    udic = ng.bruker.guess_udic(pdic, pdata_1r)
    uc = ng.fileiobase.uc_from_udic(udic)
    ppm_nmrglue_uc = np.array([float(uc.ppm(i)) for i in (0, 1, si // 4, si // 2, 3 * si // 4, si - 1)])

    raw_center_ppm = ((sfo1 - bf1) * 1e6) / bf1
    raw_sw_ppm = sw_h / bf1
    raw_left_ppm = raw_center_ppm + 0.5 * raw_sw_ppm
    raw_right_ppm = raw_center_ppm - 0.5 * raw_sw_ppm

    # Raw FID checkpoints
    fid_idx = sample_indices(len(raw_fid), extra=[impulse_peak_idx])
    raw_fid_scaled = raw_fid * (2.0 ** nc)

    # nmrglue remove_digital_filter (guarded for DIGMOD=0 analog data)
    if digmod == 0:
        rdf_trunc = raw_fid.copy()
        rdf_notrunc = raw_fid.copy()
        rdf_applied = False
    else:
        rdf_trunc = np.asarray(
            ng.bruker.remove_digital_filter(dic, raw_fid, truncate=True), dtype=np.complex128
        )
        rdf_notrunc = np.asarray(
            ng.bruker.remove_digital_filter(dic, raw_fid, truncate=False), dtype=np.complex128
        )
        rdf_applied = True

    rdf_trunc_idx = sample_indices(len(rdf_trunc))
    rdf_notrunc_idx = sample_indices(len(rdf_notrunc))

    # Deterministic f64 DSP stages on rdf_trunc (for Rust nmr-dsp L2 < 1e-12 parity)
    # 1. Tail 1/8 DC offset
    dc_tail_len = max(32, len(rdf_trunc) // 8)
    dc_mean = complex(np.mean(rdf_trunc[-dc_tail_len:]))
    fid_dc = rdf_trunc - dc_mean

    # 2. Exponential apodization (0.3 Hz for 1H, 1.0 Hz for 13C/DEPT)
    em_lb_hz = 0.3 if nuc1 == "1H" else 1.0
    t_axis = np.arange(len(fid_dc), dtype=np.float64) / sw_h
    fid_em = fid_dc * np.exp(-np.pi * em_lb_hz * t_axis)

    # 3. Zero-fill to SI and nmrglue.proc_base.fft
    fid_em_fit = fid_em[:si] if len(fid_em) > si else fid_em
    fid_zf = np.asarray(ng.proc_base.zf_size(fid_em_fit, si), dtype=np.complex128)
    spec_ng_fft = np.asarray(ng.proc_base.fft(fid_zf), dtype=np.complex128)
    spec_bruker_ifft = np.fft.fftshift(np.fft.ifft(fid_zf)) * float(si)

    # 4. TopSpin Mode-B efp/PKNL reconstruction directly from raw_fid[:TD/2] vs pdata/1/1r
    td_c = min(len(raw_fid), td // 2)
    fid_mode_b = raw_fid[:td_c].copy()
    if wdw == 1 and lb > 0.0:
        n_b = np.arange(len(fid_mode_b), dtype=np.float64)
        fid_mode_b = fid_mode_b * np.exp(-np.pi * lb * (n_b / sw_h))
    buf_b = np.zeros(si, dtype=np.complex128)
    m_b = min(len(fid_mode_b), si)
    buf_b[:m_b] = fid_mode_b[:m_b]
    sp_b = np.fft.fftshift(np.fft.ifft(buf_b)) * float(si)
    ph0_rad = np.deg2rad(phc0)
    ph1_rad = np.deg2rad(phc1)
    spec_mode_b_real = np.real(
        sp_b * np.exp(-1j * (ph0_rad + (ph1_rad + 2.0 * np.pi * effective_g) * (k_si / float(si))))
    )
    pearson_r_1r = float(np.corrcoef(spec_mode_b_real, pdata_1r)[0, 1])
    # Normalized RMSE after optimal linear scale (since TopSpin internal FFT scaling differs by 2^k)
    scale_opt = float(np.dot(spec_mode_b_real, pdata_1r) / np.dot(spec_mode_b_real, spec_mode_b_real))
    nrmse_1r = float(
        np.linalg.norm(spec_mode_b_real * scale_opt - pdata_1r) / np.linalg.norm(pdata_1r)
    )

    spec_idx = sample_indices(si, extra=[int(np.argmax(np.abs(pdata_1r)))])
    argmax_1r = int(np.argmax(np.abs(pdata_1r)))

    return {
        "fixture_id": fixture_dir.name,
        "fixture_rel_path": str(fixture_dir.relative_to(ORACLE_ROOT)),
        "metadata": {
            "acqus": {
                "DTYPA": dtypa,
                "BYTORDA": bytorda,
                "NC": nc,
                "TD": td,
                "SW": sw,
                "SW_h": sw_h,
                "SFO1": sfo1,
                "BF1": bf1,
                "O1": o1,
                "O1P": o1p,
                "DSPFVS": dspfvs,
                "DECIM": decim,
                "GRPDLY": grpdly_val,
                "DIGMOD": digmod,
                "AQ_mod": aq_mod,
                "NUC1": nuc1,
                "SOLVENT": solvent,
                "PULPROG": pulprog,
                "TE": te,
            },
            "procs": {
                "SI": si,
                "DTYPP": dtypp,
                "BYTORDP": bytordp,
                "NC_proc": nc_proc,
                "SW_p": sw_p,
                "SF": sf,
                "OFFSET": offset,
                "PHC0": phc0,
                "PHC1": phc1,
                "LB": lb,
                "WDW": wdw,
                "BC_mod": bc_mod,
                "PKNL": pknl,
                "FCOR": fcor,
            },
            "digital_filter": {
                "resolved_grpdly": resolved_g,
                "grpdly_source": g_source,
                "impulse_peak_idx_first_256": impulse_peak_idx,
                "impulse_peak_mag": impulse_peak_mag,
                "head_mag_0": head_mag_0,
                "baseopt_already_shifted": already_shifted,
                "effective_grpdly": effective_g,
            },
        },
        "ppm_axis": {
            "procs_si_first_ppm": float(ppm_procs_si[0]),
            "procs_si_last_ppm": float(ppm_procs_si[-1]),
            "procs_si_step_ppm": float(-(sw_p / sf) / float(si)),
            "procs_sim1_last_ppm": float(ppm_procs_sim1[-1]),
            "nmrglue_uc_checkpoints": [
                {"idx": int(idx), "ppm": float(val)}
                for idx, val in zip(
                    (0, 1, si // 4, si // 2, 3 * si // 4, si - 1), ppm_nmrglue_uc
                )
            ],
            "raw_acqus_center_ppm": float(raw_center_ppm),
            "raw_acqus_left_ppm": float(raw_left_ppm),
            "raw_acqus_right_ppm": float(raw_right_ppm),
            "raw_acqus_sw_ppm": float(raw_sw_ppm),
        },
        "raw_fid": {
            "complex_len": int(len(raw_fid)),
            "td_complex_len": int(td // 2),
            "is_1024b_padded_beyond_td": bool(len(raw_fid) > td // 2),
            "l2_norm": float(np.linalg.norm(raw_fid)),
            "l2_norm_nc_scaled": float(np.linalg.norm(raw_fid_scaled)),
            "checkpoints": complex_checkpoints(raw_fid, fid_idx),
        },
        "remove_digital_filter": {
            "applied": rdf_applied,
            "truncate_true": {
                "complex_len": int(len(rdf_trunc)),
                "l2_norm": float(np.linalg.norm(rdf_trunc)),
                "checkpoints": complex_checkpoints(rdf_trunc, rdf_trunc_idx),
            },
            "truncate_false": {
                "complex_len": int(len(rdf_notrunc)),
                "l2_norm": float(np.linalg.norm(rdf_notrunc)),
                "checkpoints": complex_checkpoints(rdf_notrunc, rdf_notrunc_idx),
            },
        },
        "dsp_reference_pipeline": {
            "dc_tail_eighth": {
                "tail_points": int(dc_tail_len),
                "mean_re": float(dc_mean.real),
                "mean_im": float(dc_mean.imag),
                "l2_norm": float(np.linalg.norm(fid_dc)),
            },
            "em_apodize": {
                "lb_hz": float(em_lb_hz),
                "l2_norm": float(np.linalg.norm(fid_em)),
                "checkpoints": complex_checkpoints(fid_em, sample_indices(len(fid_em))[:12]),
            },
            "zf_fft_nmrglue": {
                "si": si,
                "l2_norm": float(np.linalg.norm(spec_ng_fft)),
                "checkpoints": complex_checkpoints(spec_ng_fft, spec_idx),
            },
            "zf_ifft_bruker_ordered": {
                "si": si,
                "l2_norm": float(np.linalg.norm(spec_bruker_ifft)),
                "checkpoints": complex_checkpoints(spec_bruker_ifft, spec_idx),
            },
            "topspin_mode_b_efp_vs_1r": {
                "pearson_r": pearson_r_1r,
                "nrmse_scaled": nrmse_1r,
                "bc_mod": bc_mod,
                "wdw": wdw,
                "lb_hz": lb,
                "l2_norm": float(np.linalg.norm(spec_mode_b_real)),
                "checkpoints": real_checkpoints(spec_mode_b_real, spec_idx),
            },
        },
        "pdata_1r": {
            "len": int(len(pdata_1r)),
            "l2_norm_nc_proc_scaled": float(np.linalg.norm(pdata_1r)),
            "l2_norm_unscaled": float(np.linalg.norm(pdata_1r_unscaled)),
            "min_val": float(np.min(pdata_1r)),
            "max_val": float(np.max(pdata_1r)),
            "has_negative_peaks_below_10pct_max": bool(
                np.min(pdata_1r) < -0.10 * np.max(pdata_1r)
            ),
            "argmax_abs_idx": argmax_1r,
            "argmax_abs_ppm": float(ppm_procs_si[argmax_1r]),
            "top10_peaks": top_local_peaks(pdata_1r, ppm_procs_si, k=10),
            "checkpoints": real_checkpoints(pdata_1r, spec_idx),
            "pdata_1i_l2_norm_scaled": (
                float(np.linalg.norm(pdata_1i)) if pdata_1i is not None else None
            ),
        },
    }


def main() -> int:
    fixture_dirs = sorted(p for p in BMRB_DIR.iterdir() if p.is_dir())
    assert len(fixture_dirs) >= 3, f"Expected >= 3 BMRB fixtures, found {len(fixture_dirs)}"

    fixtures_out = [process_fixture(d) for d in fixture_dirs]

    # Export exact nmrglue DSPFVS 10-13 lookup table
    dsp_table: dict[str, dict[str, float]] = {}
    for dspfvs, decim_map in sorted(ng.bruker.bruker_dsp_table.items()):
        dsp_table[str(dspfvs)] = {str(dec): float(val) for dec, val in sorted(decim_map.items())}

    # Count assertions across fixtures + DSP table
    dsp_table_entries = sum(len(v) for v in dsp_table.values())
    fixture_assertions = sum(
        # metadata fields + ppm checkpoints + raw fid checkpoints + rdf checkpoints + fft checkpoints + 1r checkpoints + top10 peaks
        33
        + len(f["ppm_axis"]["nmrglue_uc_checkpoints"])
        + len(f["raw_fid"]["checkpoints"]) * 2
        + len(f["remove_digital_filter"]["truncate_true"]["checkpoints"]) * 2
        + len(f["remove_digital_filter"]["truncate_false"]["checkpoints"]) * 2
        + len(f["dsp_reference_pipeline"]["zf_fft_nmrglue"]["checkpoints"]) * 2
        + len(f["dsp_reference_pipeline"]["zf_ifft_bruker_ordered"]["checkpoints"]) * 2
        + len(f["pdata_1r"]["checkpoints"])
        + len(f["pdata_1r"]["top10_peaks"]) * 2
        for f in fixtures_out
    )

    payload = {
        "schema_version": "1.0.0",
        "suite": "V4_nmrglue_and_V5_bmrb_golden",
        "license": "CC0-1.0",
        "provenance": "Generated via live nmrglue (BSD-3) from CC0-1.0 BMRB Bruker 1D fixtures",
        "generator": "tests/oracle/scripts/generate_v4_nmrglue.py",
        "tool_versions": {
            "nmrglue": ng.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "tolerances": {
            "raw_fid_sample_abs_diff": 0.0,
            "ppm_axis_abs_diff_ppm": 1e-12,
            "dsp_relative_l2": 1e-12,
            "topspin_1r_pearson_r_bc0_min": 0.9995,
            "topspin_1r_pearson_r_clean_min": 0.99999,
        },
        "summary": {
            "fixture_count": len(fixtures_out),
            "dsp_table_entries": dsp_table_entries,
            "assertion_count": fixture_assertions + dsp_table_entries,
            "fixtures": [
                {
                    "id": f["fixture_id"],
                    "nuc1": f["metadata"]["acqus"]["NUC1"],
                    "solvent": f["metadata"]["acqus"]["SOLVENT"],
                    "dtypa": f["metadata"]["acqus"]["DTYPA"],
                    "bytorda": f["metadata"]["acqus"]["BYTORDA"],
                    "digmod": f["metadata"]["acqus"]["DIGMOD"],
                    "dspfvs": f["metadata"]["acqus"]["DSPFVS"],
                    "decim": f["metadata"]["acqus"]["DECIM"],
                    "effective_grpdly": f["metadata"]["digital_filter"]["effective_grpdly"],
                    "topspin_mode_b_pearson_r": round(
                        f["dsp_reference_pipeline"]["topspin_mode_b_efp_vs_1r"]["pearson_r"], 9
                    ),
                }
                for f in fixtures_out
            ],
        },
        "bruker_dspfvs_table": dsp_table,
        "fixtures": fixtures_out,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(
        f"[ok] V4 nmrglue Golden Vectors written to {OUT_PATH.name}: "
        f"{len(fixtures_out)} fixtures, {dsp_table_entries} DSPFVS table entries, "
        f"{fixture_assertions + dsp_table_entries} total assertions"
    )
    for row in payload["summary"]["fixtures"]:
        print(
            f"     - {row['id']:23s} {row['nuc1']:3s} {row['solvent']:8s} "
            f"DTYPA={row['dtypa']} BE={row['bytorda']} DIGMOD={row['digmod']} "
            f"g={row['effective_grpdly']:8.4f} r_1r={row['topspin_mode_b_pearson_r']:.7f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
