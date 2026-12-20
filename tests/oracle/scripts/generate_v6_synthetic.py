#!/usr/bin/env python3
"""Deterministic V6 Synthetic Ground-Truth 1D NMR Specification generator for BondSmith.

Generates `tests/oracle/golden/v6_synthetic_spec.json` with 120 analytical synthetic
1D NMR test cases covering:
  1. Phase recovery (PH0 / PH1 sweeps, 180-deg inversion & 90-deg dispersive traps)
  2. Bruker GRPDLY & baseopt (DIGMOD=3) double-shift traps (both shifted & unshifted)
  3. Broad glass/PTFE baseline humps + presat/WATERGATE huge water peaks
  4. Fulmer (2010) / Gottlieb (1997) solvent auto-referencing across 8 solvents + D2O(T) + IUPAC Xi
  5. DEPT-135 / APT mixed positive/negative peak polarity cases
  6. Low-SNR cases (SNR 5..30, Haar MAD noise floor & gated 4th-derivative check)
  7. Overlapping shoulders, Hoye multiplet trees, exact 2-spin ABq, 3-spin ABX strong coupling,
     and 13C satellite tagging

Every case specifies exact deterministic synthesis parameters AND exact analytical
ground truth (plus exact 2-spin/3-spin quantum spin Hamiltonian line lists for ABq/ABX),
so Rust `crates/verify-oracle` can synthesize each FID in pure Rust and verify every
DSP/analysis stage with zero external dependencies.

License: CC0-1.0 (100% clean-room mathematical specifications & public literature constants).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

ORACLE_ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ORACLE_ROOT / "golden" / "v6_synthetic_spec.json"

# Exact IUPAC Xi ratios (Harris et al. Pure Appl. Chem. 2001/2008)
IUPAC_XI_RATIOS = {
    "1H": 100.000000,
    "13C": 25.145020,
    "19F": 94.094011,
    "31P": 40.480742,
    "15N": 10.132912,
}

# Fulmer (2010) / Gottlieb (1997) reference constants
FULMER_SOLVENTS = {
    "CDCl3": {
        "1H_ppm": 7.26, "1H_mult": "s", "1H_j_hz": 0.0, "1H_water_ppm": 1.56,
        "13C_ppm": 77.16, "13C_mult": "t", "13C_j_hz": 32.0,
    },
    "DMSO-d6": {
        "1H_ppm": 2.50, "1H_mult": "quint", "1H_j_hz": 1.9, "1H_water_ppm": 3.33,
        "13C_ppm": 39.52, "13C_mult": "sept", "13C_j_hz": 21.0,
    },
    "CD3OD": {
        "1H_ppm": 3.31, "1H_mult": "quint", "1H_j_hz": 1.6, "1H_water_ppm": 4.87,
        "13C_ppm": 49.00, "13C_mult": "sept", "13C_j_hz": 21.4,
    },
    "D2O": {
        "1H_ppm": 4.79, "1H_mult": "s", "1H_j_hz": 0.0, "1H_water_ppm": 4.79,
        "13C_ppm": None, "13C_mult": None, "13C_j_hz": None,
    },
    "Acetone-d6": {
        "1H_ppm": 2.05, "1H_mult": "quint", "1H_j_hz": 2.2, "1H_water_ppm": 2.84,
        "13C_ppm": 29.84, "13C_mult": "sept", "13C_j_hz": 19.5,
    },
    "C6D6": {
        "1H_ppm": 7.16, "1H_mult": "s", "1H_j_hz": 0.0, "1H_water_ppm": 0.40,
        "13C_ppm": 128.06, "13C_mult": "t", "13C_j_hz": 24.3,
    },
    "CD2Cl2": {
        "1H_ppm": 5.32, "1H_mult": "t", "1H_j_hz": 1.1, "1H_water_ppm": 1.52,
        "13C_ppm": 53.84, "13C_mult": "quint", "13C_j_hz": 27.2,
    },
    "CD3CN": {
        "1H_ppm": 1.94, "1H_mult": "quint", "1H_j_hz": 2.5, "1H_water_ppm": 2.13,
        "13C_ppm": 1.32, "13C_mult": "sept", "13C_j_hz": 21.0,
    },
}


def d2o_hod_ppm(temp_k: float) -> float:
    t_c = temp_k - 273.15
    return round(5.060 - 0.0122 * t_c + 2.11e-5 * (t_c ** 2), 6)


def expand_multiplet_lines(
    center_ppm: float,
    sfo1_mhz: float,
    total_area: float,
    fwhm_hz: float,
    j_list_hz: list[float],
    kind: str = "binomial",
    role: str = "compound",
) -> list[dict[str, Any]]:
    """Expand a first-order multiplet (or deuterium spin-1 multiplet) into Lorentzian lines."""
    lines = [(0.0, 1.0)]
    if kind == "binomial":
        for j in j_list_hz:
            nxt = []
            for df, w in lines:
                nxt.append((df - 0.5 * j, 0.5 * w))
                nxt.append((df + 0.5 * j, 0.5 * w))
            lines = nxt
    elif kind == "deuterium_triplet":
        # 1:1:1 triplet (I=1 single D, e.g. CDCl3 13C)
        j = j_list_hz[0]
        lines = [(-j, 1.0 / 3.0), (0.0, 1.0 / 3.0), (j, 1.0 / 3.0)]
    elif kind == "deuterium_quintet":
        # 1:2:3:2:1 quintet (two I=1 D, e.g. CHD2 in DMSO-d6 / CD3OD / Acetone-d6 1H)
        j = j_list_hz[0]
        weights = [1, 2, 3, 2, 1]
        s = float(sum(weights))
        lines = [((idx - 2) * j, w / s) for idx, w in enumerate(weights)]
    elif kind == "deuterium_septet":
        # 1:3:6:7:6:3:1 septet (three I=1 D, e.g. CD3 in DMSO-d6 / CD3OD 13C)
        j = j_list_hz[0]
        weights = [1, 3, 6, 7, 6, 3, 1]
        s = float(sum(weights))
        lines = [((idx - 3) * j, w / s) for idx, w in enumerate(weights)]
    else:
        raise ValueError(f"Unknown multiplet kind: {kind}")

    # Merge coincident lines within 1e-9 Hz
    merged: dict[int, list[float]] = {}
    for df, w in lines:
        key = int(round(df * 1e6))
        if key not in merged:
            merged[key] = [df, 0.0]
        merged[key][1] += w

    out = []
    for _, (df_hz, w) in sorted(merged.items(), reverse=True):
        ppm = center_ppm + df_hz / sfo1_mhz
        out.append(
            {
                "ppm": round(ppm, 9),
                "offset_hz_from_center": round(df_hz, 6),
                "area": round(total_area * w, 9),
                "fwhm_hz": round(fwhm_hz, 6),
                "lorentzian_frac": 1.0,
                "role": role,
            }
        )
    return out


def solve_ab_quartet_exact(
    nu_a_hz: float, nu_b_hz: float, j_ab_hz: float, sfo1_mhz: float, fwhm_hz: float = 1.0
) -> list[dict[str, Any]]:
    """Exact analytical 2-spin AB quantum Hamiltonian transitions."""
    avg = 0.5 * (nu_a_hz + nu_b_hz)
    dv = abs(nu_a_hz - nu_b_hz)
    c = 0.5 * math.sqrt(dv * dv + j_ab_hz * j_ab_hz)
    # 4 lines: outer pair at avg +/- (c + J/2), inner pair at avg +/- (c - J/2)
    freqs = [
        avg + c + 0.5 * j_ab_hz,
        avg + c - 0.5 * j_ab_hz,
        avg - c + 0.5 * j_ab_hz,
        avg - c - 0.5 * j_ab_hz,
    ]
    sin_2theta = j_ab_hz / (2.0 * c)
    # Relative intensities (normalized so sum = 2.0 protons)
    i_outer = 0.5 * (1.0 - sin_2theta)
    i_inner = 0.5 * (1.0 + sin_2theta)
    intens = [i_outer, i_inner, i_inner, i_outer]
    return [
        {
            "ppm": round(f / sfo1_mhz, 9),
            "freq_hz": round(f, 6),
            "area": round(a, 9),
            "fwhm_hz": round(fwhm_hz, 6),
            "lorentzian_frac": 1.0,
            "role": "compound_abq",
        }
        for f, a in zip(freqs, intens)
    ]


def solve_spin_hamiltonian(
    freqs_hz: list[float],
    j_matrix_hz: list[tuple[int, int, float]],
    sfo1_mhz: float,
    fwhm_hz: float = 1.0,
    role: str = "compound_abx",
) -> list[dict[str, Any]]:
    """Exact 2^N x 2^N nuclear spin Hamiltonian diagonalization (N <= 6)."""
    n = len(freqs_hz)
    dim = 1 << n
    # Pauli/spin-1/2 operators
    iz_ops = []
    ip_ops = []
    im_ops = []
    sz = np.array([[0.5, 0.0], [0.0, -0.5]], dtype=np.float64)
    sp = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.float64)
    sm = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    eye2 = np.eye(2, dtype=np.float64)

    for q in range(n):
        iz = np.array([[1.0]])
        ip = np.array([[1.0]])
        im = np.array([[1.0]])
        for k in range(n):
            iz = np.kron(iz, sz if k == q else eye2)
            ip = np.kron(ip, sp if k == q else eye2)
            im = np.kron(im, sm if k == q else eye2)
        iz_ops.append(iz)
        ip_ops.append(ip)
        im_ops.append(im)

    H = np.zeros((dim, dim), dtype=np.float64)
    for i, nu in enumerate(freqs_hz):
        H -= nu * iz_ops[i]
    for i, j, j_val in j_matrix_hz:
        H += j_val * (
            iz_ops[i] @ iz_ops[j]
            + 0.5 * (ip_ops[i] @ im_ops[j] + im_ops[i] @ ip_ops[j])
        )

    evals, evecs = np.linalg.eigh(H)
    f_plus = sum(ip_ops)
    trans = evecs.T @ f_plus @ evecs

    lines = []
    for a in range(dim):
        for b in range(dim):
            amp = float(trans[a, b] ** 2)
            if amp > 1e-6:
                # Transition frequency (Hz): E_b - E_a (matches -nu * Iz convention)
                freq = float(evals[b] - evals[a])
                lines.append((freq, amp))

    # Normalize total intensity to N protons
    tot = sum(a for _, a in lines)
    scale = float(n) / tot
    lines.sort(key=lambda x: -x[0])
    return [
        {
            "ppm": round(f / sfo1_mhz, 9),
            "freq_hz": round(f, 6),
            "area": round(a * scale, 9),
            "fwhm_hz": round(fwhm_hz, 6),
            "lorentzian_frac": 1.0,
            "role": role,
        }
        for f, a in lines
    ]


def synthesize_fid_reference(case: dict[str, Any]) -> dict[str, Any]:
    """Synthesize the exact noise-free analytical FID for verification checkpoints.

    Exact time-domain convention (matching Bruker IFFT ordering where k=0 is highest ppm):
      x[n] = sum_m A_m * exp(i * (2*pi * f_rel_m * t_n + phi_m)) * exp(-pi * fwhm_m * t_n)
    where:
      t_n = (n - effective_delay) / sw_hz  (for n >= 0; with causal digital filter ramp if unshifted delay > 0)
      f_rel_m = (ppm_m - center_ppm) * sfo1_mhz  (Hz relative to carrier)
    """
    td = int(case["td_complex"])
    sw_hz = float(case["sw_hz"])
    sfo1 = float(case["sfo1_mhz"])
    center_ppm = float(case["center_ppm"])
    ph0_rad = math.radians(float(case["ph0_deg"]))
    ph1_rad = math.radians(float(case["ph1_deg"]))
    pivot_ppm = float(case["pivot_ppm"])
    sw_ppm = sw_hz / sfo1
    offset_ppm = center_ppm + 0.5 * sw_ppm

    # Physical delay in the FID (0 if baseopt already shifted or analog DIGMOD=0)
    phys_delay = 0.0 if case["baseopt_already_shifted"] else float(case["grpdly"])
    n = np.arange(td, dtype=np.float64)
    t = (n - phys_delay) / sw_hz

    fid = np.zeros(td, dtype=np.complex128)
    for line in case["lines"]:
        ppm = float(line["ppm"])
        area = float(line["area"])
        fwhm = float(line["fwhm_hz"])
        f_rel_hz = (ppm - center_ppm) * sfo1
        # First-order phase at this frequency relative to pivot:
        frac = (offset_ppm - ppm) / sw_ppm
        pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm
        phi = ph0_rad + ph1_rad * (frac - pivot_frac)
        # Note: Bruker IFFT convention: X[k] = sum x[n] exp(+i 2pi k n / N) peaks at f_rel when x[n] ~ exp(-i 2pi f_rel t)
        # Wait: let's match standard exp(-i 2pi f_rel t) so fftshift(ifft(x))*N puts +f_rel on left (high ppm)!
        # Let's double-check: if x[n] = exp(-i 2pi f0 t), IFFT[m] = sum exp(-i 2pi f0 n/sw + i 2pi m n/N) peaks at m/N = +f0/sw.
        # After fftshift, m/N in [-0.5, 0.5) runs left-to-right from -0.5 to +0.5 -> wait:
        # In Bruker (verified in V4!), left edge k=0 is HIGHEST ppm (+SW/2), so m_shifted = k - SI/2 = -SI/2 at k=0!
        # Thus a positive frequency (+f_rel) at k < SI/2 needs m/N = -f_rel/sw => x[n] ~ exp(+i * 2*pi * f_rel * t)!
        # Wait: if x[n] = exp(+i 2pi f_rel t), then IFFT[m] = sum exp(+i 2pi (f_rel/sw + m/N) n) peaks at m/N = -f_rel/sw!
        # Since fftshift puts m/N = -0.5 at k=0 (highest ppm!), m/N = -f_rel/sw lands at k = SI*(0.5 - f_rel/sw),
        # which corresponds to ppm = center_ppm + f_rel/sfo1 = offset_ppm - (k/SI)*sw_ppm! EXACT MATCH!
        env = np.exp(-np.pi * fwhm * np.where(t >= 0.0, t, -4.0 * t))
        fid += area * env * np.exp(1j * (2.0 * np.pi * f_rel_hz * t + phi))

    # Add broad time-domain baseline distortion if specified (fast-decaying broad Lorentzian humps)
    for hump in case.get("baseline_humps", []):
        h_ppm = float(hump["center_ppm"])
        h_area = float(hump["area"])
        h_fwhm = float(hump["fwhm_hz"])
        f_rel_hz = (h_ppm - center_ppm) * sfo1
        env = np.exp(-np.pi * h_fwhm * np.where(t >= 0.0, t, -4.0 * t))
        fid += h_area * env * np.exp(1j * (2.0 * np.pi * f_rel_hz * t + ph0_rad))

    # Add deterministic Gaussian complex noise if noise_sigma > 0
    sigma = float(case["noise_sigma"])
    if sigma > 0.0:
        rng = np.random.default_rng(int(case["seed"]))
        noise = rng.normal(0.0, sigma, size=td) + 1j * rng.normal(0.0, sigma, size=td)
        fid_noisy = fid + noise
    else:
        fid_noisy = fid

    first_256 = np.abs(fid_noisy[: min(256, td)])
    impulse_idx = int(np.argmax(first_256))
    return {
        "clean_fid_l2_norm": float(np.linalg.norm(fid)),
        "noisy_fid_l2_norm": float(np.linalg.norm(fid_noisy)),
        "impulse_peak_idx_first_256": impulse_idx,
        "fid_head_checkpoints": [
            {"idx": int(i), "re": float(fid[i].real), "im": float(fid[i].imag)}
            for i in (0, 1, 2, 16, 64, 68, 76, 128)
            if i < td
        ],
    }


def make_base_case(
    case_id: str,
    category: str,
    description: str,
    *,
    seed: int,
    nucleus: str = "1H",
    sfo1_mhz: float = 500.0,
    sw_ppm: float = 12.0,
    center_ppm: float = 5.0,
    td_complex: int = 8192,
    si: int = 16384,
    solvent: str = "CDCl3",
    temp_k: float = 298.15,
    pulprog: str = "zg30",
    digmod: int = 1,
    grpdly: float = 0.0,
    baseopt_already_shifted: bool = False,
    ph0_deg: float = 0.0,
    ph1_deg: float = 0.0,
    pivot_ppm: float | None = None,
    noise_sigma: float = 0.0,
    lines: list[dict[str, Any]] | None = None,
    baseline_humps: list[dict[str, Any]] | None = None,
    ground_truth: dict[str, Any] | None = None,
) -> dict[str, Any]:
    sw_hz = sw_ppm * sfo1_mhz
    offset_ppm = center_ppm + 0.5 * sw_ppm
    case = {
        "id": case_id,
        "category": category,
        "description": description,
        "seed": seed,
        "nucleus": nucleus,
        "sfo1_mhz": sfo1_mhz,
        "sw_ppm": sw_ppm,
        "sw_hz": round(sw_hz, 6),
        "center_ppm": center_ppm,
        "offset_ppm": round(offset_ppm, 6),
        "td_complex": td_complex,
        "si": si,
        "solvent": solvent,
        "temp_k": temp_k,
        "pulprog": pulprog,
        "digmod": digmod,
        "grpdly": grpdly,
        "baseopt_already_shifted": baseopt_already_shifted,
        "ph0_deg": ph0_deg,
        "ph1_deg": ph1_deg,
        "pivot_ppm": offset_ppm if pivot_ppm is None else pivot_ppm,
        "noise_sigma": noise_sigma,
        "lines": lines or [],
        "baseline_humps": baseline_humps or [],
        "ground_truth": ground_truth or {},
    }
    case["reference_checkpoints"] = synthesize_fid_reference(case)
    return case


def build_all_cases() -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []
    cid = 1

    def next_id(prefix: str) -> str:
        nonlocal cid
        s = f"v6_{cid:03d}_{prefix}"
        cid += 1
        return s

    # --- 1. Phase Recovery Sweeps (24 cases) ---
    phase_grid = [
        (0.0, 0.0), (15.0, 0.0), (45.0, 0.0), (90.0, 0.0), (135.0, 0.0), (180.0, 0.0),
        (225.0, 0.0), (270.0, 0.0), (315.0, 0.0), (-60.0, 0.0), (-142.5, 0.0), (179.5, 0.0),
        (25.0, 30.0), (-40.0, -45.0), (110.0, 75.0), (-125.0, 120.0),
        (180.0, -90.0), (88.0, 160.0), (-175.0, -150.0), (52.3, -68.7),
        (14.5, 22.0), (-82.0, 95.0), (165.0, -110.0), (205.0, 48.0),
    ]
    for idx, (ph0, ph1) in enumerate(phase_grid):
        is_13c = idx >= 20
        nuc = "13C" if is_13c else "1H"
        sfo1 = 125.76 if is_13c else (400.13 if idx % 2 == 0 else 600.13)
        sw_ppm = 220.0 if is_13c else 12.0
        center = 100.0 if is_13c else 5.0
        if is_13c:
            lines = (
                expand_multiplet_lines(170.5, sfo1, 1.0, 1.5, [], role="compound")
                + expand_multiplet_lines(128.4, sfo1, 2.0, 1.4, [], role="compound")
                + expand_multiplet_lines(77.16, sfo1, 1.5, 1.5, [32.0], kind="deuterium_triplet", role="solvent")
                + expand_multiplet_lines(42.3, sfo1, 1.2, 1.3, [], role="compound")
                + expand_multiplet_lines(14.2, sfo1, 1.0, 1.2, [], role="compound")
            )
        else:
            lines = (
                expand_multiplet_lines(7.35, sfo1, 2.0, 1.0, [7.8], role="compound")
                + expand_multiplet_lines(5.20, sfo1, 1.0, 1.1, [10.2, 4.1], role="compound")
                + expand_multiplet_lines(3.75, sfo1, 3.0, 0.9, [], role="compound")
                + expand_multiplet_lines(1.25, sfo1, 3.0, 1.0, [7.1, 7.1], role="compound")
            )
        cases.append(
            make_base_case(
                next_id(f"phase_{nuc}"),
                "phase_recovery",
                f"Auto-phase recovery ({nuc}, PH0={ph0} deg, PH1={ph1} deg)",
                seed=1000 + idx,
                nucleus=nuc,
                sfo1_mhz=sfo1,
                sw_ppm=sw_ppm,
                center_ppm=center,
                ph0_deg=ph0,
                ph1_deg=ph1,
                noise_sigma=0.005,
                lines=lines,
                ground_truth={
                    "expected_ph0_deg": ph0,
                    "expected_ph1_deg": ph1,
                    "tol_ph0_deg": 1.0,
                    "tol_ph1_deg": 3.0,
                    "all_peaks_positive": True,
                },
            )
        )

    # --- 2. GRPDLY & baseopt (DIGMOD=3) Double-Shift Traps (16 cases) ---
    grpdly_specs = [
        # (digmod, grpdly, already_shifted, label)
        (1, 67.985595703125, False, "dspfvs20_grpdly_67_9856"),
        (1, 70.166666666667, False, "dspfvs12_decim24_70_1667"),
        (1, 59.083333333333, False, "dspfvs10_decim6_59_0833"),
        (1, 44.75, False, "dspfvs10_decim2_44_75"),
        (1, 72.75, False, "dspfvs11_decim32_72_75"),
        (1, 2.9375, False, "dspfvs13_decim8_2_9375"),
        (1, 76.0, False, "dspfvs21_grpdly_76_0"),
        (1, 68.5625, False, "dspfvs10_decim8_68_5625"),
        # baseopt DIGMOD=3 trap A: hardware ALREADY shifted FID to t=0 despite GRPDLY>0 in acqus!
        (3, 67.9842376708984, True, "baseopt_already_shifted_67_98"),
        (3, 76.0, True, "baseopt_already_shifted_76_0"),
        (3, 70.166666666667, True, "baseopt_already_shifted_70_17"),
        (3, 46.0, True, "baseopt_already_shifted_46_0"),
        # baseopt DIGMOD=3 trap B: DIGMOD=3 with GRPDLY>0 AND FID STILL shifted (like BMRB bmse012583!)
        (3, 76.0, False, "baseopt_still_delayed_76_0"),
        (3, 67.9842376708984, False, "baseopt_still_delayed_67_98"),
        # DIGMOD=0 analog
        (0, 0.0, False, "analog_digmod0_zero_delay"),
        (0, 0.0, False, "analog_digmod0_phased"),
    ]
    for idx, (digmod, grpdly, already_shifted, label) in enumerate(grpdly_specs):
        ph0 = 37.5 if idx == 15 else 0.0
        lines = (
            expand_multiplet_lines(7.26, 500.0, 1.0, 0.8, [], role="solvent")
            + expand_multiplet_lines(4.12, 500.0, 2.0, 0.9, [7.1, 7.1, 7.1], role="compound")
            + expand_multiplet_lines(2.05, 500.0, 3.0, 0.8, [], role="compound")
            + expand_multiplet_lines(1.26, 500.0, 3.0, 0.9, [7.1, 7.1], role="compound")
        )
        eff_g = 0.0 if (digmod == 0 or already_shifted) else grpdly
        cases.append(
            make_base_case(
                next_id(label),
                "grpdly_baseopt_trap",
                f"Digital filter guard: {label} (DIGMOD={digmod}, GRPDLY={grpdly}, already_shifted={already_shifted})",
                seed=2000 + idx,
                sfo1_mhz=500.0,
                sw_ppm=12.0,
                center_ppm=5.0,
                digmod=digmod,
                grpdly=grpdly,
                baseopt_already_shifted=already_shifted,
                ph0_deg=ph0,
                noise_sigma=0.002,
                lines=lines,
                ground_truth={
                    "expected_baseopt_already_shifted": already_shifted,
                    "expected_effective_grpdly": eff_g,
                    "expected_peak_ppms": [7.26, 4.12, 2.05, 1.26],
                    "tol_ppm": 0.002,
                    "tol_ph0_deg": 1.0,
                },
            )
        )

    # --- 3. Broad Baseline Humps + Presat / WATERGATE Water Peaks (18 cases) ---
    # 10 broad probe-hump + phase cases, 8 huge water presat/WATERGATE cases
    for idx in range(10):
        ph0 = [-45.0, 62.0, 130.0, -110.0, 22.0, 175.0, -88.0, 40.0, 15.0, -155.0][idx]
        ph1 = [18.0, -35.0, 42.0, -60.0, 25.0, -15.0, 55.0, -28.0, 80.0, -40.0][idx]
        hump_fwhm = 350.0 + 90.0 * idx
        hump_area = 25.0 + 15.0 * idx
        hump_ppm = 4.5 + 0.3 * (idx - 5)
        lines = (
            expand_multiplet_lines(7.45, 500.0, 2.0, 1.1, [8.0], role="compound")
            + expand_multiplet_lines(6.85, 500.0, 2.0, 1.1, [8.0], role="compound")
            + expand_multiplet_lines(3.82, 500.0, 3.0, 0.9, [], role="compound")
            + expand_multiplet_lines(2.35, 500.0, 3.0, 1.0, [], role="compound")
        )
        humps = [{"center_ppm": round(hump_ppm, 3), "area": hump_area, "fwhm_hz": hump_fwhm}]
        if idx % 2 == 1:
            humps.append({"center_ppm": 1.8, "area": 0.6 * hump_area, "fwhm_hz": hump_fwhm * 0.8})
        cases.append(
            make_base_case(
                next_id(f"baseline_hump_{idx+1}"),
                "baseline_hump_and_presat",
                f"Broad baseline hump ({hump_fwhm:.0f} Hz) + high-pass ACME + arPLS baseline",
                seed=3000 + idx,
                ph0_deg=ph0,
                ph1_deg=ph1,
                noise_sigma=0.004,
                lines=lines,
                baseline_humps=humps,
                ground_truth={
                    "expected_ph0_deg": ph0,
                    "expected_ph1_deg": ph1,
                    "tol_ph0_deg": 2.0,
                    "tol_ph1_deg": 5.0,
                    "expected_relative_integrals": [2.0, 2.0, 3.0, 3.0],
                    "tol_integral_rel": 0.05,
                    "requires_highpass_acme": True,
                },
            )
        )

    presat_progs = ["zgesgp", "noesygppr1d", "zgpr", "zgcppr", "zgesgp", "noesygppr1d", "zgesgp", "noesygppr1d"]
    for idx, pprog in enumerate(presat_progs):
        water_amp = [60.0, 120.0, 250.0, 500.0, 100.0, 200.0, 350.0, 450.0][idx]
        ph0 = [32.0, -74.0, 118.0, -140.0, 55.0, -25.0, 165.0, -95.0][idx]
        ph1 = [15.0, -22.0, 35.0, -40.0, 12.0, -30.0, 20.0, -18.0][idx]
        lines = (
            expand_multiplet_lines(7.80, 500.0, 2.0, 1.0, [7.5], role="compound")
            + expand_multiplet_lines(4.79, 500.0, water_amp, 8.0 + idx * 2.0, [], role="water_presat")
            + expand_multiplet_lines(3.55, 500.0, 2.0, 1.1, [6.8, 6.8], role="compound")
            + expand_multiplet_lines(1.48, 500.0, 3.0, 1.0, [7.2], role="compound")
        )
        # Distorted broad water wings
        humps = [{"center_ppm": 4.79, "area": water_amp * 0.4, "fwhm_hz": 120.0}]
        cases.append(
            make_base_case(
                next_id(f"presat_water_{pprog}_{idx+1}"),
                "baseline_hump_and_presat",
                f"Aqueous presat/WATERGATE ({pprog}) with {water_amp:.0f}x water peak at 4.79 ppm",
                seed=3100 + idx,
                solvent="D2O",
                pulprog=pprog,
                ph0_deg=ph0,
                ph1_deg=ph1,
                noise_sigma=0.005,
                lines=lines,
                baseline_humps=humps,
                ground_truth={
                    "expected_ph0_deg": ph0,
                    "expected_ph1_deg": ph1,
                    "tol_ph0_deg": 2.0,
                    "tol_ph1_deg": 5.0,
                    "water_mask_ppm": [3.99, 5.59],
                    "expected_water_mask_halfwidth_ppm": 0.8,
                },
            )
        )

    # --- 4. Fulmer (2010) / Gottlieb (1997) Solvent Referencing + D2O(T) + IUPAC Xi (20 cases) ---
    solvent_1h_cases = [
        ("CDCl3", +0.18, "s", 0.0),
        ("CDCl3", -0.27, "s", 0.0),
        ("DMSO-d6", +0.22, "quint", 1.9),
        ("DMSO-d6", -0.31, "quint", 1.9),
        ("CD3OD", +0.15, "quint", 1.6),
        ("CD3OD", -0.24, "quint", 1.6),
        ("Acetone-d6", +0.29, "quint", 2.2),
        ("C6D6", -0.19, "s", 0.0),
        ("CD2Cl2", +0.34, "t", 1.1),
        ("CD3CN", -0.21, "quint", 2.5),
    ]
    for idx, (solv, shift_err, mult, j_hd) in enumerate(solvent_1h_cases):
        true_ref = FULMER_SOLVENTS[solv]["1H_ppm"]
        obs_solv = true_ref + shift_err
        kind_map = {"s": "binomial", "t": "deuterium_triplet", "quint": "deuterium_quintet"}
        j_arg = [] if mult == "s" else [j_hd]
        # Place solvent residual peak + distractor compound peaks well away (and one 0.65 ppm away!)
        lines = (
            expand_multiplet_lines(obs_solv, 500.0, 2.5, 0.7, j_arg, kind=kind_map[mult], role="solvent")
            + expand_multiplet_lines(obs_solv + 0.72, 500.0, 3.0, 1.0, [7.5], role="compound")
            + expand_multiplet_lines(1.15 + shift_err, 500.0, 3.0, 1.0, [7.0, 7.0], role="compound")
        )
        cases.append(
            make_base_case(
                next_id(f"fulmer_1H_{solv.replace('-', '_')}_{idx+1}"),
                "solvent_referencing",
                f"Fulmer 1H auto-ref in {solv} (true={true_ref} ppm, initial offset={shift_err:+.2f} ppm)",
                seed=4000 + idx,
                nucleus="1H",
                solvent=solv,
                td_complex=16384,
                si=32768,
                noise_sigma=0.002,
                lines=lines,
                ground_truth={
                    "solvent": solv,
                    "expected_ref_ppm": true_ref,
                    "initial_solvent_ppm": round(obs_solv, 6),
                    "expected_delta_shift_ppm": round(-shift_err, 6),
                    "expected_multiplet": mult,
                    "tol_ppm": 0.002,
                },
            )
        )

    # 4 D2O temperature-corrected HOD cases
    for idx, (temp_k, shift_err) in enumerate([(293.15, +0.16), (298.15, -0.22), (303.15, +0.25), (310.15, -0.18)]):
        true_hod = d2o_hod_ppm(temp_k)
        obs_hod = true_hod + shift_err
        lines = (
            expand_multiplet_lines(obs_hod, 500.0, 8.0, 1.5, [], role="solvent")
            + expand_multiplet_lines(3.25 + shift_err, 500.0, 2.0, 1.0, [6.5, 6.5], role="compound")
            + expand_multiplet_lines(1.90 + shift_err, 500.0, 3.0, 0.9, [], role="compound")
        )
        cases.append(
            make_base_case(
                next_id(f"fulmer_D2O_T{int(round(temp_k))}K"),
                "solvent_referencing",
                f"D2O temperature-corrected HOD auto-ref at T={temp_k:.2f} K (true={true_hod:.4f} ppm)",
                seed=4100 + idx,
                nucleus="1H",
                solvent="D2O",
                temp_k=temp_k,
                noise_sigma=0.002,
                lines=lines,
                ground_truth={
                    "solvent": "D2O",
                    "temp_k": temp_k,
                    "expected_ref_ppm": true_hod,
                    "expected_delta_shift_ppm": round(-shift_err, 6),
                    "tol_ppm": 0.002,
                },
            )
        )

    # 6 13C solvent multiplet-verified referencing cases (CDCl3 1:1:1 triplet, DMSO-d6 septet, etc.)
    solvent_13c_cases = [
        ("CDCl3", +1.45, "deuterium_triplet", 32.0),
        ("CDCl3", -1.80, "deuterium_triplet", 32.0),
        ("DMSO-d6", +1.20, "deuterium_septet", 21.0),
        ("CD3OD", -1.55, "deuterium_septet", 21.4),
        ("Acetone-d6", +1.10, "deuterium_septet", 19.5),
        ("C6D6", -1.35, "deuterium_triplet", 24.3),
    ]
    for idx, (solv, shift_err, kind, j_cd) in enumerate(solvent_13c_cases):
        true_ref = FULMER_SOLVENTS[solv]["13C_ppm"]
        obs_solv = true_ref + shift_err
        sfo1 = 125.76
        lines = (
            expand_multiplet_lines(obs_solv, sfo1, 6.0, 1.5, [j_cd], kind=kind, role="solvent")
            # Nearby singlet compound peak within 1.5 ppm to test triplet/septet pattern verification!
            + expand_multiplet_lines(obs_solv + 2.2, sfo1, 3.0, 1.2, [], role="compound")
            + expand_multiplet_lines(168.4 + shift_err, sfo1, 1.5, 1.2, [], role="compound")
            + expand_multiplet_lines(21.5 + shift_err, sfo1, 2.5, 1.2, [], role="compound")
        )
        cases.append(
            make_base_case(
                next_id(f"fulmer_13C_{solv.replace('-', '_')}_{idx+1}"),
                "solvent_referencing",
                f"Fulmer 13C multiplet-verified auto-ref in {solv} (true={true_ref} ppm, offset={shift_err:+.2f} ppm)",
                seed=4200 + idx,
                nucleus="13C",
                sfo1_mhz=sfo1,
                sw_ppm=220.0,
                center_ppm=100.0,
                td_complex=16384,
                si=32768,
                solvent=solv,
                noise_sigma=0.003,
                lines=lines,
                ground_truth={
                    "solvent": solv,
                    "expected_ref_ppm": true_ref,
                    "expected_delta_shift_ppm": round(-shift_err, 6),
                    "expected_j_cd_hz": j_cd,
                    "tol_ppm": 0.02,
                    "iupac_xi_ratios": IUPAC_XI_RATIOS,
                },
            )
        )

    # --- 5. Sign-Invariant DEPT-135 / APT Mixed-Polarity Cases (10 cases) ---
    dept_phases = [
        (0.0, 0.0), (42.0, -18.0), (95.0, 35.0), (145.0, -60.0), (180.0, 0.0),
        (-55.0, 48.0), (-128.0, -72.0), (210.0, 25.0), (77.5, -90.0), (-15.0, 110.0),
    ]
    for idx, (ph0, ph1) in enumerate(dept_phases):
        sfo1 = 125.76
        # Positive CH/CH3 peaks and negative CH2 peaks!
        peaks_spec = [
            (132.4, +2.0, "CH"),
            (128.1, +2.5, "CH"),
            (64.5, -2.2, "CH2"),
            (48.2, +1.8, "CH"),
            (34.7, -2.4, "CH2"),
            (26.1, -1.9, "CH2"),
            (14.3, +3.0, "CH3"),
        ]
        lines = []
        for ppm, amp, kind_lbl in peaks_spec:
            lines.extend(expand_multiplet_lines(ppm, sfo1, amp, 1.4, [], role=f"dept_{kind_lbl}"))
        cases.append(
            make_base_case(
                next_id(f"dept135_polarity_{idx+1}"),
                "dept135_polarity",
                f"DEPT-135 sign-invariant phasing & polarity check (PH0={ph0}, PH1={ph1})",
                seed=5000 + idx,
                nucleus="13C",
                sfo1_mhz=sfo1,
                sw_ppm=200.0,
                center_ppm=90.0,
                pulprog="deptsp135" if idx % 2 == 0 else "apt",
                ph0_deg=ph0,
                ph1_deg=ph1,
                noise_sigma=0.004,
                lines=lines,
                ground_truth={
                    "expected_ph0_deg": ph0,
                    "expected_ph1_deg": ph1,
                    "tol_ph0_deg": 2.0,
                    "tol_ph1_deg": 5.0,
                    "expected_polarities": [
                        {"ppm": p, "sign": +1 if a > 0 else -1, "group": g}
                        for p, a, g in peaks_spec
                    ],
                    "requires_wing_symmetry_phaser": True,
                },
            )
        )

    # --- 6. Low-SNR Cases (14 cases, SNR = 5 .. 30) ---
    snr_targets = [5, 6, 8, 10, 12, 14, 15, 18, 20, 22, 25, 28, 30, 8]
    for idx, snr in enumerate(snr_targets):
        # For a Lorentzian peak of area A and FWHM Gamma, discrete peak height in FFT is roughly:
        # H_peak ~ A * (sw_hz / (pi * Gamma)) ... calibrated directly so peak_height / freq_sigma ≈ snr!
        # Let's compute exact time-domain noise sigma so frequency-domain noise sigma matches target SNR cleanly.
        sfo1 = 500.0
        sw_ppm = 12.0
        sw_hz = sw_ppm * sfo1
        td = 8192
        si = 16384
        fwhm = 1.2
        area = 1.0
        # Exact unscaled FFT peak height of x[n] = A * exp(-pi*fwhm*n/sw_hz): sum_n = A / (1 - exp(-pi*fwhm/sw_hz))
        peak_h = area / (1.0 - math.exp(-math.pi * fwhm / sw_hz))
        # Real spectrum noise std after FFT of complex white noise (std=sigma per Re/Im) over td points:
        # Var(Re(sum_{n=0}^{td-1} z_n e^{i...})) = td * sigma^2  => freq_sigma = sqrt(td) * sigma
        freq_sigma_target = peak_h / float(snr)
        td_noise_sigma = freq_sigma_target / math.sqrt(float(td))
        ph0 = 0.0 if idx < 10 else [25.0, -40.0, 60.0, -15.0][idx - 10]
        lines = (
            expand_multiplet_lines(7.40, sfo1, 1.0, fwhm, [], role="compound")
            + expand_multiplet_lines(4.20, sfo1, 1.5, fwhm, [7.0], role="compound")
            + expand_multiplet_lines(1.30, sfo1, 2.0, fwhm, [], role="compound")
        )
        cases.append(
            make_base_case(
                next_id(f"low_snr_{snr}_{idx+1}"),
                "low_snr",
                f"Low-SNR 1H spectrum (target peak SNR={snr}, gated 4th-deriv & Haar MAD noise check)",
                seed=6000 + idx,
                sfo1_mhz=sfo1,
                sw_ppm=sw_ppm,
                center_ppm=5.0,
                td_complex=td,
                si=si,
                ph0_deg=ph0,
                noise_sigma=round(td_noise_sigma, 8),
                lines=lines,
                ground_truth={
                    "target_min_peak_snr": snr,
                    "expected_freq_noise_sigma": round(freq_sigma_target, 6),
                    "expected_peak_ppms": [7.40, 4.20, 1.30],
                    "fourth_deriv_shoulder_gate_snr": 15.0,
                    "should_suppress_4th_deriv_shoulders": bool(snr < 15),
                },
            )
        )

    # --- 7. Deconvolution Shoulders, Hoye Multiplets, Exact ABq, ABX Strong Coupling & 13C Satellites (18 cases) ---
    # 7a. Overlapping 2-peak shoulders (4 cases)
    for idx, (sep_mult, ratio) in enumerate([(1.2, 0.5), (1.5, 0.4), (1.5, 1.0), (2.0, 0.3)]):
        sfo1 = 500.0
        fwhm = 1.5
        sep_hz = sep_mult * fwhm
        c1 = 5.00
        c2 = c1 - sep_hz / sfo1
        lines = (
            expand_multiplet_lines(c1, sfo1, 1.0, fwhm, [], role="compound")
            + expand_multiplet_lines(c2, sfo1, ratio, fwhm, [], role="compound")
        )
        cases.append(
            make_base_case(
                next_id(f"shoulder_sep_{str(sep_mult).replace('.', 'p')}g"),
                "deconv_and_multiplet",
                f"Overlapping 2-peak shoulder (sep={sep_mult}*FWHM={sep_hz:.2f} Hz, area ratio 1:{ratio})",
                seed=7000 + idx,
                td_complex=16384,
                si=32768,
                noise_sigma=0.001,
                lines=lines,
                ground_truth={
                    "subkind": "overlapping_shoulder",
                    "peak_centers_ppm": [round(c1, 6), round(c2, 6)],
                    "peak_areas": [1.0, ratio],
                    "tol_center_hz": 0.05,
                    "tol_area_rel": 0.025,
                },
            )
        )

    # 7b. First-order Hoye multiplet trees (6 cases)
    hoye_specs = [
        ("d", [7.8]),
        ("t", [7.1, 7.1]),
        ("q", [7.2, 7.2, 7.2]),
        ("dd", [16.5, 8.2]),
        ("dt", [10.4, 4.2, 4.2]),
        ("ddd", [14.8, 8.6, 3.4]),
    ]
    for idx, (mult_lbl, js) in enumerate(hoye_specs):
        sfo1 = 500.0
        lines = expand_multiplet_lines(5.25, sfo1, 1.0, 0.8, js, role="compound")
        cases.append(
            make_base_case(
                next_id(f"hoye_{mult_lbl}"),
                "deconv_and_multiplet",
                f"First-order Hoye multiplet ({mult_lbl}, J={js} Hz)",
                seed=7100 + idx,
                td_complex=16384,
                si=32768,
                noise_sigma=0.0005,
                lines=lines,
                ground_truth={
                    "subkind": "hoye_multiplet",
                    "center_ppm": 5.25,
                    "expected_multiplicity": mult_lbl,
                    "expected_j_hz": sorted(js, reverse=True),
                    "tol_j_hz": 0.1,
                    "strong_coupling_expected": False,
                },
            )
        )

    # 7c. Exact Analytical AB Quartets (4 cases, varying dv/J from 1.5 to 4.0)
    for idx, (dv_hz, j_ab) in enumerate([(21.0, 14.0), (30.0, 12.0), (42.0, 14.0), (56.0, 14.0)]):
        sfo1 = 500.0
        avg_hz = 4.50 * sfo1
        nu_a = avg_hz + 0.5 * dv_hz
        nu_b = avg_hz - 0.5 * dv_hz
        lines = solve_ab_quartet_exact(nu_a, nu_b, j_ab, sfo1, fwhm_hz=0.8)
        roof_ratio = (math.sqrt(dv_hz ** 2 + j_ab ** 2) + j_ab) / (math.sqrt(dv_hz ** 2 + j_ab ** 2) - j_ab)
        cases.append(
            make_base_case(
                next_id(f"abq_dv{int(dv_hz)}_j{int(j_ab)}"),
                "deconv_and_multiplet",
                f"Exact analytical AB quartet (dv={dv_hz} Hz, J_AB={j_ab} Hz, roofing={roof_ratio:.2f})",
                seed=7200 + idx,
                td_complex=16384,
                si=32768,
                noise_sigma=0.0005,
                lines=lines,
                ground_truth={
                    "subkind": "ab_quartet",
                    "nu_a_ppm": round(nu_a / sfo1, 6),
                    "nu_b_ppm": round(nu_b / sfo1, 6),
                    "j_ab_hz": j_ab,
                    "dv_ab_hz": dv_hz,
                    "roofing_ratio": round(roof_ratio, 4),
                    "tol_j_hz": 0.1,
                    "tol_ppm": 0.001,
                },
            )
        )

    # 7d. Exact 3-Spin ABX Strong Coupling (2 cases -> MUST flag strong_coupling_detected=True!)
    for idx, (dv_ab, j_ab, j_ax, j_bx) in enumerate([(14.0, 12.5, 8.5, 3.2), (10.0, 14.0, 9.8, 2.4)]):
        sfo1 = 500.0
        nu_a = 3.60 * sfo1 + 0.5 * dv_ab
        nu_b = 3.60 * sfo1 - 0.5 * dv_ab
        nu_x = 5.40 * sfo1
        lines = solve_spin_hamiltonian(
            [nu_a, nu_b, nu_x],
            [(0, 1, j_ab), (0, 2, j_ax), (1, 2, j_bx)],
            sfo1,
            fwhm_hz=0.8,
            role="compound_abx",
        )
        cases.append(
            make_base_case(
                next_id(f"abx_strong_coupling_{idx+1}"),
                "deconv_and_multiplet",
                f"Exact 3-spin ABX strong coupling (dv_AB={dv_ab}, J_AB={j_ab}, J_AX={j_ax}, J_BX={j_bx} Hz)",
                seed=7300 + idx,
                td_complex=16384,
                si=32768,
                noise_sigma=0.0005,
                lines=lines,
                ground_truth={
                    "subkind": "abx_strong_coupling",
                    "spin_freqs_hz": [round(nu_a, 4), round(nu_b, 4), round(nu_x, 4)],
                    "j_couplings_hz": {"J_AB": j_ab, "J_AX": j_ax, "J_BX": j_bx},
                    "strong_coupling_expected": True,
                    "must_not_hallucinate_first_order_j": True,
                },
            )
        )

    # 7e. 13C Satellite Tagging Cases (2 cases: ±65 Hz and ±72 Hz at 0.55% area)
    for idx, (main_ppm, j_ch_hz) in enumerate([(3.80, 144.0), (1.45, 126.0)]):
        sfo1 = 500.0
        sat_shift = (0.5 * j_ch_hz) / sfo1
        lines = (
            expand_multiplet_lines(main_ppm, sfo1, 100.0, 0.8, [], role="compound")
            + expand_multiplet_lines(main_ppm + sat_shift, sfo1, 0.55, 0.8, [], role="c13_satellite")
            + expand_multiplet_lines(main_ppm - sat_shift, sfo1, 0.55, 0.8, [], role="c13_satellite")
        )
        cases.append(
            make_base_case(
                next_id(f"c13_satellite_{idx+1}"),
                "deconv_and_multiplet",
                f"13C satellite pair at +/- {0.5*j_ch_hz:.1f} Hz (0.55% area) around {main_ppm} ppm singlet",
                seed=7400 + idx,
                td_complex=16384,
                si=32768,
                noise_sigma=0.002,
                lines=lines,
                ground_truth={
                    "subkind": "c13_satellite",
                    "parent_ppm": main_ppm,
                    "j1_ch_hz": j_ch_hz,
                    "satellite_ppms": [round(main_ppm + sat_shift, 6), round(main_ppm - sat_shift, 6)],
                    "satellite_area_fraction": 0.0055,
                },
            )
        )

    assert len(cases) >= 100, f"Expected >= 100 synthetic cases, got {len(cases)}"
    return cases


def main() -> int:
    cases = build_all_cases()
    cat_counts: dict[str, int] = {}
    for c in cases:
        cat_counts[c["category"]] = cat_counts.get(c["category"], 0) + 1

    # Count verifiable assertions across all synthetic cases
    assertion_count = sum(
        4 + len(c["lines"]) + len(c["reference_checkpoints"]["fid_head_checkpoints"])
        for c in cases
    )

    payload = {
        "schema_version": "1.0.0",
        "suite": "V6_synthetic_ground_truth_1d_nmr",
        "license": "CC0-1.0",
        "provenance": "Clean-room analytical FID & quantum spin-Hamiltonian ground-truth specification (Fulmer 2010, Gottlieb 1997, Harris IUPAC Xi 2001/2008)",
        "generator": "tests/oracle/scripts/generate_v6_synthetic.py",
        "synthesis_convention": {
            "bruker_ifft_sign": "x[n] = sum_m A_m * exp(-pi*fwhm_m*t_n) * exp(+i*(2*pi*f_rel_m*t_n + phi_m))",
            "t_n": "(n - phys_delay) / sw_hz, where phys_delay = 0 if baseopt_already_shifted else grpdly",
            "f_rel_m": "(ppm_m - center_ppm) * sfo1_mhz",
            "frequency_ordering": "fftshift(ifft(x)) * SI places highest ppm (+SW/2) at index k=0",
            "d2o_hod_temp_formula": "5.060 - 0.0122 * T_C + 2.11e-5 * T_C^2",
        },
        "reference_tables": {
            "fulmer_2010_solvents": FULMER_SOLVENTS,
            "iupac_xi_ratios": IUPAC_XI_RATIOS,
        },
        "summary": {
            "case_count": len(cases),
            "assertion_count": assertion_count,
            "categories": dict(sorted(cat_counts.items())),
        },
        "cases": cases,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(
        f"[ok] V6 Synthetic Spec written to {OUT_PATH.name}: "
        f"{len(cases)} cases, {assertion_count} assertions, categories={cat_counts}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
