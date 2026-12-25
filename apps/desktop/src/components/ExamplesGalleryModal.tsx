import React, { useCallback, useEffect, useMemo, useState } from "react";

export type LabExampleId =
  | "suzuki_scheme"
  | "paclitaxel_plate"
  | "phenylacetaldehyde_nmr"
  | "ibuprofen_stereo";

export interface LabExampleDescriptor {
  readonly id: LabExampleId;
  readonly title: string;
  readonly categoryTag: string;
  readonly metaTag: string;
  readonly description: string;
  readonly highlights: readonly string[];
  readonly ctaLabel: string;
  readonly featuredHero?: boolean;
}

export interface ExamplesGalleryModalProps {
  readonly open: boolean;
  readonly loadingId?: LabExampleId | null;
  readonly onClose: () => void;
  readonly onOpenExample: (exampleId: LabExampleId) => void | Promise<void>;
}

export const LAB_EXAMPLES: readonly LabExampleDescriptor[] = [
  {
    id: "suzuki_scheme",
    title:
      "Crude Fluorinated Suzuki Reaction (CDCl₃ + EtOAc + Silicone Grease + 7% Regioisomer + 2D HMBC)",
    categoryTag: "Featured Wet-Lab · 1D + 2D HMBC",
    metaTag: "93:7 Regioisomers · 500 MHz · qNMR",
    description:
      "Real-world messy crude reaction mixture of 4-bromoanisole + (4-fluorophenyl)boronic acid with residual EtOAc, CDCl₃, silicone grease (0.07 ppm), 7% minor regioisomer, and 2D ¹H–¹³C HMBC correlation matrix.",
    highlights: [
      "Auto-flagged Fulmer solvent & grease impurities (CDCl₃ 7.26, EtOAc 4.12/2.05/1.26, grease 0.07 ppm) excluded from qNMR integration",
      "7% regioisomer resolved via 2D HMBC long-range cross-peaks and line-shape deconvolution",
      "Full Pd(PPh₃)₄ cross-coupling reaction scheme with live stoichiometry & Structure Check",
    ],
    ctaLabel: "Open Crude Fluorinated Suzuki Study",
    featuredHero: true,
  },
  {
    id: "paclitaxel_plate",
    title: "Paclitaxel ACS 14.4 pt Publication Plate",
    categoryTag: "Draw + Med-Chem + 3D",
    metaTag: "C₄₇H₅₁NO₁₄ · 11 Stereocenters",
    description:
      "Complex polycyclic taxane with 11 stereocenters, zero label collisions, instant 3D conformer generation, and Lipinski/QED + exact isotope readout.",
    highlights: [
      "ACS 14.4 pt publication geometry with zero ink overlaps",
      "Instant 3D conformer preview & stereochemical wedges",
      "Live Lipinski / QED scorecard & high-resolution isotope envelope",
    ],
    ctaLabel: "Open Paclitaxel Plate",
  },
  {
    id: "phenylacetaldehyde_nmr",
    title: "Phenylacetaldehyde ¹H + DEPT-135 Experimental NMR",
    categoryTag: "Spectra + Live Auto-Assign",
    metaTag: "BMRB bmse000427 · Signed DEPT-135",
    description:
      "Experimental BMRB bmse000427 ¹H and phase-edited DEPT-135 spectra with signed CH₂ inversion, shift prediction overlay, and 1-click Hungarian Auto-Assign.",
    highlights: [
      "Authentic experimental ¹H and signed DEPT-135 spectra (inverted CH₂ peak)",
      "Predicted shift overlay aligned to every proton & carbon",
      "1-click Hungarian Auto-Assign directly onto the molecular graph",
    ],
    ctaLabel: "Open Experimental NMR Study",
  },
  {
    id: "ibuprofen_stereo",
    title: "(S)-Ibuprofen Stereocenter & Live Structure Check",
    categoryTag: "Draw + Lint + AI",
    metaTag: "C₁₃H₁₈O₂ · Chiral (S)-Isomer",
    description:
      "Chiral active pharmaceutical ingredient ready for CIP (R/S) wedge inspection, pKa/cLogP/TPSA calculation, and local BYO AI chemistry prompting.",
    highlights: [
      "Explicit (S)-stereocenter ready for wedge & CIP inspection",
      "Instant pKa, cLogP, TPSA & exact mass med-chem readout",
      "Prepared context for BYO AI chemistry assistant prompts",
    ],
    ctaLabel: "Open (S)-Ibuprofen",
  },
];

// ============================================================================
// Data-driven 2D chemical graph & Lorentzian / 2D-contour thumbnail engine
// ============================================================================

interface GraphAtom {
  readonly x: number;
  readonly y: number;
  readonly label?: string;
  readonly accent?: boolean;
}

interface GraphBond {
  readonly a: number;
  readonly b: number;
  readonly order: 1 | 2 | "wedge" | "hash";
  readonly accent?: boolean;
}

interface MolGraphData {
  readonly atoms: readonly GraphAtom[];
  readonly bonds: readonly GraphBond[];
}

interface LorentzianPeak {
  readonly ppm: number;
  readonly height: number;
  readonly widthPpm: number;
  readonly tag?: string;
  readonly tone?: "main" | "impurity" | "minor" | "negative";
}

interface HmbcCrossPeak {
  readonly f2Ppm: number;
  readonly f1Ppm: number;
  readonly radius: number;
  readonly tone: "main" | "minor";
}

function regularHex(cx: number, cy: number, r = 1): GraphAtom[] {
  const out: GraphAtom[] = [];
  for (let i = 0; i < 6; i++) {
    const theta = (Math.PI / 3) * i - Math.PI / 6;
    out.push({ x: cx + r * Math.cos(theta), y: cy + r * Math.sin(theta) });
  }
  return out;
}

const SUZUKI_PRODUCT_GRAPH: MolGraphData = (() => {
  const left = regularHex(0, 0, 1);
  const right = regularHex(2.75, 0, 1);
  const atoms: GraphAtom[] = [
    ...left, // 0..5 (0 is top-right, 5 is top, 3 is bottom-left, etc.)
    ...right, // 6..11
    { x: -1.85, y: 0, label: "MeO" }, // 12 attached to left-most vertex (index 3? let's compute exact)
    { x: 4.6, y: 0, label: "F", accent: true }, // 13 attached to right-most vertex
  ];
  // Re-index cleanly with exact horizontal vertices at angle 0 and PI:
  const hLeft: GraphAtom[] = [];
  const hRight: GraphAtom[] = [];
  for (let i = 0; i < 6; i++) {
    const th = (Math.PI / 3) * i;
    hLeft.push({ x: Math.cos(th), y: Math.sin(th) });
    hRight.push({ x: 3.1 + Math.cos(th), y: Math.sin(th) });
  }
  const cleanAtoms: GraphAtom[] = [
    ...hLeft, // 0:(+1,0), 1:(0.5,+0.866), 2:(-0.5,+0.866), 3:(-1,0), 4:(-0.5,-0.866), 5:(0.5,-0.866)
    ...hRight, // 6:(4.1,0), 7:(3.6,+0.866), 8:(2.6,+0.866), 9:(2.1,0), 10:(2.6,-0.866), 11:(3.6,-0.866)
    { x: -2.05, y: 0, label: "MeO" }, // 12 -> 3
    { x: 5.15, y: 0, label: "F", accent: true }, // 13 -> 6
  ];
  void atoms;
  return {
    atoms: cleanAtoms,
    bonds: [
      { a: 0, b: 1, order: 2 },
      { a: 1, b: 2, order: 1 },
      { a: 2, b: 3, order: 2 },
      { a: 3, b: 4, order: 1 },
      { a: 4, b: 5, order: 2 },
      { a: 5, b: 0, order: 1 },
      { a: 0, b: 9, order: 1, accent: true }, // newly formed C-C biaryl bond
      { a: 6, b: 7, order: 2 },
      { a: 7, b: 8, order: 1 },
      { a: 8, b: 9, order: 2 },
      { a: 9, b: 10, order: 1 },
      { a: 10, b: 11, order: 2 },
      { a: 11, b: 6, order: 1 },
      { a: 3, b: 12, order: 1 },
      { a: 6, b: 13, order: 1, accent: true },
    ],
  };
})();

const PACLITAXEL_CORE_GRAPH: MolGraphData = {
  // Taxane 6-8-6-4 tetracyclic core (A-ring, B-ring, C-ring, oxetane D-ring + C13 ester branch)
  atoms: [
    { x: 0.0, y: 0.0 }, // 0: A-ring left
    { x: 0.9, y: -0.6 }, // 1
    { x: 1.9, y: -0.1 }, // 2: A/B bridgehead
    { x: 1.9, y: 1.0 }, // 3: A/B bridgehead
    { x: 0.9, y: 1.5 }, // 4
    { x: 0.0, y: 0.95 }, // 5
    { x: 2.95, y: -0.75 }, // 6: B-ring top
    { x: 4.05, y: -0.35 }, // 7: B/C bridge
    { x: 4.2, y: 0.85 }, // 8: B/C bridge
    { x: 3.1, y: 1.55 }, // 9: B-ring bottom
    { x: 5.2, y: -0.5 }, // 10: C-ring top
    { x: 5.95, y: 0.35 }, // 11: C-ring right
    { x: 5.25, y: 1.3 }, // 12: C-ring bottom
    { x: 6.35, y: 1.15, label: "O" }, // 13: D-ring oxetane O
    { x: 2.95, y: -1.65, label: "O" }, // 14: C9 carbonyl
    { x: 1.9, y: -1.1, label: "Me" }, // 15: gem-Me wedge
    { x: 4.2, y: 1.85, label: "OAc" }, // 16: C4 wedge
    { x: -1.0, y: 0.45, label: "OR" }, // 17: C13 side-chain ester
  ],
  bonds: [
    { a: 0, b: 1, order: 1 },
    { a: 1, b: 2, order: 2 },
    { a: 2, b: 3, order: 1 },
    { a: 3, b: 4, order: 1 },
    { a: 4, b: 5, order: 1 },
    { a: 5, b: 0, order: 1 },
    { a: 2, b: 6, order: 1 },
    { a: 6, b: 7, order: 1 },
    { a: 7, b: 8, order: 1 },
    { a: 8, b: 9, order: 1 },
    { a: 9, b: 3, order: 1 },
    { a: 7, b: 10, order: 1 },
    { a: 10, b: 11, order: 1 },
    { a: 11, b: 12, order: 1 },
    { a: 12, b: 8, order: 1 },
    { a: 11, b: 13, order: 1 },
    { a: 12, b: 13, order: 1 },
    { a: 6, b: 14, order: 2 },
    { a: 2, b: 15, order: "wedge", accent: true },
    { a: 8, b: 16, order: "wedge", accent: true },
    { a: 3, b: 9, order: "hash", accent: true },
    { a: 0, b: 17, order: "wedge", accent: true },
  ],
};

const IBUPROFEN_GRAPH: MolGraphData = (() => {
  const ring: GraphAtom[] = [];
  for (let i = 0; i < 6; i++) {
    const th = (Math.PI / 3) * i;
    ring.push({ x: Math.cos(th), y: Math.sin(th) });
  }
  return {
    atoms: [
      ...ring, // 0:(+1,0), 3:(-1,0)
      { x: -2.0, y: 0 }, // 6: CH2
      { x: -2.75, y: 0.65 }, // 7: CH
      { x: -3.65, y: 0.2 }, // 8: Me
      { x: -2.75, y: 1.6 }, // 9: Me
      { x: 2.0, y: 0 }, // 10: stereocenter (S)
      { x: 2.0, y: 1.05, label: "Me", accent: true }, // 11: (S)-methyl wedge
      { x: 2.95, y: -0.55 }, // 12: C=O
      { x: 2.95, y: -1.5, label: "O" }, // 13: =O
      { x: 3.9, y: -0.05, label: "OH" }, // 14: -OH
    ],
    bonds: [
      { a: 0, b: 1, order: 2 },
      { a: 1, b: 2, order: 1 },
      { a: 2, b: 3, order: 2 },
      { a: 3, b: 4, order: 1 },
      { a: 4, b: 5, order: 2 },
      { a: 5, b: 0, order: 1 },
      { a: 3, b: 6, order: 1 },
      { a: 6, b: 7, order: 1 },
      { a: 7, b: 8, order: 1 },
      { a: 7, b: 9, order: 1 },
      { a: 0, b: 10, order: 1 },
      { a: 10, b: 11, order: "wedge", accent: true },
      { a: 10, b: 12, order: 1 },
      { a: 12, b: 13, order: 2 },
      { a: 12, b: 14, order: 1 },
    ],
  };
})();

const CRUDE_SUZUKI_1H_PEAKS: readonly LorentzianPeak[] = [
  // Product Ar-H multiplets (7.52, 7.46, 7.12, 6.98 ppm)
  { ppm: 7.53, height: 0.85, widthPpm: 0.045, tone: "main" },
  { ppm: 7.46, height: 0.78, widthPpm: 0.045, tone: "main" },
  { ppm: 7.12, height: 0.82, widthPpm: 0.05, tone: "main" },
  { ppm: 6.97, height: 0.76, widthPpm: 0.045, tone: "main" },
  // 7% ortho-fluorinated regioisomer (7.38, 6.82, 3.76 ppm)
  { ppm: 7.36, height: 0.16, widthPpm: 0.04, tag: "7%", tone: "minor" },
  { ppm: 3.74, height: 0.14, widthPpm: 0.035, tone: "minor" },
  // Product OMe singlet (3.85 ppm)
  { ppm: 3.85, height: 1.0, widthPpm: 0.038, tone: "main" },
  // Impurities: CDCl3 (7.26), EtOAc (4.12 q, 2.05 s, 1.26 t), Silicone Grease (0.07)
  { ppm: 7.26, height: 0.56, widthPpm: 0.03, tag: "CDCl₃", tone: "impurity" },
  { ppm: 4.12, height: 0.34, widthPpm: 0.05, tag: "EtOAc", tone: "impurity" },
  { ppm: 2.05, height: 0.44, widthPpm: 0.035, tone: "impurity" },
  { ppm: 1.26, height: 0.38, widthPpm: 0.05, tone: "impurity" },
  { ppm: 0.07, height: 0.48, widthPpm: 0.035, tag: "Grease", tone: "impurity" },
];

const CRUDE_SUZUKI_HMBC_PEAKS: readonly HmbcCrossPeak[] = [
  { f2Ppm: 7.52, f1Ppm: 162.4, radius: 3.2, tone: "main" },
  { f2Ppm: 7.46, f1Ppm: 159.1, radius: 3.0, tone: "main" },
  { f2Ppm: 7.12, f1Ppm: 136.8, radius: 3.1, tone: "main" },
  { f2Ppm: 6.97, f1Ppm: 133.2, radius: 2.9, tone: "main" },
  { f2Ppm: 3.85, f1Ppm: 159.1, radius: 3.4, tone: "main" },
  // 7% regioisomer diagnostic C-F / Ar-H cross-peaks
  { f2Ppm: 7.36, f1Ppm: 160.2, radius: 2.4, tone: "minor" },
  { f2Ppm: 6.84, f1Ppm: 128.4, radius: 2.2, tone: "minor" },
];

const PHENYLACETALDEHYDE_PEAKS: readonly LorentzianPeak[] = [
  { ppm: 9.74, height: 0.88, widthPpm: 0.05, tag: "9.74", tone: "main" },
  { ppm: 7.35, height: 0.62, widthPpm: 0.06, tone: "main" },
  { ppm: 7.28, height: 0.92, widthPpm: 0.06, tag: "7.28", tone: "main" },
  { ppm: 7.21, height: 0.54, widthPpm: 0.05, tone: "main" },
  { ppm: 3.68, height: 0.72, widthPpm: 0.05, tag: "3.68", tone: "main" },
  // Signed DEPT-135 CH2 inversion marker at 3.68 ppm axis alignment
  { ppm: 3.68, height: -0.58, widthPpm: 0.055, tone: "negative" },
];

function synthesizeLorentzianPath(
  peaks: readonly LorentzianPeak[],
  ppmLeft: number,
  ppmRight: number,
  x0: number,
  width: number,
  baselineY: number,
  posAmpPx: number,
  negAmpPx: number,
  filter: (p: LorentzianPeak) => boolean,
  steps = 160,
): string {
  const parts: string[] = [];
  const span = ppmLeft - ppmRight;
  for (let i = 0; i <= steps; i++) {
    const frac = i / steps;
    const ppm = ppmLeft - frac * span;
    let sum = 0;
    for (const pk of peaks) {
      if (!filter(pk)) continue;
      const d = (ppm - pk.ppm) / pk.widthPpm;
      sum += pk.height / (1 + d * d);
    }
    const clamped = Math.max(-1.1, Math.min(1.15, sum));
    const x = x0 + frac * width;
    const y = clamped >= 0 ? baselineY - clamped * posAmpPx : baselineY - clamped * negAmpPx;
    parts.push(`${i === 0 ? "M" : "L"}${x.toFixed(1)},${y.toFixed(1)}`);
  }
  return parts.join(" ");
}

/** Data-driven SVG chemical structure renderer computing exact geometry from atomic coordinates. */
const MolGraphSvg: React.FC<{
  readonly graph: MolGraphData;
  readonly x0: number;
  readonly y0: number;
  readonly width: number;
  readonly height: number;
}> = ({ graph, x0, y0, width, height }) => {
  const projected = useMemo(() => {
    let minX = Infinity;
    let maxX = -Infinity;
    let minY = Infinity;
    let maxY = -Infinity;
    for (const a of graph.atoms) {
      if (a.x < minX) minX = a.x;
      if (a.x > maxX) maxX = a.x;
      if (a.y < minY) minY = a.y;
      if (a.y > maxY) maxY = a.y;
    }
    const pad = 10;
    const spanX = Math.max(1e-3, maxX - minX);
    const spanY = Math.max(1e-3, maxY - minY);
    const scale = Math.min((width - pad * 2) / spanX, (height - pad * 2) / spanY);
    const cx = x0 + width * 0.5;
    const cy = y0 + height * 0.5;
    const midX = 0.5 * (minX + maxX);
    const midY = 0.5 * (minY + maxY);
    return graph.atoms.map((a) => ({
      ...a,
      px: cx + (a.x - midX) * scale,
      py: cy + (a.y - midY) * scale,
    }));
  }, [graph, x0, y0, width, height]);

  return (
    <g>
      {graph.bonds.map((b, idx) => {
        const p1 = projected[b.a]!;
        const p2 = projected[b.b]!;
        const dx = p2.px - p1.px;
        const dy = p2.py - p1.py;
        const len = Math.max(1e-3, Math.hypot(dx, dy));
        const ux = dx / len;
        const uy = dy / len;
        const trim1 = p1.label ? 6.5 : 0;
        const trim2 = p2.label ? 6.5 : 0;
        const sx = p1.px + ux * trim1;
        const sy = p1.py + uy * trim1;
        const ex = p2.px - ux * trim2;
        const ey = p2.py - uy * trim2;
        const color = b.accent ? "var(--accent)" : "currentColor";

        if (b.order === "wedge") {
          const nx = -uy * 2.6;
          const ny = ux * 2.6;
          return (
            <polygon
              key={idx}
              points={`${sx.toFixed(1)},${sy.toFixed(1)} ${(ex + nx).toFixed(1)},${(ey + ny).toFixed(1)} ${(ex - nx).toFixed(1)},${(ey - ny).toFixed(1)}`}
              fill={color}
            />
          );
        }

        if (b.order === "hash") {
          const ticks = [0.22, 0.44, 0.66, 0.88];
          return (
            <g key={idx} stroke={color} strokeWidth="1.05" strokeLinecap="round">
              {ticks.map((t, ti) => {
                const mx = sx + (ex - sx) * t;
                const my = sy + (ey - sy) * t;
                const w = 1.0 + t * 1.9;
                return (
                  <line
                    key={ti}
                    x1={mx - uy * w}
                    y1={my + ux * w}
                    x2={mx + uy * w}
                    y2={my - ux * w}
                  />
                );
              })}
            </g>
          );
        }

        if (b.order === 2) {
          const nx = -uy * 1.5;
          const ny = ux * 1.5;
          return (
            <g key={idx} stroke={color} strokeWidth="1.15" strokeLinecap="round">
              <line x1={sx + nx} y1={sy + ny} x2={ex + nx} y2={ey + ny} />
              <line x1={sx - nx} y1={sy - ny} x2={ex - nx} y2={ey - ny} />
            </g>
          );
        }

        return (
          <line
            key={idx}
            x1={sx}
            y1={sy}
            x2={ex}
            y2={ey}
            stroke={color}
            strokeWidth={b.accent ? 1.65 : 1.25}
            strokeLinecap="round"
          />
        );
      })}

      {projected.map((a, idx) =>
        a.label ? (
          <text
            key={idx}
            x={a.px}
            y={a.py + 3}
            textAnchor="middle"
            fontSize="8.5"
            fontFamily="var(--font-mono)"
            fontWeight="700"
            fill={a.accent ? "var(--accent-ink)" : "var(--ink-primary)"}
          >
            {a.label}
          </text>
        ) : null,
      )}
    </g>
  );
};

/** Data-driven chemical/spectral preview thumbnails (computed from coordinates, Lorentzian NMR & 2D HMBC data). */
const DataDrivenThumbnail: React.FC<{ readonly id: LabExampleId }> = ({ id }) => {
  if (id === "suzuki_scheme") {
    const traceMain = synthesizeLorentzianPath(
      CRUDE_SUZUKI_1H_PEAKS,
      8.2,
      -0.4,
      154,
      208,
      54,
      36,
      8,
      (p) => p.tone === "main" || p.tone === "minor",
    );
    const traceImp = synthesizeLorentzianPath(
      CRUDE_SUZUKI_1H_PEAKS,
      8.2,
      -0.4,
      154,
      208,
      54,
      36,
      8,
      (p) => p.tone === "impurity",
    );
    const ppmToX = (ppm: number): number => 154 + ((8.2 - ppm) / 8.6) * 208;
    const hmbcX = (f2: number): number => 378 + ((8.0 - f2) / 4.6) * 96;
    const hmbcY = (f1: number): number => 12 + ((f1 - 122) / 48) * 44;

    return (
      <svg
        width="100%"
        height="72"
        viewBox="0 0 486 72"
        fill="none"
        aria-hidden="true"
      >
        {/* Panel 1: Exact coordinate-projected 4'-fluoro-4-methoxybiphenyl product */}
        <rect x="2" y="4" width="140" height="64" rx="6" fill="var(--bg-panel)" stroke="var(--border-subtle)" />
        <MolGraphSvg graph={SUZUKI_PRODUCT_GRAPH} x0={6} y0={6} width={132} height={48} />
        <text x="10" y="63" fontSize="7.5" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
          Pd(PPh₃)₄ · 93:7 regio
        </text>

        {/* Panel 2: Synthesized Crude 1H NMR (product + flagged CDCl3 / EtOAc / grease + 7% regio) */}
        <rect x="148" y="4" width="220" height="64" rx="6" fill="var(--bg-panel)" stroke="var(--border-subtle)" />
        <line x1="154" y1="54" x2="362" y2="54" stroke="var(--border-strong)" strokeWidth="0.9" />
        <path d={traceImp} stroke="var(--lint-warning)" strokeWidth="1.15" opacity="0.88" />
        <path d={traceMain} stroke="currentColor" strokeWidth="1.25" strokeLinejoin="round" />
        {[
          { ppm: 7.26, lbl: "CDCl₃", color: "var(--lint-warning)" },
          { ppm: 4.12, lbl: "EtOAc", color: "var(--lint-warning)" },
          { ppm: 0.07, lbl: "Grease", color: "var(--lint-warning)" },
        ].map((m) => (
          <g key={m.lbl}>
            <line
              x1={ppmToX(m.ppm)}
              y1="14"
              x2={ppmToX(m.ppm)}
              y2="54"
              stroke={m.color}
              strokeDasharray="2 2"
              strokeWidth="0.8"
              opacity="0.7"
            />
            <text
              x={ppmToX(m.ppm)}
              y="12"
              textAnchor="middle"
              fontSize="7"
              fill={m.color}
              fontFamily="var(--font-mono)"
              fontWeight="600"
            >
              {m.lbl}
            </text>
          </g>
        ))}
        <text x="156" y="64" fontSize="7.2" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
          Crude ¹H (500 MHz) · 8 → 0 ppm
        </text>

        {/* Panel 3: Data-driven 2D HMBC (F2 1H vs F1 13C) contour box */}
        <rect x="374" y="4" width="110" height="64" rx="6" fill="var(--bg-panel)" stroke="var(--border-subtle)" />
        <line x1="382" y1="10" x2="382" y2="56" stroke="var(--border-strong)" strokeWidth="0.8" />
        <line x1="382" y1="56" x2="476" y2="56" stroke="var(--border-strong)" strokeWidth="0.8" />
        {CRUDE_SUZUKI_HMBC_PEAKS.map((pk, idx) => {
          const cx = hmbcX(pk.f2Ppm);
          const cy = hmbcY(pk.f1Ppm);
          const col = pk.tone === "minor" ? "var(--accent)" : "#0f766e";
          return (
            <g key={idx}>
              <ellipse cx={cx} cy={cy} rx={pk.radius * 1.35} ry={pk.radius * 0.85} stroke={col} strokeWidth="0.95" opacity="0.7" />
              <ellipse cx={cx} cy={cy} rx={pk.radius * 0.65} ry={pk.radius * 0.4} fill={col} />
            </g>
          );
        })}
        <text x="386" y="64" fontSize="7.2" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
          2D HMBC · 7% minor
        </text>
      </svg>
    );
  }

  if (id === "paclitaxel_plate") {
    return (
      <svg width="100%" height="58" viewBox="0 0 320 58" fill="none" aria-hidden="true">
        <MolGraphSvg graph={PACLITAXEL_CORE_GRAPH} x0={10} y0={2} width={186} height={54} />
        <line x1="204" y1="10" x2="204" y2="48" stroke="var(--border-subtle)" strokeWidth="1" />
        <text x="214" y="21" fontSize="8.5" fill="var(--ink-primary)" fontFamily="var(--font-mono)" fontWeight="600">
          ACS 14.4 pt
        </text>
        <text x="214" y="34" fontSize="8" fill="var(--ink-secondary)" fontFamily="var(--font-mono)">
          MW 853.91 Da
        </text>
        <text x="214" y="46" fontSize="7.8" fill="var(--accent-ink)" fontFamily="var(--font-mono)">
          11 chiral · 0 overlap
        </text>
      </svg>
    );
  }

  if (id === "phenylacetaldehyde_nmr") {
    const posTrace = synthesizeLorentzianPath(
      PHENYLACETALDEHYDE_PEAKS,
      10.4,
      2.6,
      16,
      288,
      36,
      24,
      14,
      (p) => p.tone !== "negative",
    );
    const negTrace = synthesizeLorentzianPath(
      PHENYLACETALDEHYDE_PEAKS,
      10.4,
      2.6,
      16,
      288,
      36,
      24,
      16,
      (p) => p.tone === "negative",
    );
    const ppmToX = (ppm: number): number => 16 + ((10.4 - ppm) / 7.8) * 288;

    return (
      <svg width="100%" height="58" viewBox="0 0 320 58" fill="none" aria-hidden="true">
        <line x1="16" y1="36" x2="304" y2="36" stroke="var(--border-strong)" strokeWidth="0.9" />
        <path d={posTrace} stroke="currentColor" strokeWidth="1.3" strokeLinejoin="round" />
        <path d={negTrace} stroke="var(--accent)" strokeWidth="1.35" strokeLinejoin="round" />
        {[
          { ppm: 9.74, label: "9.74 CHO", color: "var(--ink-muted)" },
          { ppm: 7.28, label: "7.28 Ar", color: "var(--ink-muted)" },
          { ppm: 3.68, label: "3.68 CH₂ (DEPT↓)", color: "var(--accent-ink)" },
        ].map((pk) => (
          <g key={pk.label}>
            <circle cx={ppmToX(pk.ppm)} cy={10} r="2" fill="var(--accent)" />
            <text
              x={ppmToX(pk.ppm)}
              y="55"
              textAnchor="middle"
              fontSize="7.5"
              fill={pk.color}
              fontFamily="var(--font-mono)"
            >
              {pk.label}
            </text>
          </g>
        ))}
      </svg>
    );
  }

  return (
    <svg width="100%" height="58" viewBox="0 0 320 58" fill="none" aria-hidden="true">
      <MolGraphSvg graph={IBUPROFEN_GRAPH} x0={10} y0={2} width={186} height={54} />
      <line x1="204" y1="10" x2="204" y2="48" stroke="var(--border-subtle)" strokeWidth="1" />
      <text x="214" y="21" fontSize="8.5" fill="var(--accent-ink)" fontFamily="var(--font-mono)" fontWeight="600">
        (S)-Stereocenter
      </text>
      <text x="214" y="34" fontSize="8" fill="var(--ink-secondary)" fontFamily="var(--font-mono)">
        pKa 4.91 · cLogP 3.5
      </text>
      <text x="214" y="46" fontSize="7.8" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
        TPSA 37.3 Å² · QED 0.82
      </text>
    </svg>
  );
};

function getTagTone(id: LabExampleId): {
  readonly bg: string;
  readonly color: string;
  readonly border: string;
} {
  switch (id) {
    case "suzuki_scheme":
      return {
        bg: "var(--accent-tint)",
        color: "var(--accent-ink)",
        border: "rgba(var(--accent-rgb), 0.28)",
      };
    case "paclitaxel_plate":
      return {
        bg: "var(--lint-info-bg)",
        color: "var(--info-ink)",
        border: "var(--selection-soft)",
      };
    case "phenylacetaldehyde_nmr":
      return {
        bg: "rgba(21, 115, 71, 0.12)",
        color: "var(--ok)",
        border: "rgba(21, 115, 71, 0.24)",
      };
    case "ibuprofen_stereo":
      return {
        bg: "var(--lint-warning-bg)",
        color: "var(--lint-warning)",
        border: "rgba(180, 83, 9, 0.24)",
      };
  }
}

const SCOPED_STYLES = `
.bs-eg-backdrop {
  position: fixed;
  inset: 0;
  z-index: 55;
  background: var(--backdrop);
  backdrop-filter: blur(4px);
  -webkit-backdrop-filter: blur(4px);
  display: flex;
  align-items: center;
  justify-content: center;
  padding: 24px 16px;
  overflow-y: auto;
}

.bs-eg-dialog {
  width: min(860px, 100%);
  max-height: min(92vh, 800px);
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 14px;
  box-shadow:
    0 24px 64px rgba(var(--shadow-rgb), 0.26),
    0 2px 10px rgba(var(--shadow-rgb), 0.08);
  display: flex;
  flex-direction: column;
  overflow: hidden;
  color: var(--ink-primary);
  font-family: var(--font-ui);
}

.bs-eg-header {
  display: flex;
  align-items: flex-start;
  justify-content: space-between;
  gap: 16px;
  padding: 18px 22px 14px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-eg-title-wrap {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-eg-eyebrow {
  display: inline-flex;
  align-items: center;
  gap: 7px;
  font-size: 10.5px;
  font-weight: 600;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-muted);
}

.bs-eg-dot {
  width: 7px;
  height: 7px;
  border-radius: 50%;
  background: var(--accent);
  flex-shrink: 0;
}

.bs-eg-title {
  margin: 0;
  font-size: 16px;
  font-weight: 600;
  letter-spacing: -0.015em;
  color: var(--ink-primary);
  line-height: 1.25;
}

.bs-eg-subtitle {
  margin: 0;
  font-size: 12px;
  color: var(--ink-secondary);
  line-height: 1.45;
}

.bs-eg-close {
  width: 28px;
  height: 28px;
  border: 1px solid transparent;
  border-radius: 7px;
  background: transparent;
  color: var(--ink-muted);
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  font-size: 17px;
  line-height: 1;
  flex-shrink: 0;
  transition: background 100ms ease, color 100ms ease;
}

.bs-eg-close:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-eg-body {
  padding: 18px 22px;
  overflow-y: auto;
}

.bs-eg-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 14px;
}

@media (max-width: 680px) {
  .bs-eg-grid {
    grid-template-columns: 1fr;
  }
}

.bs-eg-card {
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
  border-radius: 11px;
  padding: 14px 15px;
  display: flex;
  flex-direction: column;
  gap: 10px;
  transition: border-color 120ms ease, box-shadow 120ms ease, background 120ms ease;
}

.bs-eg-card.is-hero {
  grid-column: 1 / -1;
  border-color: rgba(var(--accent-rgb), 0.36);
  background: linear-gradient(
    180deg,
    color-mix(in srgb, var(--accent-tint) 45%, var(--bg-panel)) 0%,
    var(--bg-panel) 100%
  );
}

.bs-eg-card:hover {
  border-color: var(--border-strong);
  background: var(--bg-elevated);
  box-shadow: 0 10px 26px rgba(var(--shadow-rgb), 0.1);
}

.bs-eg-card-top {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-eg-tag {
  font-size: 10.5px;
  font-weight: 600;
  padding: 2px 8px;
  border-radius: 999px;
  border: 1px solid transparent;
  line-height: 1.35;
  white-space: nowrap;
}

.bs-eg-meta {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-muted);
  white-space: nowrap;
}

.bs-eg-preview {
  background: var(--bg-canvas);
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  padding: 6px 8px;
  color: var(--ink-primary);
  display: flex;
  align-items: center;
  justify-content: center;
}

.bs-eg-card-title {
  margin: 0;
  font-size: 13.5px;
  font-weight: 600;
  letter-spacing: -0.01em;
  color: var(--ink-primary);
  line-height: 1.32;
}

.bs-eg-card.is-hero .bs-eg-card-title {
  font-size: 14.5px;
}

.bs-eg-card-desc {
  margin: 0;
  font-size: 12px;
  color: var(--ink-secondary);
  line-height: 1.48;
}

.bs-eg-list-label {
  font-size: 10px;
  font-weight: 600;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-muted);
  margin-bottom: 2px;
}

.bs-eg-highlights {
  list-style: none;
  margin: 0;
  padding: 0;
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-eg-highlight-item {
  display: flex;
  align-items: baseline;
  gap: 7px;
  font-size: 11.5px;
  color: var(--ink-secondary);
  line-height: 1.38;
}

.bs-eg-bullet {
  width: 5px;
  height: 5px;
  border-radius: 50%;
  background: var(--accent);
  flex-shrink: 0;
  transform: translateY(-1px);
}

.bs-eg-cta {
  margin-top: auto;
  width: 100%;
  border: 1px solid var(--accent);
  background: var(--accent);
  color: var(--ink-on-accent);
  border-radius: 8px;
  padding: 8px 12px;
  font-size: 12px;
  font-weight: 600;
  line-height: 1.2;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  gap: 7px;
  transition: background 110ms ease, border-color 110ms ease, transform 90ms ease;
}

.bs-eg-cta:hover:not(:disabled) {
  background: var(--accent-strong);
  border-color: var(--accent-strong);
}

.bs-eg-cta:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 2px;
}

.bs-eg-cta:disabled {
  opacity: 0.55;
  cursor: not-allowed;
}

.bs-eg-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 11px 22px;
  background: var(--bg-panel);
  border-top: 1px solid var(--border-subtle);
  font-size: 11.5px;
  color: var(--ink-muted);
}

.bs-eg-dismiss {
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  border-radius: 7px;
  padding: 5px 11px;
  font-size: 11.5px;
  font-weight: 500;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 6px;
  transition: background 100ms ease;
}

.bs-eg-dismiss:hover {
  background: var(--bg-hover);
}
`;

export const ExamplesGalleryModal: React.FC<ExamplesGalleryModalProps> = ({
  open,
  loadingId = null,
  onClose,
  onOpenExample,
}) => {
  const [internalBusyId, setInternalBusyId] = useState<LabExampleId | null>(null);

  useEffect(() => {
    if (!open) {
      setInternalBusyId(null);
      return;
    }
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose]);

  const handleOpen = useCallback(
    async (exampleId: LabExampleId): Promise<void> => {
      if (loadingId !== null || internalBusyId !== null) return;
      setInternalBusyId(exampleId);
      try {
        await onOpenExample(exampleId);
      } catch {
        // Parent handler surfaces any load error; keep gallery open cleanly.
      } finally {
        setInternalBusyId(null);
      }
    },
    [loadingId, internalBusyId, onOpenExample],
  );

  if (!open) return null;

  const activeBusyId = loadingId ?? internalBusyId;

  return (
    <div className="bs-eg-backdrop" onClick={onClose}>
      <style>{SCOPED_STYLES}</style>
      <div
        className="bs-eg-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby="bs-eg-modal-title"
        onClick={(e) => e.stopPropagation()}
      >
        <header className="bs-eg-header">
          <div className="bs-eg-title-wrap">
            <span className="bs-eg-eyebrow">
              <span className="bs-eg-dot" aria-hidden="true" />
              BondSmith Curated Wet-Lab Workflows
            </span>
            <h2 id="bs-eg-modal-title" className="bs-eg-title">
              Start from a Real Wet-Lab Study
            </h2>
            <p className="bs-eg-subtitle">
              Launch a messy crude reaction mixture with 2D HMBC, a publication natural product plate, or experimental 1D NMR in one click.
            </p>
          </div>
          <button
            type="button"
            className="bs-eg-close"
            onClick={onClose}
            aria-label="Close Examples Gallery"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-eg-body">
          <div className="bs-eg-grid" role="list" aria-label="Curated chemistry examples">
            {LAB_EXAMPLES.map((example) => {
              const tone = getTagTone(example.id);
              const isBusy = activeBusyId === example.id;
              const isDisabled = activeBusyId !== null;
              return (
                <article
                  key={example.id}
                  role="listitem"
                  className={`bs-eg-card ${example.featuredHero ? "is-hero" : ""}`}
                >
                  <div className="bs-eg-card-top">
                    <span
                      className="bs-eg-tag"
                      style={{
                        background: tone.bg,
                        color: tone.color,
                        borderColor: tone.border,
                      }}
                    >
                      {example.categoryTag}
                    </span>
                    <span className="bs-eg-meta">{example.metaTag}</span>
                  </div>

                  <div className="bs-eg-preview">
                    <DataDrivenThumbnail id={example.id} />
                  </div>

                  <h3 className="bs-eg-card-title">{example.title}</h3>
                  <p className="bs-eg-card-desc">{example.description}</p>

                  <div>
                    <div className="bs-eg-list-label">What you’ll inspect</div>
                    <ul className="bs-eg-highlights">
                      {example.highlights.map((item) => (
                        <li key={item} className="bs-eg-highlight-item">
                          <span className="bs-eg-bullet" aria-hidden="true" />
                          <span>{item}</span>
                        </li>
                      ))}
                    </ul>
                  </div>

                  <button
                    type="button"
                    className="bs-eg-cta"
                    disabled={isDisabled}
                    onClick={() => void handleOpen(example.id)}
                  >
                    <span>{isBusy ? "Opening Study…" : example.ctaLabel}</span>
                    {!isBusy && (
                      <svg
                        width="13"
                        height="13"
                        viewBox="0 0 20 20"
                        fill="none"
                        stroke="currentColor"
                        strokeWidth="1.9"
                        strokeLinecap="round"
                        strokeLinejoin="round"
                        aria-hidden="true"
                      >
                        <line x1="4" y1="10" x2="16" y2="10" />
                        <polyline points="11.5,5.5 16,10 11.5,14.5" />
                      </svg>
                    )}
                  </button>
                </article>
              );
            })}
          </div>
        </div>

        <footer className="bs-eg-footer">
          <span>All example studies load 100% locally with zero network requests.</span>
          <button type="button" className="bs-eg-dismiss" onClick={onClose}>
            <span>Close</span>
            <kbd>Esc</kbd>
          </button>
        </footer>
      </div>
    </div>
  );
};
