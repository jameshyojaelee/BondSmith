import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";

export interface Atom3DDto {
  readonly id: string;
  readonly element: string;
  readonly atomic_number?: number;
  readonly x: number;
  readonly y: number;
  readonly z: number;
  readonly formal_charge?: number;
  readonly cpk_color_hex: string;
  readonly covalent_radius_ang?: number;
  readonly vdw_radius_ang?: number;
  readonly is_chiral_center?: boolean;
  readonly cip_label?: string | null;
  readonly is_implicit_h?: boolean;
}

export interface Bond3DDto {
  readonly from_index: number;
  readonly to_index: number;
  /** 1 = single, 2 = double, 3 = triple, 1.5 = aromatic. */
  readonly order: number;
  readonly is_aromatic?: boolean;
}

export interface Conformer3DDto {
  readonly atoms: readonly Atom3DDto[];
  readonly bonds: readonly Bond3DDto[];
  readonly heavy_atom_count?: number;
  readonly total_atom_count?: number;
  readonly energy_kcal_mol?: number | null;
  readonly method?: string | null;
  readonly xyz_text?: string | null;
}

export type ConformerRenderStyle = "ball_and_stick" | "stick" | "space_fill";

export type NoeIntensityBucket = "strong" | "medium" | "weak" | "very_weak";

export interface BoltzmannNoeDistanceDto {
  readonly atom_i: number;
  readonly atom_j: number;
  readonly label_i?: string;
  readonly label_j?: string;
  readonly heavy_parent_i?: number | null;
  readonly heavy_parent_j?: number | null;
  readonly r_eff_angstrom: number;
  readonly min_distance_angstrom?: number;
  readonly max_distance_angstrom?: number;
  readonly relative_intensity?: number;
  readonly intensity_class?: NoeIntensityBucket;
  readonly bond_separation?: number | null;
}

export interface ConformerEnsembleItemDto {
  readonly index?: number;
  readonly conformer: Conformer3DDto;
  readonly energy_kcal_mol: number;
  readonly rel_energy_kcal: number;
  readonly boltzmann_weight: number;
  readonly force_field?: string | null;
}

export interface ConformerEnsembleDto {
  readonly method?: string | null;
  readonly temperature_k?: number;
  readonly conformers: readonly ConformerEnsembleItemDto[];
  readonly noe_distances?: readonly BoltzmannNoeDistanceDto[];
}

export interface Conformer3DModalProps {
  readonly open?: boolean;
  readonly loading?: boolean;
  readonly conformer: Conformer3DDto | null;
  readonly title: string;
  readonly includeHydrogens: boolean;
  readonly onToggleHydrogens: (v: boolean) => void;
  readonly onExportXyz?: () => void | boolean | Promise<void | boolean>;
  readonly onCopyXyz?: () => void | boolean | Promise<void | boolean>;
  readonly onClose: () => void;
  // v0.5-v1.0 ETKDGv3 Ensemble + Boltzmann NOESY
  readonly ensemble?: ConformerEnsembleDto | null;
  readonly activeConformerIndex?: number;
  readonly onSelectConformer?: (index: number) => void;
  readonly onGenerateEnsemble?: (count?: number) => void | Promise<void>;
  readonly noeDistances?: readonly BoltzmannNoeDistanceDto[];
}

type Mat3 = [
  number, number, number,
  number, number, number,
  number, number, number,
];

interface Rgb {
  readonly r: number;
  readonly g: number;
  readonly b: number;
}

interface ProjectedAtom {
  readonly index: number;
  readonly atom: Atom3DDto;
  readonly rx: number;
  readonly ry: number;
  readonly rz: number;
  readonly sx: number;
  readonly sy: number;
  readonly persp: number;
  readonly sphereRadiusPx: number;
  readonly vdwRadiusAng: number;
  readonly baseRgb: Rgb;
}

type RenderPrimitive =
  | {
      readonly kind: "atom";
      readonly zSort: number;
      readonly atom: ProjectedAtom;
    }
  | {
      readonly kind: "bond_half";
      readonly zSort: number;
      readonly x0: number;
      readonly y0: number;
      readonly x1: number;
      readonly y1: number;
      readonly radiusPx: number;
      readonly colorRgb: Rgb;
      readonly order: number;
      readonly isAromatic: boolean;
      readonly depthMid: number;
    };

const FALLBACK_CPK_HEX: Readonly<Record<string, string>> = {
  H: "#f5f5f4",
  C: "#3b3f48",
  N: "#3050f8",
  O: "#e03131",
  F: "#52c41a",
  P: "#ff8000",
  S: "#d9b414",
  Cl: "#1fa83a",
  Br: "#a62929",
  I: "#7b2cbf",
  B: "#f29b7e",
  Si: "#c29b70",
  Se: "#e69100",
  Na: "#8b5cf6",
  K: "#7c3aed",
  Li: "#a855f7",
  Mg: "#22c55e",
  Ca: "#16a34a",
  Fe: "#d97706",
  Cu: "#b45309",
  Zn: "#64748b",
  Pd: "#0f766e",
  Pt: "#6b7280",
};

const FALLBACK_VDW_ANG: Readonly<Record<string, number>> = {
  H: 1.2,
  B: 1.92,
  C: 1.7,
  N: 1.55,
  O: 1.52,
  F: 1.47,
  Si: 2.1,
  P: 1.8,
  S: 1.8,
  Cl: 1.75,
  Br: 1.85,
  I: 1.98,
  Se: 1.9,
  Na: 2.27,
  K: 2.75,
  Li: 1.82,
  Mg: 1.73,
  Ca: 2.31,
  Fe: 1.94,
  Cu: 1.4,
  Zn: 1.39,
  Pd: 1.63,
  Pt: 1.75,
};

function clamp(v: number, lo: number, hi: number): number {
  return v < lo ? lo : v > hi ? hi : v;
}

function mulMat3(a: Mat3, b: Mat3): Mat3 {
  return [
    a[0] * b[0] + a[1] * b[3] + a[2] * b[6],
    a[0] * b[1] + a[1] * b[4] + a[2] * b[7],
    a[0] * b[2] + a[1] * b[5] + a[2] * b[8],
    a[3] * b[0] + a[4] * b[3] + a[5] * b[6],
    a[3] * b[1] + a[4] * b[4] + a[5] * b[7],
    a[3] * b[2] + a[4] * b[5] + a[5] * b[8],
    a[6] * b[0] + a[7] * b[3] + a[8] * b[6],
    a[6] * b[1] + a[7] * b[4] + a[8] * b[7],
    a[6] * b[2] + a[7] * b[5] + a[8] * b[8],
  ];
}

function rotX(rad: number): Mat3 {
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  return [1, 0, 0, 0, c, -s, 0, s, c];
}

function rotY(rad: number): Mat3 {
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  return [c, 0, s, 0, 1, 0, -s, 0, c];
}

function rotZ(rad: number): Mat3 {
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  return [c, -s, 0, s, c, 0, 0, 0, 1];
}

/** Gram-Schmidt re-orthonormalization to prevent floating-point drift over long drags. */
function orthonormalize(m: Mat3): Mat3 {
  let x0 = m[0], x1 = m[1], x2 = m[2];
  const lx = Math.hypot(x0, x1, x2) || 1;
  x0 /= lx; x1 /= lx; x2 /= lx;

  let y0 = m[3], y1 = m[4], y2 = m[5];
  const dotXY = x0 * y0 + x1 * y1 + x2 * y2;
  y0 -= dotXY * x0; y1 -= dotXY * x1; y2 -= dotXY * x2;
  const ly = Math.hypot(y0, y1, y2) || 1;
  y0 /= ly; y1 /= ly; y2 /= ly;

  const z0 = x1 * y2 - x2 * y1;
  const z1 = x2 * y0 - x0 * y2;
  const z2 = x0 * y1 - x1 * y0;

  return [x0, x1, x2, y0, y1, y2, z0, z1, z2];
}

/** Pleasing scientific 3/4 camera orientation so planar rings immediately show depth. */
function createDefaultRotation(): Mat3 {
  return orthonormalize(mulMat3(rotX(0.32), mulMat3(rotY(-0.46), rotZ(0.08))));
}

function parseColorToRgb(colorStr: string | undefined, fallback: Rgb): Rgb {
  if (!colorStr) return fallback;
  const s = colorStr.trim();
  if (s.startsWith("#")) {
    const hex = s.slice(1);
    if (hex.length === 3) {
      const r = Number.parseInt((hex[0] ?? "0") + (hex[0] ?? "0"), 16);
      const g = Number.parseInt((hex[1] ?? "0") + (hex[1] ?? "0"), 16);
      const b = Number.parseInt((hex[2] ?? "0") + (hex[2] ?? "0"), 16);
      if (!Number.isNaN(r) && !Number.isNaN(g) && !Number.isNaN(b)) {
        return { r, g, b };
      }
    } else if (hex.length >= 6) {
      const r = Number.parseInt(hex.slice(0, 2), 16);
      const g = Number.parseInt(hex.slice(2, 4), 16);
      const b = Number.parseInt(hex.slice(4, 6), 16);
      if (!Number.isNaN(r) && !Number.isNaN(g) && !Number.isNaN(b)) {
        return { r, g, b };
      }
    }
  }
  const rgbMatch = /^rgba?\(\s*([\d.]+)\s*,\s*([\d.]+)\s*,\s*([\d.]+)/i.exec(s);
  if (rgbMatch) {
    const r = Number(rgbMatch[1]);
    const g = Number(rgbMatch[2]);
    const b = Number(rgbMatch[3]);
    if (!Number.isNaN(r) && !Number.isNaN(g) && !Number.isNaN(b)) {
      return { r: clamp(Math.round(r), 0, 255), g: clamp(Math.round(g), 0, 255), b: clamp(Math.round(b), 0, 255) };
    }
  }
  return fallback;
}

function mixRgb(a: Rgb, b: Rgb, t: number): Rgb {
  const k = clamp(t, 0, 1);
  return {
    r: Math.round(a.r + (b.r - a.r) * k),
    g: Math.round(a.g + (b.g - a.g) * k),
    b: Math.round(a.b + (b.b - a.b) * k),
  };
}

function rgbCss(c: Rgb, alpha = 1): string {
  return alpha >= 0.999 ? `rgb(${c.r}, ${c.g}, ${c.b})` : `rgba(${c.r}, ${c.g}, ${c.b}, ${alpha.toFixed(3)})`;
}

function relativeLuminance(c: Rgb): number {
  return 0.299 * c.r + 0.587 * c.g + 0.114 * c.b;
}

function resolveAtomRgb(atom: Atom3DDto, isDark: boolean): Rgb {
  const fallbackHex = FALLBACK_CPK_HEX[atom.element] ?? "#8a919e";
  let rgb = parseColorToRgb(atom.cpk_color_hex, parseColorToRgb(fallbackHex, { r: 138, g: 145, b: 158 }));
  const lum = relativeLuminance(rgb);
  // Lift very dark carbons gently in obsidian dark mode so scaffolds stay legible.
  if (isDark && lum < 64) {
    rgb = mixRgb(rgb, { r: 148, g: 158, b: 174 }, 0.36);
  }
  // Give pure-white hydrogens a subtle archival paper tone in light mode so specular highlights read.
  if (!isDark && lum > 240) {
    rgb = { r: 236, g: 235, b: 230 };
  }
  return rgb;
}

function resolveVdwRadius(atom: Atom3DDto): number {
  if (typeof atom.vdw_radius_ang === "number" && atom.vdw_radius_ang > 0.2) {
    return atom.vdw_radius_ang;
  }
  return FALLBACK_VDW_ANG[atom.element] ?? 1.7;
}

function drawCylinderSegment(
  ctx: CanvasRenderingContext2D,
  x0: number,
  y0: number,
  x1: number,
  y1: number,
  radiusPx: number,
  colorRgb: Rgb,
  bgRgb: Rgb,
  isDark: boolean,
  fogAmt: number,
  dashed: boolean,
): void {
  const dx = x1 - x0;
  const dy = y1 - y0;
  const len = Math.hypot(dx, dy);
  if (len < 0.35 || radiusPx < 0.35) return;

  const nx = -dy / len;
  const ny = dx / len;
  const r = Math.max(radiusPx, 0.9);

  const fogged = mixRgb(colorRgb, bgRgb, fogAmt);
  const highlight = mixRgb(fogged, { r: 255, g: 255, b: 255 }, isDark ? 0.45 : 0.52);
  const shadow = mixRgb(fogged, { r: 12, g: 14, b: 18 }, isDark ? 0.56 : 0.44);

  const midX = (x0 + x1) * 0.5;
  const midY = (y0 + y1) * 0.5;
  // Light vector from upper-left (-0.55, -0.65 in screen coords).
  const lightSign = nx * -0.55 + ny * -0.65 >= 0 ? 1 : -1;
  const gx0 = midX + nx * r * lightSign;
  const gy0 = midY + ny * r * lightSign;
  const gx1 = midX - nx * r * lightSign;
  const gy1 = midY - ny * r * lightSign;

  const grad = ctx.createLinearGradient(gx0, gy0, gx1, gy1);
  grad.addColorStop(0, rgbCss(highlight));
  grad.addColorStop(0.38, rgbCss(fogged));
  grad.addColorStop(1, rgbCss(shadow));

  ctx.save();
  ctx.beginPath();
  ctx.lineCap = "round";
  ctx.lineWidth = r * 2;
  ctx.strokeStyle = grad;
  if (dashed) {
    const dashLen = Math.max(3, r * 2.4);
    ctx.setLineDash([dashLen, dashLen * 0.85]);
  }
  ctx.moveTo(x0, y0);
  ctx.lineTo(x1, y1);
  ctx.stroke();

  // Crisp subtle edge definition for light-colored bonds on warm-paper canvas.
  if (!isDark && relativeLuminance(fogged) > 195) {
    ctx.setLineDash([]);
    ctx.lineWidth = 0.7;
    ctx.strokeStyle = `rgba(17, 18, 20, ${(0.22 * (1 - fogAmt)).toFixed(3)})`;
    ctx.beginPath();
    ctx.moveTo(x0 + nx * r, y0 + ny * r);
    ctx.lineTo(x1 + nx * r, y1 + ny * r);
    ctx.moveTo(x0 - nx * r, y0 - ny * r);
    ctx.lineTo(x1 - nx * r, y1 - ny * r);
    ctx.stroke();
  }
  ctx.restore();
}

function drawBondHalf(
  ctx: CanvasRenderingContext2D,
  prim: Extract<RenderPrimitive, { readonly kind: "bond_half" }>,
  bgRgb: Rgb,
  isDark: boolean,
  fogAmt: number,
): void {
  const dx = prim.x1 - prim.x0;
  const dy = prim.y1 - prim.y0;
  const len = Math.hypot(dx, dy);
  if (len < 0.35) return;

  const nx = -dy / len;
  const ny = dx / len;

  if (prim.isAromatic || Math.abs(prim.order - 1.5) < 0.05) {
    const sep = Math.max(prim.radiusPx * 1.15, 2.2);
    const subR = prim.radiusPx * 0.72;
    drawCylinderSegment(
      ctx,
      prim.x0 + nx * sep,
      prim.y0 + ny * sep,
      prim.x1 + nx * sep,
      prim.y1 + ny * sep,
      subR,
      prim.colorRgb,
      bgRgb,
      isDark,
      fogAmt,
      false,
    );
    drawCylinderSegment(
      ctx,
      prim.x0 - nx * sep,
      prim.y0 - ny * sep,
      prim.x1 - nx * sep,
      prim.y1 - ny * sep,
      subR * 0.85,
      prim.colorRgb,
      bgRgb,
      isDark,
      fogAmt,
      true,
    );
    return;
  }

  if (prim.order >= 3) {
    const sep = Math.max(prim.radiusPx * 1.35, 2.6);
    const subR = prim.radiusPx * 0.56;
    for (const k of [-1, 0, 1] as const) {
      drawCylinderSegment(
        ctx,
        prim.x0 + nx * sep * k,
        prim.y0 + ny * sep * k,
        prim.x1 + nx * sep * k,
        prim.y1 + ny * sep * k,
        subR,
        prim.colorRgb,
        bgRgb,
        isDark,
        fogAmt,
        false,
      );
    }
    return;
  }

  if (prim.order >= 2) {
    const sep = Math.max(prim.radiusPx * 1.08, 2.1);
    const subR = prim.radiusPx * 0.68;
    for (const k of [-1, 1] as const) {
      drawCylinderSegment(
        ctx,
        prim.x0 + nx * sep * k,
        prim.y0 + ny * sep * k,
        prim.x1 + nx * sep * k,
        prim.y1 + ny * sep * k,
        subR,
        prim.colorRgb,
        bgRgb,
        isDark,
        fogAmt,
        false,
      );
    }
    return;
  }

  drawCylinderSegment(
    ctx,
    prim.x0,
    prim.y0,
    prim.x1,
    prim.y1,
    prim.radiusPx,
    prim.colorRgb,
    bgRgb,
    isDark,
    fogAmt,
    false,
  );
}

function drawAtomSphere(
  ctx: CanvasRenderingContext2D,
  p: ProjectedAtom,
  style: ConformerRenderStyle,
  showLabels: boolean,
  bgRgb: Rgb,
  accentRgb: Rgb,
  isDark: boolean,
  fogAmt: number,
): void {
  const sr = Math.max(p.sphereRadiusPx, 1.2);
  const fogged = mixRgb(p.baseRgb, bgRgb, fogAmt);
  const specColor = mixRgb(fogged, { r: 255, g: 255, b: 255 }, isDark ? 0.72 : 0.78);
  const litColor = mixRgb(fogged, { r: 255, g: 255, b: 255 }, 0.22);
  const deepShadow = mixRgb(fogged, { r: 10, g: 12, b: 16 }, isDark ? 0.62 : 0.48);

  // Subtle crimson stereocenter halo behind/around chiral centers when Labels are active.
  if (showLabels && p.atom.is_chiral_center) {
    const haloR = sr + (style === "stick" ? 6.5 : 4.5);
    ctx.save();
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, haloR + 3, 0, Math.PI * 2);
    ctx.fillStyle = rgbCss(accentRgb, (isDark ? 0.22 : 0.14) * (1 - fogAmt * 0.5));
    ctx.fill();

    ctx.beginPath();
    ctx.arc(p.sx, p.sy, haloR, 0, Math.PI * 2);
    ctx.lineWidth = 1.6;
    ctx.strokeStyle = rgbCss(accentRgb, 0.88 * (1 - fogAmt * 0.35));
    ctx.stroke();
    ctx.restore();
  }

  const grad = ctx.createRadialGradient(
    p.sx - sr * 0.34,
    p.sy - sr * 0.36,
    sr * 0.06,
    p.sx,
    p.sy,
    sr,
  );
  grad.addColorStop(0, rgbCss(specColor));
  grad.addColorStop(0.28, rgbCss(litColor));
  grad.addColorStop(0.72, rgbCss(fogged));
  grad.addColorStop(1, rgbCss(deepShadow));

  ctx.beginPath();
  ctx.arc(p.sx, p.sy, sr, 0, Math.PI * 2);
  ctx.fillStyle = grad;
  ctx.fill();

  // Rim stroke for separation in Space-Fill and pale spheres on warm-paper light mode.
  const lum = relativeLuminance(fogged);
  if (style === "space_fill" || (!isDark && lum > 185) || isDark) {
    ctx.lineWidth = style === "space_fill" ? 0.9 : 0.75;
    ctx.strokeStyle = isDark
      ? `rgba(255, 255, 255, ${(0.12 * (1 - fogAmt)).toFixed(3)})`
      : `rgba(17, 18, 20, ${((lum > 185 ? 0.28 : 0.14) * (1 - fogAmt)).toFixed(3)})`;
    ctx.stroke();
  }

  // Optional atom symbol label (strictly centered, fixed geometry, zero width queries).
  if (showLabels) {
    const labelText = p.atom.element;
    const fontSize = clamp(Math.round(style === "stick" ? 10.5 : sr * 0.92), 9, 14);
    ctx.save();
    ctx.font = `600 ${fontSize}px "Inter", -apple-system, BlinkMacSystemFont, sans-serif`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";

    if (style === "stick") {
      // Compact pill badge behind text so stick joints remain legible.
      const badgeR = fontSize * 0.78;
      ctx.beginPath();
      ctx.arc(p.sx, p.sy, badgeR, 0, Math.PI * 2);
      ctx.fillStyle = isDark ? "rgba(19, 22, 28, 0.84)" : "rgba(255, 255, 255, 0.88)";
      ctx.fill();
      ctx.lineWidth = 1;
      ctx.strokeStyle = p.atom.is_chiral_center
        ? rgbCss(accentRgb, 0.85)
        : rgbCss(fogged, 0.7);
      ctx.stroke();

      ctx.fillStyle = isDark ? "#eceef2" : "#111214";
      ctx.fillText(labelText, p.sx, p.sy + 0.5);
    } else {
      const darkText = lum > 142;
      ctx.fillStyle = darkText ? "#111214" : "#ffffff";
      ctx.lineWidth = 2.2;
      ctx.strokeStyle = darkText ? "rgba(255, 255, 255, 0.42)" : "rgba(12, 13, 16, 0.48)";
      ctx.strokeText(labelText, p.sx, p.sy + 0.5);
      ctx.fillText(labelText, p.sx, p.sy + 0.5);
    }

    // Optional CIP stereo descriptor badge (R / S) on upper-right of chiral center.
    if (p.atom.is_chiral_center && p.atom.cip_label) {
      const bx = p.sx + sr * 0.78 + 5;
      const by = p.sy - sr * 0.72 - 3;
      const chipR = 7;
      ctx.beginPath();
      ctx.arc(bx, by, chipR, 0, Math.PI * 2);
      ctx.fillStyle = rgbCss(accentRgb, 0.94);
      ctx.fill();
      ctx.font = `700 8.5px "JetBrains Mono", ui-monospace, monospace`;
      ctx.fillStyle = "#ffffff";
      ctx.fillText(p.atom.cip_label, bx, by + 0.5);
    }
    ctx.restore();
  }
}

function drawOrientationTriad(
  ctx: CanvasRenderingContext2D,
  rot: Mat3,
  height: number,
  isDark: boolean,
): void {
  const ox = 32;
  const oy = height - 30;
  const len = 17;

  const axes: readonly { readonly label: string; readonly vx: number; readonly vy: number; readonly vz: number; readonly color: string }[] = [
    { label: "x", vx: rot[0], vy: rot[3], vz: rot[6], color: isDark ? "#f87171" : "#c81e32" },
    { label: "y", vx: rot[1], vy: rot[4], vz: rot[7], color: isDark ? "#4ade80" : "#157347" },
    { label: "z", vx: rot[2], vy: rot[5], vz: rot[8], color: isDark ? "#60a5fa" : "#2563eb" },
  ];

  const sorted = [...axes].sort((a, b) => a.vz - b.vz);

  ctx.save();
  ctx.lineWidth = 1.4;
  ctx.lineCap = "round";
  ctx.font = `600 9px "JetBrains Mono", ui-monospace, monospace`;
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";

  for (const ax of sorted) {
    const ex = ox + ax.vx * len;
    const ey = oy - ax.vy * len;
    ctx.globalAlpha = ax.vz < 0 ? 0.48 : 0.9;
    ctx.strokeStyle = ax.color;
    ctx.beginPath();
    ctx.moveTo(ox, oy);
    ctx.lineTo(ex, ey);
    ctx.stroke();

    ctx.fillStyle = ax.color;
    ctx.fillText(ax.label, ox + ax.vx * (len + 7.5), oy - ax.vy * (len + 7.5));
  }

  ctx.globalAlpha = 0.7;
  ctx.fillStyle = isDark ? "#b6bbc6" : "#45474d";
  ctx.beginPath();
  ctx.arc(ox, oy, 2, 0, Math.PI * 2);
  ctx.fill();
  ctx.restore();
}

const STYLE_OPTIONS: readonly { readonly id: ConformerRenderStyle; readonly label: string }[] = [
  { id: "ball_and_stick", label: "Ball & Stick" },
  { id: "stick", label: "Stick" },
  { id: "space_fill", label: "Space-Fill" },
];

type DihedralTag = "cis" | "gauche" | "anticlinal" | "anti";

interface GeometryMeasurement {
  readonly distanceAng: number | null;
  readonly angleDeg: number | null;
  readonly dihedralDeg: number | null;
  readonly dihedralTag: DihedralTag | null;
}

function formatAtomShortLabel(atom: Atom3DDto, index: number): string {
  return `${atom.element}${index + 1}`;
}

function dist3d(a: Atom3DDto, b: Atom3DDto): number {
  return Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
}

function angle3dDeg(a: Atom3DDto, b: Atom3DDto, c: Atom3DDto): number | null {
  const ux = a.x - b.x;
  const uy = a.y - b.y;
  const uz = a.z - b.z;
  const vx = c.x - b.x;
  const vy = c.y - b.y;
  const vz = c.z - b.z;
  const lu = Math.hypot(ux, uy, uz);
  const lv = Math.hypot(vx, vy, vz);
  if (lu < 1e-9 || lv < 1e-9) return null;
  const cosTheta = clamp((ux * vx + uy * vy + uz * vz) / (lu * lv), -1, 1);
  return (Math.acos(cosTheta) * 180) / Math.PI;
}

function dihedral3dDeg(a: Atom3DDto, b: Atom3DDto, c: Atom3DDto, d: Atom3DDto): number | null {
  const b1x = b.x - a.x;
  const b1y = b.y - a.y;
  const b1z = b.z - a.z;
  const b2x = c.x - b.x;
  const b2y = c.y - b.y;
  const b2z = c.z - b.z;
  const b3x = d.x - c.x;
  const b3y = d.y - c.y;
  const b3z = d.z - c.z;

  const b2Len = Math.hypot(b2x, b2y, b2z);
  if (b2Len < 1e-12) return null;
  const u2x = b2x / b2Len;
  const u2y = b2y / b2Len;
  const u2z = b2z / b2Len;

  const n1x = b1y * b2z - b1z * b2y;
  const n1y = b1z * b2x - b1x * b2z;
  const n1z = b1x * b2y - b1y * b2x;
  const n2x = b2y * b3z - b2z * b3y;
  const n2y = b2z * b3x - b2x * b3z;
  const n2z = b2x * b3y - b2y * b3x;

  const n1Len = Math.hypot(n1x, n1y, n1z);
  const n2Len = Math.hypot(n2x, n2y, n2z);
  if (n1Len < 1e-12 || n2Len < 1e-12) return null;

  const n1ux = n1x / n1Len;
  const n1uy = n1y / n1Len;
  const n1uz = n1z / n1Len;
  const n2ux = n2x / n2Len;
  const n2uy = n2y / n2Len;
  const n2uz = n2z / n2Len;

  const cx = n1uy * n2uz - n1uz * n2uy;
  const cy = n1uz * n2ux - n1ux * n2uz;
  const cz = n1ux * n2uy - n1uy * n2ux;

  const x = n1ux * n2ux + n1uy * n2uy + n1uz * n2uz;
  const y = u2x * cx + u2y * cy + u2z * cz;
  let deg = (Math.atan2(y, x) * 180) / Math.PI;
  if (!Number.isFinite(deg)) return null;
  if (deg <= -180 + 1e-9) deg = 180;
  else if (Math.abs(deg) < 1e-9) deg = 0;
  return deg;
}

function classifyDihedralTag(deg: number): DihedralTag {
  const absDeg = Math.abs(deg);
  if (absDeg < 30) return "cis";
  if (absDeg < 90) return "gauche";
  if (absDeg < 150) return "anticlinal";
  return "anti";
}

function classifyNoeBucket(rEff: number): NoeIntensityBucket {
  if (rEff < 2.5) return "strong";
  if (rEff < 3.5) return "medium";
  if (rEff <= 5.0) return "weak";
  return "very_weak";
}

function resolveForceFieldBadge(
  ensembleMethod?: string | null,
  forceField?: string | null,
  conformerMethod?: string | null,
): { readonly label: string; readonly isEtkdg: boolean; readonly raw: string } {
  const raw = (ensembleMethod || forceField || conformerMethod || "").trim();
  const lower = raw.toLowerCase();
  if (lower.includes("etkdg") && lower.includes("uff") && !lower.includes("mmff")) {
    return { label: "ETKDGv3 + UFF", isEtkdg: true, raw };
  }
  if (lower.includes("etkdg") || lower.includes("mmff94")) {
    return { label: "ETKDGv3 + MMFF94s", isEtkdg: true, raw };
  }
  return { label: "Pure-Rust Fallback", isEtkdg: false, raw: raw || "pure_rust_fallback" };
}

function computeLocalBoltzmannNoes(
  activeConformer: Conformer3DDto | null,
  ensemble: ConformerEnsembleDto | null | undefined,
): readonly BoltzmannNoeDistanceDto[] {
  const frames: readonly { readonly atoms: readonly Atom3DDto[]; readonly weight: number }[] =
    ensemble && ensemble.conformers.length > 0
      ? ensemble.conformers.map((c) => ({
          atoms: c.conformer.atoms,
          weight: Number.isFinite(c.boltzmann_weight) && c.boltzmann_weight > 0 ? c.boltzmann_weight : 0,
        }))
      : activeConformer
        ? [{ atoms: activeConformer.atoms, weight: 1.0 }]
        : [];

  if (frames.length === 0) return [];
  const refAtoms = frames[0]!.atoms;
  const hIndices: number[] = [];
  for (let i = 0; i < refAtoms.length; i += 1) {
    if (refAtoms[i]?.element === "H") {
      hIndices.push(i);
    }
  }
  if (hIndices.length < 2) return [];

  const parentOf = new Map<number, number>();
  const refBonds = ensemble?.conformers[0]?.conformer.bonds ?? activeConformer?.bonds ?? [];
  for (const b of refBonds) {
    const a = refAtoms[b.from_index];
    const c = refAtoms[b.to_index];
    if (!a || !c) continue;
    if (a.element === "H" && c.element !== "H") parentOf.set(b.from_index, b.to_index);
    if (c.element === "H" && a.element !== "H") parentOf.set(b.to_index, b.from_index);
  }

  let totalWeight = 0;
  for (const f of frames) totalWeight += f.weight;
  const normFrames =
    totalWeight > 1e-12
      ? frames.map((f) => ({ atoms: f.atoms, weight: f.weight / totalWeight }))
      : frames.map((f) => ({ atoms: f.atoms, weight: 1 / frames.length }));

  const out: BoltzmannNoeDistanceDto[] = [];
  for (let aIdx = 0; aIdx < hIndices.length; aIdx += 1) {
    const i = hIndices[aIdx]!;
    for (let bIdx = aIdx + 1; bIdx < hIndices.length; bIdx += 1) {
      const j = hIndices[bIdx]!;
      const pI = parentOf.get(i) ?? null;
      const pJ = parentOf.get(j) ?? null;
      if (pI !== null && pI === pJ) continue;

      let sumInvR6 = 0;
      let minD = Infinity;
      let maxD = 0;
      let valid = true;
      for (const frame of normFrames) {
        const ai = frame.atoms[i];
        const aj = frame.atoms[j];
        if (!ai || !aj) {
          valid = false;
          break;
        }
        const d = dist3d(ai, aj);
        if (d < 0.25) {
          valid = false;
          break;
        }
        if (d < minD) minD = d;
        if (d > maxD) maxD = d;
        sumInvR6 += frame.weight * Math.pow(d, -6);
      }
      if (!valid || sumInvR6 <= 0) continue;
      const rEff = Math.pow(sumInvR6, -1 / 6);
      if (!Number.isFinite(rEff) || rEff > 5.0) continue;

      const labelI =
        pI !== null && refAtoms[pI]
          ? `H(${refAtoms[pI]!.element}${pI + 1})`
          : `H${i + 1}`;
      const labelJ =
        pJ !== null && refAtoms[pJ]
          ? `H(${refAtoms[pJ]!.element}${pJ + 1})`
          : `H${j + 1}`;

      out.push({
        atom_i: i,
        atom_j: j,
        label_i: labelI,
        label_j: labelJ,
        heavy_parent_i: pI,
        heavy_parent_j: pJ,
        r_eff_angstrom: rEff,
        min_distance_angstrom: minD,
        max_distance_angstrom: maxD,
        relative_intensity: Math.pow(2.0 / rEff, 6),
        intensity_class: classifyNoeBucket(rEff),
      });
    }
  }

  out.sort((u, v) => u.r_eff_angstrom - v.r_eff_angstrom);
  return out.slice(0, 60);
}

function traceRoundedRect(
  ctx: CanvasRenderingContext2D,
  x: number,
  y: number,
  w: number,
  h: number,
  r: number,
): void {
  const rad = Math.min(r, w * 0.5, h * 0.5);
  ctx.beginPath();
  ctx.moveTo(x + rad, y);
  ctx.lineTo(x + w - rad, y);
  ctx.quadraticCurveTo(x + w, y, x + w, y + rad);
  ctx.lineTo(x + w, y + h - rad);
  ctx.quadraticCurveTo(x + w, y + h, x + w - rad, y + h);
  ctx.lineTo(x + rad, y + h);
  ctx.quadraticCurveTo(x, y + h, x, y + h - rad);
  ctx.lineTo(x, y + rad);
  ctx.quadraticCurveTo(x, y, x + rad, y);
  ctx.closePath();
}

function drawMeasureOverlay(
  ctx: CanvasRenderingContext2D,
  projectedByIndex: readonly (ProjectedAtom | null)[],
  pickedIndices: readonly number[],
  measurement: GeometryMeasurement,
  noeHighlight: BoltzmannNoeDistanceDto | null,
  isDark: boolean,
): void {
  const accent = isDark ? "#38bdf8" : "#0284c7";
  const badgeBg = isDark ? "rgba(15, 23, 42, 0.9)" : "rgba(255, 255, 255, 0.94)";
  const badgeFg = isDark ? "#f8fafc" : "#0f172a";

  if (noeHighlight) {
    const pa = projectedByIndex[noeHighlight.atom_i];
    const pb = projectedByIndex[noeHighlight.atom_j];
    if (pa && pb) {
      const noeColor =
        noeHighlight.r_eff_angstrom < 2.5
          ? isDark ? "#f87171" : "#dc2626"
          : noeHighlight.r_eff_angstrom < 3.5
            ? isDark ? "#fbbf24" : "#d97706"
            : isDark ? "#60a5fa" : "#2563eb";
      ctx.save();
      ctx.strokeStyle = noeColor;
      ctx.lineWidth = 2;
      ctx.setLineDash([5, 4]);
      ctx.beginPath();
      ctx.moveTo(pa.sx, pa.sy);
      ctx.lineTo(pb.sx, pb.sy);
      ctx.stroke();
      ctx.setLineDash([]);
      for (const pt of [pa, pb]) {
        ctx.beginPath();
        ctx.arc(pt.sx, pt.sy, pt.sphereRadiusPx + 4.5, 0, Math.PI * 2);
        ctx.stroke();
      }
      const mx = (pa.sx + pb.sx) * 0.5;
      const my = (pa.sy + pb.sy) * 0.5;
      const lbl = `${noeHighlight.r_eff_angstrom.toFixed(2)} Å`;
      ctx.font = `700 10px "JetBrains Mono", ui-monospace, monospace`;
      const w = Math.max(46, lbl.length * 6.4 + 10);
      ctx.fillStyle = badgeBg;
      ctx.strokeStyle = noeColor;
      ctx.lineWidth = 1.2;
      traceRoundedRect(ctx, mx - w * 0.5, my - 9, w, 18, 9);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = noeColor;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(lbl, mx, my + 0.5);
      ctx.restore();
    }
  }

  if (pickedIndices.length === 0) return;
  const pts: ProjectedAtom[] = [];
  for (const idx of pickedIndices) {
    const p = projectedByIndex[idx];
    if (p) pts.push(p);
  }
  if (pts.length === 0) return;

  ctx.save();
  if (pts.length >= 2) {
    ctx.strokeStyle = accent;
    ctx.lineWidth = 2;
    ctx.setLineDash([5, 3]);
    ctx.beginPath();
    ctx.moveTo(pts[0]!.sx, pts[0]!.sy);
    for (let i = 1; i < pts.length; i += 1) {
      ctx.lineTo(pts[i]!.sx, pts[i]!.sy);
    }
    ctx.stroke();
    ctx.setLineDash([]);
  }

  for (let i = 0; i < pts.length; i += 1) {
    const p = pts[i]!;
    const r = Math.max(p.sphereRadiusPx + 4, 8);
    ctx.beginPath();
    ctx.arc(p.sx, p.sy, r, 0, Math.PI * 2);
    ctx.lineWidth = 2.2;
    ctx.strokeStyle = accent;
    ctx.stroke();

    const bx = p.sx + r * 0.72 + 4;
    const by = p.sy - r * 0.72 - 3;
    ctx.beginPath();
    ctx.arc(bx, by, 7.5, 0, Math.PI * 2);
    ctx.fillStyle = accent;
    ctx.fill();
    ctx.font = `700 9px "JetBrains Mono", ui-monospace, monospace`;
    ctx.fillStyle = "#ffffff";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(String(i + 1), bx, by + 0.5);
  }

  let labelText: string | null = null;
  let lx = 0;
  let ly = 0;
  if (pts.length === 2 && measurement.distanceAng !== null) {
    labelText = `${measurement.distanceAng.toFixed(3)} Å`;
    lx = (pts[0]!.sx + pts[1]!.sx) * 0.5;
    ly = (pts[0]!.sy + pts[1]!.sy) * 0.5 - 12;
  } else if (pts.length === 3 && measurement.angleDeg !== null) {
    labelText = `∠ ${measurement.angleDeg.toFixed(1)}°`;
    lx = pts[1]!.sx;
    ly = pts[1]!.sy - Math.max(pts[1]!.sphereRadiusPx + 16, 22);
  } else if (pts.length === 4 && measurement.dihedralDeg !== null) {
    labelText = `φ ${measurement.dihedralDeg.toFixed(1)}° (${measurement.dihedralTag ?? ""})`;
    lx = (pts[1]!.sx + pts[2]!.sx) * 0.5;
    ly = (pts[1]!.sy + pts[2]!.sy) * 0.5 - 14;
  }

  if (labelText) {
    ctx.font = `700 10.5px "JetBrains Mono", ui-monospace, monospace`;
    const w = Math.max(56, labelText.length * 6.5 + 14);
    ctx.fillStyle = badgeBg;
    ctx.strokeStyle = accent;
    ctx.lineWidth = 1.4;
    traceRoundedRect(ctx, lx - w * 0.5, ly - 10, w, 20, 10);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = badgeFg;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(labelText, lx, ly + 0.5);
  }
  ctx.restore();
}

export const Conformer3DModal: React.FC<Conformer3DModalProps> = ({
  open,
  loading = false,
  conformer,
  title,
  includeHydrogens,
  onToggleHydrogens,
  onExportXyz,
  onCopyXyz,
  onClose,
  ensemble,
  activeConformerIndex,
  onSelectConformer,
  onGenerateEnsemble,
  noeDistances,
}) => {
  const [renderStyle, setRenderStyle] = useState<ConformerRenderStyle>("ball_and_stick");
  const [showLabels, setShowLabels] = useState<boolean>(false);
  const [isDragging, setIsDragging] = useState<boolean>(false);
  const [exportBusy, setExportBusy] = useState<boolean>(false);
  const [savedFeedback, setSavedFeedback] = useState<boolean>(false);
  const [localConformerIdx, setLocalConformerIdx] = useState<number>(0);
  const [measureMode, setMeasureMode] = useState<boolean>(false);
  const [pickedAtoms, setPickedAtoms] = useState<readonly number[]>([]);
  const [noeOpen, setNoeOpen] = useState<boolean>(false);
  const [selectedNoeKey, setSelectedNoeKey] = useState<string | null>(null);
  const [ensembleBusy, setEnsembleBusy] = useState<boolean>(false);

  const stageRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const rotRef = useRef<Mat3>(createDefaultRotation());
  const zoomRef = useRef<number>(1.0);
  const dragRef = useRef<{
    active: boolean;
    lastX: number;
    lastY: number;
    startX: number;
    startY: number;
    movedPx: number;
  }>({
    active: false,
    lastX: 0,
    lastY: 0,
    startX: 0,
    startY: 0,
    movedPx: 0,
  });
  const projectedAtomsRef = useRef<readonly ProjectedAtom[]>([]);
  const themeCacheRef = useRef<{ isDark: boolean; bgRgb: Rgb; accentRgb: Rgb } | null>(null);
  const wasOpenRef = useRef<boolean>(false);
  const copyTimerRef = useRef<number | null>(null);

  const effectiveConformerIdx = useMemo(() => {
    const count = ensemble?.conformers.length ?? 0;
    if (count === 0) return 0;
    const raw = activeConformerIndex ?? localConformerIdx;
    return clamp(Math.floor(raw), 0, count - 1);
  }, [ensemble, activeConformerIndex, localConformerIdx]);

  const activeEnsembleEntry =
    ensemble && ensemble.conformers.length > 0
      ? ensemble.conformers[effectiveConformerIdx] ?? null
      : null;

  const activeConformer: Conformer3DDto | null = activeEnsembleEntry?.conformer ?? conformer;

  const isOpen = open !== undefined ? open : activeConformer !== null;
  const exportHandler = onExportXyz ?? onCopyXyz;

  const resolvedNoeDistances = useMemo<readonly BoltzmannNoeDistanceDto[]>(() => {
    if (noeDistances && noeDistances.length > 0) return noeDistances;
    if (ensemble?.noe_distances && ensemble.noe_distances.length > 0) {
      return ensemble.noe_distances;
    }
    return computeLocalBoltzmannNoes(activeConformer, ensemble);
  }, [noeDistances, ensemble, activeConformer]);

  const highlightedNoe = useMemo(() => {
    if (!selectedNoeKey) return null;
    return (
      resolvedNoeDistances.find((d) => `${d.atom_i}:${d.atom_j}` === selectedNoeKey) ?? null
    );
  }, [selectedNoeKey, resolvedNoeDistances]);

  const measurement = useMemo<GeometryMeasurement>(() => {
    if (!activeConformer || pickedAtoms.length < 2) {
      return { distanceAng: null, angleDeg: null, dihedralDeg: null, dihedralTag: null };
    }
    const a0 = activeConformer.atoms[pickedAtoms[0]!];
    const a1 = activeConformer.atoms[pickedAtoms[1]!];
    if (!a0 || !a1) {
      return { distanceAng: null, angleDeg: null, dihedralDeg: null, dihedralTag: null };
    }
    const distanceAng = dist3d(a0, a1);
    let angleDeg: number | null = null;
    let dihedralDeg: number | null = null;
    let dihedralTag: DihedralTag | null = null;

    if (pickedAtoms.length >= 3) {
      const a2 = activeConformer.atoms[pickedAtoms[2]!];
      if (a2) {
        angleDeg = angle3dDeg(a0, a1, a2);
        if (pickedAtoms.length >= 4) {
          const a3 = activeConformer.atoms[pickedAtoms[3]!];
          if (a3) {
            dihedralDeg = dihedral3dDeg(a0, a1, a2, a3);
            if (dihedralDeg !== null) {
              dihedralTag = classifyDihedralTag(dihedralDeg);
            }
          }
        }
      }
    }
    return { distanceAng, angleDeg, dihedralDeg, dihedralTag };
  }, [activeConformer, pickedAtoms]);

  const forceFieldBadge = useMemo(
    () =>
      resolveForceFieldBadge(
        ensemble?.method,
        activeEnsembleEntry?.force_field,
        activeConformer?.method,
      ),
    [ensemble?.method, activeEnsembleEntry?.force_field, activeConformer?.method],
  );

  useEffect(() => {
    const n = activeConformer?.atoms.length ?? 0;
    setPickedAtoms((prev) => prev.filter((idx) => idx >= 0 && idx < n));
  }, [activeConformer?.atoms.length]);

  const refreshThemeCache = useCallback(() => {
    const el = canvasRef.current ?? stageRef.current ?? document.documentElement;
    const isDark = document.documentElement.getAttribute("data-theme") === "dark";
    const computed = window.getComputedStyle(el);
    const bgRgb = parseColorToRgb(
      computed.getPropertyValue("--bg-canvas"),
      isDark ? { r: 12, g: 13, b: 16 } : { r: 255, g: 255, b: 255 },
    );
    const accentRgb = parseColorToRgb(
      computed.getPropertyValue("--accent"),
      isDark ? { r: 217, g: 45, b: 58 } : { r: 200, g: 30, b: 50 },
    );
    const cached = { isDark, bgRgb, accentRgb };
    themeCacheRef.current = cached;
    return cached;
  }, []);

  // Reset camera cleanly only when modal opens from closed -> open (preserves angle on H toggle).
  useEffect(() => {
    if (isOpen && !wasOpenRef.current) {
      rotRef.current = createDefaultRotation();
      zoomRef.current = 1.0;
      setExportBusy(false);
      setSavedFeedback(false);
      setPickedAtoms([]);
      setSelectedNoeKey(null);
      themeCacheRef.current = null;
    }
    wasOpenRef.current = isOpen;
  }, [isOpen]);

  useEffect(() => {
    return () => {
      if (copyTimerRef.current !== null) {
        window.clearTimeout(copyTimerRef.current);
      }
    };
  }, []);

  const stats = useMemo(() => {
    if (!activeConformer) {
      return { total: 0, heavy: 0, chiral: 0 };
    }
    let computedHeavy = 0;
    let chiral = 0;
    for (const a of activeConformer.atoms) {
      if (a.element !== "H") computedHeavy += 1;
      if (a.is_chiral_center) chiral += 1;
    }
    return {
      total: activeConformer.total_atom_count ?? activeConformer.atoms.length,
      heavy: activeConformer.heavy_atom_count ?? computedHeavy,
      chiral,
    };
  }, [activeConformer]);

  const drawScene = useCallback(() => {
    const canvas = canvasRef.current;
    const stage = stageRef.current;
    if (!canvas || !stage || !activeConformer) return;

    const rect = stage.getBoundingClientRect();
    const cssW = Math.max(1, Math.floor(rect.width));
    const cssH = Math.max(1, Math.floor(rect.height));
    const dpr = clamp(window.devicePixelRatio || 1, 1, 3);
    const backingW = Math.round(cssW * dpr);
    const backingH = Math.round(cssH * dpr);

    if (canvas.width !== backingW || canvas.height !== backingH) {
      canvas.width = backingW;
      canvas.height = backingH;
    }

    const ctx = canvas.getContext("2d");
    if (!ctx) return;

    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const { isDark, bgRgb, accentRgb } = themeCacheRef.current ?? refreshThemeCache();

    // Archival studio subtle radial backdrop.
    const bgCenter = mixRgb(bgRgb, isDark ? { r: 34, g: 40, b: 52 } : { r: 247, g: 245, b: 240 }, isDark ? 0.45 : 0.35);
    const bgGrad = ctx.createRadialGradient(
      cssW * 0.5,
      cssH * 0.46,
      Math.min(cssW, cssH) * 0.05,
      cssW * 0.5,
      cssH * 0.5,
      Math.max(cssW, cssH) * 0.72,
    );
    bgGrad.addColorStop(0, rgbCss(bgCenter));
    bgGrad.addColorStop(1, rgbCss(bgRgb));
    ctx.fillStyle = bgGrad;
    ctx.fillRect(0, 0, cssW, cssH);

    if (activeConformer.atoms.length === 0) {
      projectedAtomsRef.current = [];
      return;
    }

    const hasHeavyAtoms = activeConformer.atoms.some((a) => a.element !== "H");
    const visibleMask: boolean[] = activeConformer.atoms.map(
      (a) => includeHydrogens || !hasHeavyAtoms || a.element !== "H",
    );

    // Anchor centroid on heavy atoms (when present) so toggling Show H never shifts the scaffold.
    let cx = 0;
    let cy = 0;
    let cz = 0;
    let anchorCount = 0;
    for (let i = 0; i < activeConformer.atoms.length; i += 1) {
      const a = activeConformer.atoms[i];
      if (!a) continue;
      if (hasHeavyAtoms && a.element === "H") continue;
      cx += a.x;
      cy += a.y;
      cz += a.z;
      anchorCount += 1;
    }
    if (anchorCount === 0) {
      for (const a of activeConformer.atoms) {
        cx += a.x;
        cy += a.y;
        cz += a.z;
      }
      anchorCount = activeConformer.atoms.length;
    }
    cx /= anchorCount;
    cy /= anchorCount;
    cz /= anchorCount;

    // Bounding radius across all atoms (keeps framing steady across Show H & style switches).
    let maxDist = 1.4;
    for (const a of activeConformer.atoms) {
      const d = Math.hypot(a.x - cx, a.y - cy, a.z - cz) + resolveVdwRadius(a) * 0.45;
      if (d > maxDist) maxDist = d;
    }

    const rot = rotRef.current;
    const zoom = zoomRef.current;
    const camDist = Math.max(maxDist * 3.6, 8.5);
    const baseScale = (Math.min(cssW, cssH) * 0.39) / maxDist;
    const centerX = cssW * 0.5;
    const centerY = cssH * 0.5;

    const projectedByIndex: (ProjectedAtom | null)[] = new Array(activeConformer.atoms.length).fill(null);
    const projectedList: ProjectedAtom[] = [];
    const primitives: RenderPrimitive[] = [];

    for (let i = 0; i < activeConformer.atoms.length; i += 1) {
      const atom = activeConformer.atoms[i];
      if (!atom || !visibleMask[i]) continue;

      const lx = atom.x - cx;
      const ly = atom.y - cy;
      const lz = atom.z - cz;

      const rx = rot[0] * lx + rot[1] * ly + rot[2] * lz;
      const ry = rot[3] * lx + rot[4] * ly + rot[5] * lz;
      const rz = rot[6] * lx + rot[7] * ly + rot[8] * lz;

      const persp = camDist / Math.max(camDist - rz, 0.75);
      const sx = centerX + rx * baseScale * zoom * persp;
      const sy = centerY - ry * baseScale * zoom * persp;

      const vdw = resolveVdwRadius(atom);
      let radiusAng: number;
      if (renderStyle === "space_fill") {
        radiusAng = vdw * 0.92;
      } else if (renderStyle === "stick") {
        radiusAng = 0.165;
      } else {
        radiusAng = clamp(vdw * 0.255, 0.24, 0.54);
      }

      const proj: ProjectedAtom = {
        index: i,
        atom,
        rx,
        ry,
        rz,
        sx,
        sy,
        persp,
        sphereRadiusPx: radiusAng * baseScale * zoom * persp,
        vdwRadiusAng: vdw,
        baseRgb: resolveAtomRgb(atom, isDark),
      };

      projectedByIndex[i] = proj;
      projectedList.push(proj);
      primitives.push({
        kind: "atom",
        zSort: rz,
        atom: proj,
      });
    }

    projectedAtomsRef.current = projectedList;

    // Split-color bond cylinders (omitted in Space-Fill CPK mode).
    if (renderStyle !== "space_fill") {
      const bondRadiusAng = renderStyle === "stick" ? 0.165 : 0.105;

      for (const bond of activeConformer.bonds) {
        const a = projectedByIndex[bond.from_index];
        const b = projectedByIndex[bond.to_index];
        if (!a || !b) continue;

        const mx = (a.rx + b.rx) * 0.5;
        const my = (a.ry + b.ry) * 0.5;
        const mz = (a.rz + b.rz) * 0.5;
        const mPersp = camDist / Math.max(camDist - mz, 0.75);
        const msx = centerX + mx * baseScale * zoom * mPersp;
        const msy = centerY - my * baseScale * zoom * mPersp;

        const avgRadiusA = bondRadiusAng * baseScale * zoom * ((a.persp + mPersp) * 0.5);
        const avgRadiusB = bondRadiusAng * baseScale * zoom * ((b.persp + mPersp) * 0.5);
        const isArom = Boolean(bond.is_aromatic) || Math.abs(bond.order - 1.5) < 0.05;

        primitives.push({
          kind: "bond_half",
          zSort: (a.rz + mz) * 0.5 - 0.015,
          x0: a.sx,
          y0: a.sy,
          x1: msx,
          y1: msy,
          radiusPx: avgRadiusA,
          colorRgb: a.baseRgb,
          order: bond.order,
          isAromatic: isArom,
          depthMid: (a.rz + mz) * 0.5,
        });

        primitives.push({
          kind: "bond_half",
          zSort: (b.rz + mz) * 0.5 - 0.015,
          x0: msx,
          y0: msy,
          x1: b.sx,
          y1: b.sy,
          radiusPx: avgRadiusB,
          colorRgb: b.baseRgb,
          order: bond.order,
          isAromatic: isArom,
          depthMid: (b.rz + mz) * 0.5,
        });
      }
    }

    // Painter's algorithm: back-to-front depth sort.
    primitives.sort((u, v) => u.zSort - v.zSort);

    const depthSpan = Math.max(maxDist * 2.1, 2.5);
    const fogStrength = isDark ? 0.38 : 0.3;

    for (const prim of primitives) {
      const depthT = clamp((maxDist - prim.zSort) / depthSpan, 0, 1);
      const fogAmt = depthT * fogStrength;

      if (prim.kind === "bond_half") {
        drawBondHalf(ctx, prim, bgRgb, isDark, fogAmt);
      } else {
        drawAtomSphere(ctx, prim.atom, renderStyle, showLabels, bgRgb, accentRgb, isDark, fogAmt);
      }
    }

    drawMeasureOverlay(ctx, projectedByIndex, pickedAtoms, measurement, highlightedNoe, isDark);
    drawOrientationTriad(ctx, rot, cssH, isDark);
  }, [
    activeConformer,
    includeHydrogens,
    renderStyle,
    showLabels,
    pickedAtoms,
    measurement,
    highlightedNoe,
    refreshThemeCache,
  ]);

  const resetView = useCallback(() => {
    rotRef.current = createDefaultRotation();
    zoomRef.current = 1.0;
    drawScene();
  }, [drawScene]);

  // Redraw immediately on prop/state changes (strictly event-driven, 0 Hz idle).
  useEffect(() => {
    if (!isOpen || !activeConformer) return;
    refreshThemeCache();
    drawScene();
  }, [isOpen, activeConformer, drawScene, refreshThemeCache]);

  // Redraw on container resize and theme switches (refreshes cached RGBs only on theme change).
  useEffect(() => {
    if (!isOpen || !activeConformer) return;
    const stage = stageRef.current;
    if (!stage) return;

    const ro = new ResizeObserver(() => {
      drawScene();
    });
    ro.observe(stage);

    const mo = new MutationObserver(() => {
      refreshThemeCache();
      drawScene();
    });
    mo.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });

    return () => {
      ro.disconnect();
      mo.disconnect();
    };
  }, [isOpen, activeConformer, drawScene, refreshThemeCache]);

  // Non-passive wheel listener for smooth pinch/scroll zoom without scrolling the backdrop.
  useEffect(() => {
    if (!isOpen || !activeConformer) return;
    const canvas = canvasRef.current;
    if (!canvas) return;

    const onWheel = (e: WheelEvent): void => {
      e.preventDefault();
      const unitScale = e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 120 : 1;
      const dy = e.deltaY * unitScale;
      const factor = Math.exp(-dy * 0.002);
      zoomRef.current = clamp(zoomRef.current * factor, 0.35, 4.8);
      drawScene();
    };

    canvas.addEventListener("wheel", onWheel, { passive: false });
    return () => canvas.removeEventListener("wheel", onWheel);
  }, [isOpen, activeConformer, drawScene]);

  // Keyboard shortcuts: Esc closes; R resets view; L toggles labels; H toggles hydrogens; M toggles measure; 1/2/3 switches style.
  useEffect(() => {
    if (!isOpen) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
        return;
      }
      if (!activeConformer) return;
      if (e.metaKey || e.ctrlKey || e.altKey) return;
      const key = e.key.toLowerCase();
      if (key === "r") {
        e.preventDefault();
        e.stopPropagation();
        resetView();
      } else if (key === "l") {
        e.preventDefault();
        e.stopPropagation();
        setShowLabels((prev) => !prev);
      } else if (key === "h") {
        e.preventDefault();
        e.stopPropagation();
        onToggleHydrogens(!includeHydrogens);
      } else if (key === "m") {
        e.preventDefault();
        e.stopPropagation();
        setMeasureMode((prev) => !prev);
      } else if (key === "1") {
        e.preventDefault();
        e.stopPropagation();
        setRenderStyle("ball_and_stick");
      } else if (key === "2") {
        e.preventDefault();
        e.stopPropagation();
        setRenderStyle("stick");
      } else if (key === "3") {
        e.preventDefault();
        e.stopPropagation();
        setRenderStyle("space_fill");
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [isOpen, activeConformer, includeHydrogens, onClose, onToggleHydrogens, resetView]);

  const pickAtomAtCanvasPoint = (clientX: number, clientY: number): void => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const rect = canvas.getBoundingClientRect();
    const x = clientX - rect.left;
    const y = clientY - rect.top;

    let hit: ProjectedAtom | null = null;
    for (const p of projectedAtomsRef.current) {
      const hitRadius = Math.max(p.sphereRadiusPx + 5, 11);
      const d = Math.hypot(x - p.sx, y - p.sy);
      if (d <= hitRadius && (!hit || p.rz > hit.rz)) {
        hit = p;
      }
    }
    if (!hit) return;

    const hitIdx = hit.index;
    setPickedAtoms((prev) => {
      if (prev.includes(hitIdx)) {
        return prev.filter((i) => i !== hitIdx);
      }
      if (prev.length >= 4) {
        return [hitIdx];
      }
      return [...prev, hitIdx];
    });
  };

  const handlePointerDown = (e: React.PointerEvent<HTMLCanvasElement>): void => {
    if (e.button !== 0) return;
    dragRef.current = {
      active: true,
      lastX: e.clientX,
      lastY: e.clientY,
      startX: e.clientX,
      startY: e.clientY,
      movedPx: 0,
    };
    setIsDragging(true);
    try {
      e.currentTarget.setPointerCapture(e.pointerId);
    } catch {
      // Ignore synthetic events without active pointer capture support.
    }
  };

  const handlePointerMove = (e: React.PointerEvent<HTMLCanvasElement>): void => {
    if (!dragRef.current.active) return;
    const dx = e.clientX - dragRef.current.lastX;
    const dy = e.clientY - dragRef.current.lastY;
    if (dx === 0 && dy === 0) return;

    dragRef.current.lastX = e.clientX;
    dragRef.current.lastY = e.clientY;
    dragRef.current.movedPx += Math.hypot(dx, dy);

    const sens = 0.0085;
    const step = mulMat3(rotX(dy * sens), rotY(dx * sens));
    rotRef.current = orthonormalize(mulMat3(step, rotRef.current));
    drawScene();
  };

  const handlePointerEnd = (e: React.PointerEvent<HTMLCanvasElement>): void => {
    if (!dragRef.current.active) return;
    const wasClick = dragRef.current.movedPx < 5;
    dragRef.current.active = false;
    setIsDragging(false);
    try {
      if (e.currentTarget.hasPointerCapture(e.pointerId)) {
        e.currentTarget.releasePointerCapture(e.pointerId);
      }
    } catch {
      // Ignore synthetic pointer releases.
    }
    if (wasClick && measureMode) {
      pickAtomAtCanvasPoint(e.clientX, e.clientY);
    }
  };

  const handleSelectConformerClick = (idx: number): void => {
    setLocalConformerIdx(idx);
    onSelectConformer?.(idx);
  };

  const handleGenerateEnsembleClick = async (): Promise<void> => {
    if (!onGenerateEnsemble || ensembleBusy) return;
    setEnsembleBusy(true);
    try {
      await onGenerateEnsemble();
    } finally {
      setEnsembleBusy(false);
    }
  };

  const handleExportXyzClick = async (): Promise<void> => {
    if (!exportHandler || exportBusy) return;
    setExportBusy(true);
    setSavedFeedback(false);
    try {
      const result = await exportHandler();
      if (result === false) return;
      setSavedFeedback(true);
      if (copyTimerRef.current !== null) {
        window.clearTimeout(copyTimerRef.current);
      }
      copyTimerRef.current = window.setTimeout(() => {
        setSavedFeedback(false);
        copyTimerRef.current = null;
      }, 1800);
    } catch {
      // Parent handler surfaces any export error cleanly.
    } finally {
      setExportBusy(false);
    }
  };

  if (!isOpen) return null;

  const hasAtoms = Boolean(activeConformer && activeConformer.atoms.length > 0);
  const canExport = hasAtoms && !loading && !exportBusy && Boolean(exportHandler);
  const ensembleList = ensemble?.conformers ?? [];
  const strongNoeCount = resolvedNoeDistances.filter((d) => d.r_eff_angstrom < 2.5).length;
  const mediumNoeCount = resolvedNoeDistances.filter(
    (d) => d.r_eff_angstrom >= 2.5 && d.r_eff_angstrom < 3.5,
  ).length;
  const weakNoeCount = resolvedNoeDistances.filter(
    (d) => d.r_eff_angstrom >= 3.5 && d.r_eff_angstrom <= 5.0,
  ).length;

  return (
    <div
      className="palette-backdrop export-backdrop"
      style={{ alignItems: "center", paddingTop: 20, paddingBottom: 20 }}
      onClick={onClose}
    >
      <style>{`@keyframes bs-c3d-spin { to { transform: rotate(360deg); } }`}</style>
      <div
        role="dialog"
        aria-modal="true"
        aria-label={`3D Conformer Viewer: ${title}`}
        onClick={(e) => e.stopPropagation()}
        style={{
          width: "min(820px, 94vw)",
          height: "min(680px, 90vh)",
          background: "var(--bg-elevated)",
          border: "1px solid var(--border-strong)",
          borderRadius: 12,
          boxShadow: "0 24px 56px rgba(var(--shadow-rgb), 0.28)",
          display: "flex",
          flexDirection: "column",
          overflow: "hidden",
        }}
      >
        {/* Header bar */}
        <header
          style={{
            display: "flex",
            alignItems: "center",
            justifyContent: "space-between",
            gap: 12,
            padding: "10px 14px",
            background: "var(--bg-panel)",
            borderBottom: "1px solid var(--border-subtle)",
            flexShrink: 0,
            flexWrap: "wrap",
          }}
        >
          <div style={{ display: "flex", alignItems: "center", gap: 8, minWidth: 0, flex: "1 1 160px" }}>
            <span
              style={{
                width: 7,
                height: 7,
                borderRadius: "50%",
                background: "var(--accent)",
                flexShrink: 0,
              }}
            />
            <strong
              title={title}
              style={{
                fontSize: 13,
                fontWeight: 600,
                color: "var(--ink-primary)",
                whiteSpace: "nowrap",
                overflow: "hidden",
                textOverflow: "ellipsis",
              }}
            >
              {title || "3D Conformer"}
            </strong>
            <span
              className="mono"
              title={`Engine: ${forceFieldBadge.raw}`}
              style={{
                fontSize: 10,
                padding: "2px 7px",
                borderRadius: 999,
                background: forceFieldBadge.isEtkdg ? "var(--info-bg)" : "var(--bg-segmented)",
                border: forceFieldBadge.isEtkdg
                  ? "1px solid var(--selection-soft)"
                  : "1px solid var(--border-subtle)",
                color: forceFieldBadge.isEtkdg ? "var(--info-ink)" : "var(--ink-secondary)",
                whiteSpace: "nowrap",
                flexShrink: 0,
                fontWeight: 600,
              }}
            >
              {loading && !activeConformer ? "3D · Generating…" : forceFieldBadge.label}
            </span>
            {typeof (activeEnsembleEntry?.energy_kcal_mol ?? activeConformer?.energy_kcal_mol) === "number" &&
              Number.isFinite(activeEnsembleEntry?.energy_kcal_mol ?? activeConformer?.energy_kcal_mol) && (
                <span
                  className="mono"
                  style={{
                    fontSize: 10,
                    color: "var(--ink-muted)",
                    whiteSpace: "nowrap",
                    flexShrink: 0,
                  }}
                >
                  {(activeEnsembleEntry?.energy_kcal_mol ?? activeConformer?.energy_kcal_mol)!.toFixed(1)} kcal/mol
                </span>
              )}
          </div>

          <div
            className="segmented-choice"
            role="radiogroup"
            aria-label="3D rendering style"
            style={{ flexShrink: 0 }}
          >
            {STYLE_OPTIONS.map((opt) => (
              <button
                key={opt.id}
                type="button"
                role="radio"
                aria-checked={renderStyle === opt.id}
                disabled={!hasAtoms}
                className={`choice-btn ${renderStyle === opt.id ? "is-active" : ""}`}
                onClick={() => setRenderStyle(opt.id)}
                style={{ padding: "4px 10px", fontSize: 11.5 }}
              >
                {opt.label}
              </button>
            ))}
          </div>

          <button
            type="button"
            className="chrome-icon-btn"
            onClick={onClose}
            aria-label="Close 3D conformer viewer"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        {/* Conformer Ensemble Selector Bar */}
        {(ensembleList.length > 0 || onGenerateEnsemble) && (
          <div
            aria-label="Conformer ensemble selector"
            style={{
              display: "flex",
              alignItems: "center",
              gap: 8,
              padding: "6px 14px",
              background: "var(--bg-chrome)",
              borderBottom: "1px solid var(--border-subtle)",
              flexShrink: 0,
              overflowX: "auto",
            }}
          >
            <span
              className="mono"
              style={{
                fontSize: 10,
                fontWeight: 600,
                color: "var(--ink-muted)",
                textTransform: "uppercase",
                letterSpacing: "0.04em",
                whiteSpace: "nowrap",
                flexShrink: 0,
              }}
            >
              Ensemble{ensembleList.length > 0 ? ` (${ensembleList.length})` : ""}
            </span>

            {ensembleList.length > 0 ? (
              <div
                role="tablist"
                aria-label="Boltzmann-weighted conformers"
                style={{ display: "flex", alignItems: "center", gap: 5, flex: 1, minWidth: 0, overflowX: "auto" }}
              >
                {ensembleList.map((entry, idx) => {
                  const isActive = idx === effectiveConformerIdx;
                  const pct = clamp(entry.boltzmann_weight * 100, 0, 100);
                  return (
                    <button
                      key={entry.index ?? idx}
                      type="button"
                      role="tab"
                      aria-selected={isActive}
                      onClick={() => handleSelectConformerClick(idx)}
                      style={{
                        display: "inline-flex",
                        alignItems: "center",
                        gap: 5,
                        padding: "3px 8px",
                        borderRadius: 6,
                        border: isActive
                          ? "1px solid var(--accent)"
                          : "1px solid var(--border-subtle)",
                        background: isActive ? "var(--bg-active)" : "var(--bg-elevated)",
                        color: isActive ? "var(--accent-ink)" : "var(--ink-primary)",
                        fontSize: 10.5,
                        cursor: "pointer",
                        whiteSpace: "nowrap",
                        flexShrink: 0,
                      }}
                    >
                      <strong className="mono">#{idx + 1}</strong>
                      <span className="mono" style={{ color: "var(--ink-secondary)" }}>
                        ΔE {entry.rel_energy_kcal.toFixed(2)} kcal/mol
                      </span>
                      <span
                        className="mono"
                        style={{
                          fontWeight: 600,
                          color: isActive ? "var(--accent-ink)" : "var(--ok)",
                        }}
                      >
                        {pct.toFixed(1)}%
                      </span>
                    </button>
                  );
                })}
              </div>
            ) : (
              <span style={{ fontSize: 11, color: "var(--ink-muted)", flex: 1 }}>
                Single conformer active. Sample multi-conformer ensemble for Boltzmann weights.
              </span>
            )}

            {onGenerateEnsemble && (
              <button
                type="button"
                className="secondary-btn"
                disabled={ensembleBusy || loading}
                onClick={() => void handleGenerateEnsembleClick()}
                style={{ padding: "3px 9px", fontSize: 10.5, flexShrink: 0 }}
              >
                {ensembleBusy ? "Sampling…" : ensembleList.length > 0 ? "Resample Ensemble" : "Generate Ensemble"}
              </button>
            )}
          </div>
        )}

        {/* Interactive 3D Canvas Stage */}
        <div
          ref={stageRef}
          style={{
            position: "relative",
            flex: 1,
            minHeight: 220,
            background: "var(--bg-canvas)",
            overflow: "hidden",
          }}
        >
          {loading && !activeConformer ? (
            <div
              role="status"
              aria-live="polite"
              style={{
                position: "absolute",
                inset: 0,
                display: "flex",
                flexDirection: "column",
                alignItems: "center",
                justifyContent: "center",
                gap: 10,
                color: "var(--ink-muted)",
              }}
            >
              <span
                aria-hidden="true"
                style={{
                  width: 24,
                  height: 24,
                  borderRadius: "50%",
                  border: "2.2px solid var(--border-strong)",
                  borderTopColor: "var(--accent)",
                  animation: "bs-c3d-spin 720ms linear infinite",
                }}
              />
              <strong style={{ color: "var(--ink-primary)", fontSize: 13 }}>
                Generating 3D conformer…
              </strong>
              <span style={{ fontSize: 11.5 }}>
                Computing ETKDGv3 coordinates &amp; MMFF94s geometry
              </span>
            </div>
          ) : !hasAtoms ? (
            <div
              style={{
                position: "absolute",
                inset: 0,
                display: "flex",
                flexDirection: "column",
                alignItems: "center",
                justifyContent: "center",
                gap: 6,
                color: "var(--ink-muted)",
              }}
            >
              <strong style={{ color: "var(--ink-secondary)", fontSize: 13 }}>No 3D coordinates available</strong>
              <span style={{ fontSize: 11.5 }}>Draw or select a valid molecule to generate a 3D conformer.</span>
            </div>
          ) : (
            <>
              <canvas
                ref={canvasRef}
                onPointerDown={handlePointerDown}
                onPointerMove={handlePointerMove}
                onPointerUp={handlePointerEnd}
                onPointerCancel={handlePointerEnd}
                onDoubleClick={resetView}
                style={{
                  display: "block",
                  width: "100%",
                  height: "100%",
                  cursor: isDragging ? "grabbing" : measureMode ? "crosshair" : "grab",
                  touchAction: "none",
                }}
              />
              {loading && (
                <div
                  role="status"
                  aria-live="polite"
                  style={{
                    position: "absolute",
                    left: 12,
                    top: 10,
                    display: "inline-flex",
                    alignItems: "center",
                    gap: 6,
                    fontSize: 10.5,
                    color: "var(--ink-secondary)",
                    background: "var(--bg-glass)",
                    border: "1px solid var(--border-subtle)",
                    borderRadius: 999,
                    padding: "3px 9px",
                  }}
                >
                  <span
                    aria-hidden="true"
                    style={{
                      width: 10,
                      height: 10,
                      borderRadius: "50%",
                      border: "1.6px solid var(--border-strong)",
                      borderTopColor: "var(--accent)",
                      animation: "bs-c3d-spin 720ms linear infinite",
                    }}
                  />
                  Updating 3D…
                </div>
              )}

              {/* Interactive Geometry Measurement HUD */}
              {(measureMode || pickedAtoms.length > 0) && (
                <div
                  role="status"
                  aria-label="3D geometry measurement"
                  style={{
                    position: "absolute",
                    left: 12,
                    top: loading ? 40 : 10,
                    maxWidth: "min(340px, 85%)",
                    padding: "7px 10px",
                    borderRadius: 9,
                    background: "var(--bg-glass)",
                    border: "1px solid var(--border-strong)",
                    boxShadow: "0 6px 18px rgba(var(--shadow-rgb), 0.14)",
                    display: "flex",
                    flexDirection: "column",
                    gap: 4,
                    fontSize: 11,
                  }}
                >
                  <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 8 }}>
                    <strong style={{ fontSize: 10.5, textTransform: "uppercase", letterSpacing: "0.04em", color: "var(--ink-secondary)" }}>
                      Measure Mode ({pickedAtoms.length}/4)
                    </strong>
                    {pickedAtoms.length > 0 && (
                      <button
                        type="button"
                        className="mini-link-btn"
                        onClick={() => setPickedAtoms([])}
                      >
                        Clear
                      </button>
                    )}
                  </div>
                  {pickedAtoms.length === 0 ? (
                    <span style={{ fontSize: 10.5, color: "var(--ink-muted)" }}>
                      Click 2 atoms for distance (Å), 3 for angle (°), or 4 for dihedral (°).
                    </span>
                  ) : (
                    <>
                      <div className="mono" style={{ fontSize: 10.5, color: "var(--ink-secondary)" }}>
                        {pickedAtoms
                          .map((idx) => {
                            const atom = activeConformer?.atoms[idx];
                            return atom ? formatAtomShortLabel(atom, idx) : `#${idx + 1}`;
                          })
                          .join(" -> ")}
                      </div>
                      <div style={{ display: "flex", flexWrap: "wrap", gap: 6, alignItems: "center" }}>
                        {measurement.distanceAng !== null && (
                          <span className="mono" style={{ fontWeight: 600, color: "var(--ink-primary)" }}>
                            d = {measurement.distanceAng.toFixed(3)} Å
                          </span>
                        )}
                        {measurement.angleDeg !== null && (
                          <span className="mono" style={{ fontWeight: 600, color: "var(--ink-primary)" }}>
                            ∠ = {measurement.angleDeg.toFixed(1)}°
                          </span>
                        )}
                        {measurement.dihedralDeg !== null && (
                          <span style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                            <span className="mono" style={{ fontWeight: 600, color: "var(--ink-primary)" }}>
                              φ = {measurement.dihedralDeg.toFixed(1)}°
                            </span>
                            {measurement.dihedralTag && (
                              <span
                                className="mono"
                                style={{
                                  fontSize: 9.5,
                                  fontWeight: 700,
                                  padding: "1px 6px",
                                  borderRadius: 999,
                                  background: "var(--info-bg)",
                                  color: "var(--info-ink)",
                                  border: "1px solid var(--selection-soft)",
                                }}
                              >
                                {measurement.dihedralTag}
                              </span>
                            )}
                          </span>
                        )}
                      </div>
                    </>
                  )}
                </div>
              )}

              <div
                style={{
                  position: "absolute",
                  right: 12,
                  bottom: 10,
                  pointerEvents: "none",
                  fontSize: 10.5,
                  color: "var(--ink-muted)",
                  background: "var(--bg-glass)",
                  border: "1px solid var(--border-subtle)",
                  borderRadius: 999,
                  padding: "3px 9px",
                }}
              >
                {measureMode
                  ? "Click atoms to measure · Drag to orbit · Scroll to zoom"
                  : "Drag to orbit · Scroll to zoom · Double-click to reset"}
              </div>
            </>
          )}
        </div>

        {/* Collapsible Boltzmann r^-6 NOE Distances Table */}
        <section
          aria-label="Boltzmann NOE distances"
          style={{
            borderTop: "1px solid var(--border-subtle)",
            background: "var(--bg-chrome)",
            flexShrink: 0,
          }}
        >
          <button
            type="button"
            aria-expanded={noeOpen}
            onClick={() => setNoeOpen((prev) => !prev)}
            style={{
              width: "100%",
              padding: "6px 14px",
              border: "none",
              background: "transparent",
              display: "flex",
              alignItems: "center",
              justifyContent: "space-between",
              gap: 8,
              cursor: "pointer",
              fontSize: 11,
              color: "var(--ink-secondary)",
            }}
          >
            <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
              <strong style={{ fontSize: 11, color: "var(--ink-primary)" }}>
                Boltzmann r⁻⁶ NOE Distances ({resolvedNoeDistances.length})
              </strong>
              {strongNoeCount > 0 && (
                <span className="mono" style={{ fontSize: 9.5, padding: "1px 6px", borderRadius: 999, background: "var(--accent-tint)", color: "var(--accent-ink)" }}>
                  strong &lt;2.5 Å: {strongNoeCount}
                </span>
              )}
              {mediumNoeCount > 0 && (
                <span className="mono" style={{ fontSize: 9.5, padding: "1px 6px", borderRadius: 999, background: "var(--lint-warning-bg)", color: "var(--lint-warning)" }}>
                  medium 2.5-3.5 Å: {mediumNoeCount}
                </span>
              )}
              {weakNoeCount > 0 && (
                <span className="mono" style={{ fontSize: 9.5, padding: "1px 6px", borderRadius: 999, background: "var(--info-bg)", color: "var(--info-ink)" }}>
                  weak 3.5-5.0 Å: {weakNoeCount}
                </span>
              )}
            </div>
            <span className="mono" style={{ fontSize: 10.5, color: "var(--ink-muted)" }}>
              {noeOpen ? "Hide ▾" : "Show ▸"}
            </span>
          </button>

          {noeOpen && (
            <div
              style={{
                maxHeight: 150,
                overflowY: "auto",
                padding: "0 14px 8px",
                borderTop: "1px solid var(--border-subtle)",
              }}
            >
              {resolvedNoeDistances.length === 0 ? (
                <p style={{ margin: "8px 0 2px", fontSize: 11, color: "var(--ink-muted)" }}>
                  {includeHydrogens
                    ? "No interproton H···H pairs within 5.0 Å found."
                    : "Enable Show H to compute interproton Boltzmann r⁻⁶ NOE distances."}
                </p>
              ) : (
                <table
                  style={{
                    width: "100%",
                    borderCollapse: "collapse",
                    fontSize: 10.5,
                    marginTop: 4,
                  }}
                >
                  <thead>
                    <tr style={{ color: "var(--ink-muted)", textAlign: "left", borderBottom: "1px solid var(--border-subtle)" }}>
                      <th style={{ padding: "4px 6px" }}>Proton Pair</th>
                      <th style={{ padding: "4px 6px" }}>r_eff (Å)</th>
                      <th style={{ padding: "4px 6px" }}>Range (Å)</th>
                      <th style={{ padding: "4px 6px" }}>NOE Class</th>
                    </tr>
                  </thead>
                  <tbody>
                    {resolvedNoeDistances.map((row) => {
                      const key = `${row.atom_i}:${row.atom_j}`;
                      const isRowSelected = selectedNoeKey === key;
                      const bucket = row.intensity_class ?? classifyNoeBucket(row.r_eff_angstrom);
                      const bucketLabel =
                        bucket === "strong"
                          ? "strong (<2.5 Å)"
                          : bucket === "medium"
                            ? "medium (2.5-3.5 Å)"
                            : bucket === "very_weak"
                              ? "very weak (>5.0 Å)"
                              : "weak (3.5-5.0 Å)";
                      const bucketStyle =
                        bucket === "strong"
                          ? { background: "var(--accent-tint)", color: "var(--accent-ink)" }
                          : bucket === "medium"
                            ? { background: "var(--lint-warning-bg)", color: "var(--lint-warning)" }
                            : bucket === "very_weak"
                              ? { background: "var(--bg-hover)", color: "var(--ink-muted)" }
                              : { background: "var(--info-bg)", color: "var(--info-ink)" };
                      return (
                        <tr
                          key={key}
                          onClick={() =>
                            setSelectedNoeKey((prev) => (prev === key ? null : key))
                          }
                          title="Click to highlight H···H vector on the 3D conformer"
                          style={{
                            cursor: "pointer",
                            background: isRowSelected ? "var(--bg-active)" : "transparent",
                            borderBottom: "1px solid var(--border-subtle)",
                          }}
                        >
                          <td className="mono" style={{ padding: "4px 6px", fontWeight: 600 }}>
                            {row.label_i ?? `H${row.atom_i + 1}`} ··· {row.label_j ?? `H${row.atom_j + 1}`}
                          </td>
                          <td className="mono" style={{ padding: "4px 6px" }}>
                            {row.r_eff_angstrom.toFixed(2)}
                          </td>
                          <td className="mono muted" style={{ padding: "4px 6px" }}>
                            {row.min_distance_angstrom !== undefined &&
                            row.max_distance_angstrom !== undefined
                              ? `${row.min_distance_angstrom.toFixed(2)}-${row.max_distance_angstrom.toFixed(2)}`
                              : "-"}
                          </td>
                          <td style={{ padding: "4px 6px" }}>
                            <span
                              className="mono"
                              style={{
                                ...bucketStyle,
                                fontSize: 9.5,
                                fontWeight: 600,
                                padding: "1px 6px",
                                borderRadius: 999,
                              }}
                            >
                              {bucketLabel}
                            </span>
                          </td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              )}
            </div>
          )}
        </section>

        {/* Footer Controls */}
        <footer
          style={{
            display: "flex",
            alignItems: "center",
            justifyContent: "space-between",
            gap: 10,
            padding: "9px 14px",
            background: "var(--bg-panel)",
            borderTop: "1px solid var(--border-subtle)",
            flexShrink: 0,
            flexWrap: "wrap",
          }}
        >
          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <span className="mono" style={{ fontSize: 11, color: "var(--ink-secondary)" }}>
              {loading && !activeConformer
                ? "Preparing 3D geometry…"
                : `${stats.total} ${stats.total === 1 ? "atom" : "atoms"} (${stats.heavy} heavy)`}
            </span>
            {stats.chiral > 0 && (
              <span
                className="mono"
                title="Stereocenters highlighted in crimson when Labels are enabled"
                style={{
                  fontSize: 10.5,
                  padding: "2px 7px",
                  borderRadius: 999,
                  background: "var(--accent-tint)",
                  color: "var(--accent-ink)",
                  border: "1px solid rgba(var(--accent-rgb), 0.28)",
                  fontWeight: 600,
                }}
              >
                {stats.chiral} chiral
              </span>
            )}
          </div>

          <div style={{ display: "flex", alignItems: "center", gap: 6, flexWrap: "wrap" }}>
            <button
              type="button"
              role="switch"
              aria-checked={measureMode}
              className="secondary-btn"
              disabled={!hasAtoms}
              onClick={() => setMeasureMode((prev) => !prev)}
              title="Toggle interactive 3D distance / angle / dihedral measure mode (M)"
              style={
                measureMode
                  ? {
                      background: "var(--info-bg)",
                      borderColor: "var(--selection)",
                      color: "var(--info-ink)",
                    }
                  : undefined
              }
            >
              <span
                style={{
                  width: 6,
                  height: 6,
                  borderRadius: "50%",
                  background: measureMode ? "var(--selection)" : "var(--border-strong)",
                }}
              />
              Measure
            </button>

            <button
              type="button"
              role="switch"
              aria-checked={includeHydrogens}
              className="secondary-btn"
              disabled={loading && !activeConformer}
              onClick={() => onToggleHydrogens(!includeHydrogens)}
              title="Toggle explicit hydrogens (H)"
              style={
                includeHydrogens
                  ? {
                      background: "var(--bg-active)",
                      borderColor: "rgba(var(--accent-rgb), 0.42)",
                      color: "var(--accent-ink)",
                    }
                  : undefined
              }
            >
              <span
                style={{
                  width: 6,
                  height: 6,
                  borderRadius: "50%",
                  background: includeHydrogens ? "var(--accent)" : "var(--border-strong)",
                }}
              />
              Show H
            </button>

            <button
              type="button"
              role="switch"
              aria-checked={showLabels}
              className="secondary-btn"
              disabled={!hasAtoms}
              onClick={() => setShowLabels((prev) => !prev)}
              title="Toggle atom element symbols & chiral halos (L)"
              style={
                showLabels
                  ? {
                      background: "var(--bg-active)",
                      borderColor: "rgba(var(--accent-rgb), 0.42)",
                      color: "var(--accent-ink)",
                    }
                  : undefined
              }
            >
              <span
                style={{
                  width: 6,
                  height: 6,
                  borderRadius: "50%",
                  background: showLabels ? "var(--accent)" : "var(--border-strong)",
                }}
              />
              Labels
            </button>

            <button
              type="button"
              className="secondary-btn"
              disabled={!hasAtoms}
              onClick={resetView}
              title="Reset camera angle & zoom (R)"
            >
              Reset View
            </button>

            <button
              type="button"
              className="primary-btn"
              onClick={() => void handleExportXyzClick()}
              disabled={!canExport}
              style={!canExport ? { opacity: 0.45, cursor: "not-allowed" } : undefined}
            >
              {exportBusy ? "Exporting .XYZ…" : savedFeedback ? "Saved .XYZ ✓" : "Export .XYZ…"}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};
