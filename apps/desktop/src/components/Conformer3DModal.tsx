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

  // Optional atom symbol label (strictly centered, fixed geometry — zero width queries).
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
}) => {
  const [renderStyle, setRenderStyle] = useState<ConformerRenderStyle>("ball_and_stick");
  const [showLabels, setShowLabels] = useState<boolean>(false);
  const [isDragging, setIsDragging] = useState<boolean>(false);
  const [exportBusy, setExportBusy] = useState<boolean>(false);
  const [savedFeedback, setSavedFeedback] = useState<boolean>(false);

  const stageRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const rotRef = useRef<Mat3>(createDefaultRotation());
  const zoomRef = useRef<number>(1.0);
  const dragRef = useRef<{ active: boolean; lastX: number; lastY: number }>({
    active: false,
    lastX: 0,
    lastY: 0,
  });
  const themeCacheRef = useRef<{ isDark: boolean; bgRgb: Rgb; accentRgb: Rgb } | null>(null);
  const wasOpenRef = useRef<boolean>(false);
  const copyTimerRef = useRef<number | null>(null);

  const isOpen = open !== undefined ? open : conformer !== null;
  const exportHandler = onExportXyz ?? onCopyXyz;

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
    if (!conformer) {
      return { total: 0, heavy: 0, chiral: 0 };
    }
    let computedHeavy = 0;
    let chiral = 0;
    for (const a of conformer.atoms) {
      if (a.element !== "H") computedHeavy += 1;
      if (a.is_chiral_center) chiral += 1;
    }
    return {
      total: conformer.total_atom_count ?? conformer.atoms.length,
      heavy: conformer.heavy_atom_count ?? computedHeavy,
      chiral,
    };
  }, [conformer]);

  const drawScene = useCallback(() => {
    const canvas = canvasRef.current;
    const stage = stageRef.current;
    if (!canvas || !stage || !conformer) return;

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

    if (conformer.atoms.length === 0) return;

    const hasHeavyAtoms = conformer.atoms.some((a) => a.element !== "H");
    const visibleMask: boolean[] = conformer.atoms.map(
      (a) => includeHydrogens || !hasHeavyAtoms || a.element !== "H",
    );

    // Anchor centroid on heavy atoms (when present) so toggling Show H never shifts the scaffold.
    let cx = 0;
    let cy = 0;
    let cz = 0;
    let anchorCount = 0;
    for (let i = 0; i < conformer.atoms.length; i += 1) {
      const a = conformer.atoms[i];
      if (!a) continue;
      if (hasHeavyAtoms && a.element === "H") continue;
      cx += a.x;
      cy += a.y;
      cz += a.z;
      anchorCount += 1;
    }
    if (anchorCount === 0) {
      for (const a of conformer.atoms) {
        cx += a.x;
        cy += a.y;
        cz += a.z;
      }
      anchorCount = conformer.atoms.length;
    }
    cx /= anchorCount;
    cy /= anchorCount;
    cz /= anchorCount;

    // Bounding radius across all atoms (keeps framing steady across Show H & style switches).
    let maxDist = 1.4;
    for (const a of conformer.atoms) {
      const d = Math.hypot(a.x - cx, a.y - cy, a.z - cz) + resolveVdwRadius(a) * 0.45;
      if (d > maxDist) maxDist = d;
    }

    const rot = rotRef.current;
    const zoom = zoomRef.current;
    const camDist = Math.max(maxDist * 3.6, 8.5);
    const baseScale = (Math.min(cssW, cssH) * 0.39) / maxDist;
    const centerX = cssW * 0.5;
    const centerY = cssH * 0.5;

    const projectedByIndex: (ProjectedAtom | null)[] = new Array(conformer.atoms.length).fill(null);
    const primitives: RenderPrimitive[] = [];

    for (let i = 0; i < conformer.atoms.length; i += 1) {
      const atom = conformer.atoms[i];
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
      primitives.push({
        kind: "atom",
        zSort: rz,
        atom: proj,
      });
    }

    // Split-color bond cylinders (omitted in Space-Fill CPK mode).
    if (renderStyle !== "space_fill") {
      const bondRadiusAng = renderStyle === "stick" ? 0.165 : 0.105;

      for (const bond of conformer.bonds) {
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

    drawOrientationTriad(ctx, rot, cssH, isDark);
  }, [conformer, includeHydrogens, renderStyle, showLabels, refreshThemeCache]);

  const resetView = useCallback(() => {
    rotRef.current = createDefaultRotation();
    zoomRef.current = 1.0;
    drawScene();
  }, [drawScene]);

  // Redraw immediately on prop/state changes (strictly event-driven, 0 Hz idle).
  useEffect(() => {
    if (!isOpen || !conformer) return;
    refreshThemeCache();
    drawScene();
  }, [isOpen, conformer, drawScene, refreshThemeCache]);

  // Redraw on container resize and theme switches (refreshes cached RGBs only on theme change).
  useEffect(() => {
    if (!isOpen || !conformer) return;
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
  }, [isOpen, conformer, drawScene, refreshThemeCache]);

  // Non-passive wheel listener for smooth pinch/scroll zoom without scrolling the backdrop.
  useEffect(() => {
    if (!isOpen || !conformer) return;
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
  }, [isOpen, conformer, drawScene]);

  // Keyboard shortcuts: Esc closes; R resets view; L toggles labels; H toggles hydrogens; 1/2/3 switches style.
  useEffect(() => {
    if (!isOpen) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
        return;
      }
      if (!conformer) return;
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
  }, [isOpen, conformer, includeHydrogens, onClose, onToggleHydrogens, resetView]);

  const handlePointerDown = (e: React.PointerEvent<HTMLCanvasElement>): void => {
    if (e.button !== 0) return;
    dragRef.current = { active: true, lastX: e.clientX, lastY: e.clientY };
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

    const sens = 0.0085;
    const step = mulMat3(rotX(dy * sens), rotY(dx * sens));
    rotRef.current = orthonormalize(mulMat3(step, rotRef.current));
    drawScene();
  };

  const handlePointerEnd = (e: React.PointerEvent<HTMLCanvasElement>): void => {
    if (!dragRef.current.active) return;
    dragRef.current.active = false;
    setIsDragging(false);
    try {
      if (e.currentTarget.hasPointerCapture(e.pointerId)) {
        e.currentTarget.releasePointerCapture(e.pointerId);
      }
    } catch {
      // Ignore synthetic pointer releases.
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

  const hasAtoms = Boolean(conformer && conformer.atoms.length > 0);
  const canExport = hasAtoms && !loading && !exportBusy && Boolean(exportHandler);

  return (
    <div
      className="palette-backdrop export-backdrop"
      style={{ alignItems: "center", paddingTop: 24, paddingBottom: 24 }}
      onClick={onClose}
    >
      <style>{`@keyframes bs-c3d-spin { to { transform: rotate(360deg); } }`}</style>
      <div
        role="dialog"
        aria-modal="true"
        aria-label={`3D Conformer Viewer — ${title}`}
        onClick={(e) => e.stopPropagation()}
        style={{
          width: "min(780px, 92vw)",
          height: "min(600px, 86vh)",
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
              style={{
                fontSize: 10,
                padding: "2px 6px",
                borderRadius: 999,
                background: "var(--bg-segmented)",
                border: "1px solid var(--border-subtle)",
                color: "var(--ink-secondary)",
                whiteSpace: "nowrap",
                flexShrink: 0,
              }}
            >
              {loading && !conformer
                ? "3D · Generating…"
                : conformer?.method
                  ? `3D · ${conformer.method}`
                  : "3D"}
            </span>
            {typeof conformer?.energy_kcal_mol === "number" && Number.isFinite(conformer.energy_kcal_mol) && (
              <span
                className="mono"
                style={{
                  fontSize: 10,
                  color: "var(--ink-muted)",
                  whiteSpace: "nowrap",
                  flexShrink: 0,
                }}
              >
                {conformer.energy_kcal_mol.toFixed(1)} kcal/mol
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

        {/* Interactive 3D Canvas Stage */}
        <div
          ref={stageRef}
          style={{
            position: "relative",
            flex: 1,
            minHeight: 0,
            background: "var(--bg-canvas)",
            overflow: "hidden",
          }}
        >
          {loading && !conformer ? (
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
                Computing ETKDGv3 coordinates &amp; MMFF94 geometry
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
                  cursor: isDragging ? "grabbing" : "grab",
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
                Drag to orbit · Scroll to zoom · Double-click to reset
              </div>
            </>
          )}
        </div>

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
              {loading && !conformer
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
              aria-checked={includeHydrogens}
              className="secondary-btn"
              disabled={loading && !conformer}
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
