/**
 * Tier-2 Raw Binary IPC Decoders (`BSDS` DisplayScene + `NMR1` 1D Min-Max Envelope).
 *
 * Byte-for-byte mirror of `src-tauri/src/ipc_wire.rs`.
 * TypeScript strictly decodes Rust-emitted primitives and NEVER performs independent
 * typography measurement or bond-tip clipping math.
 */

export const NMR1_MAGIC = 0x4e4d5231; // 'N','M','R','1'
export const NMR1_VERSION = 1;
export const NMR1_HEADER_BYTES = 32;

export const NMR1_FLAG_BASELINE_APPLIED = 1 << 0;
export const NMR1_FLAG_AUTO_PHASED = 1 << 1;
export const NMR1_FLAG_SOLVENT_REFERENCED = 1 << 2;

export const BSDS_MAGIC = 0x42534453; // 'B','S','D','S'
export const BSDS_VERSION = 1;
export const BSDS_HEADER_BYTES = 48;

export type LineCapKind = "round" | "butt" | "square";
export type HitKind = "atom" | "bond" | "superatom" | "label" | "anchor";

export interface DecodedNmrEnvelope {
  readonly numBins: number;
  readonly flags: number;
  /** High ppm (left side of NMR axis, e.g. 12.0). */
  readonly ppmLeft: number;
  /** Low ppm (right side of NMR axis, e.g. -0.5). */
  readonly ppmRight: number;
  readonly yMin: number;
  readonly yMax: number;
  /** Zero-copy Float32Array view `[min_0, max_0, min_1, max_1, ...]`. */
  readonly minMaxBins: Float32Array;
  readonly byteLength: number;
}

export interface DecodedDisplayLine {
  readonly x1: number;
  readonly y1: number;
  readonly x2: number;
  readonly y2: number;
  readonly widthPt: number;
  readonly colorCss: string;
  readonly cap: LineCapKind;
  readonly dashed: boolean;
}

export interface DecodedDisplayPolygon {
  readonly colorCss: string;
  /** Packed flat `[x0, y0, x1, y1, ...]` coordinates in pt. */
  readonly points: Float32Array;
}

export interface DecodedGlyphRun {
  readonly x: number;
  readonly y: number;
  readonly fontSizePt: number;
  readonly colorCss: string;
  readonly fontFamily: string;
  readonly bold: boolean;
  readonly italic: boolean;
  readonly text: string;
  readonly inkWidthPt: number;
}

export interface DecodedHitEntry {
  readonly kind: HitKind;
  /** Stable prefixed string ID emitted by Rust (`"a_104"`, `"b_1"`, `"s_1"`). */
  readonly id: string;
  readonly minX: number;
  readonly minY: number;
  readonly maxX: number;
  readonly maxY: number;
  readonly anchorX: number;
  readonly anchorY: number;
  readonly auxX: number;
  readonly auxY: number;
}

export interface DecodedDisplayScene {
  readonly flags: number;
  readonly boundsMinX: number;
  readonly boundsMinY: number;
  readonly boundsMaxX: number;
  readonly boundsMaxY: number;
  readonly lines: readonly DecodedDisplayLine[];
  readonly polygons: readonly DecodedDisplayPolygon[];
  readonly glyphRuns: readonly DecodedGlyphRun[];
  readonly hitEntries: readonly DecodedHitEntry[];
  readonly byteLength: number;
}

const utf8Decoder = new TextDecoder("utf-8");

const FONT_FAMILIES: readonly string[] = [
  "Arimo",
  "STIX Two Text",
  "STIX Two Math",
  "Inter",
  "JetBrains Mono",
];

const LINE_CAPS: readonly LineCapKind[] = ["round", "butt", "square"];
const HIT_KINDS: readonly HitKind[] = ["atom", "bond", "superatom", "label", "anchor"];

function rgbaToCss(rgba: number): string {
  const r = (rgba >>> 24) & 0xff;
  const g = (rgba >>> 16) & 0xff;
  const b = (rgba >>> 8) & 0xff;
  const a = rgba & 0xff;
  if (a === 255) {
    return `rgb(${r},${g},${b})`;
  }
  return `rgba(${r},${g},${b},${(a / 255).toFixed(3)})`;
}

export function decodeNmrEnvelope(buffer: ArrayBuffer): DecodedNmrEnvelope {
  if (buffer.byteLength < NMR1_HEADER_BYTES) {
    throw new Error(`NMR1 buffer truncated: ${buffer.byteLength} bytes`);
  }
  const view = new DataView(buffer);
  const magic = view.getUint32(0, true);
  if (magic !== NMR1_MAGIC) {
    throw new Error(`Invalid NMR1 magic: 0x${magic.toString(16)}`);
  }
  const version = view.getUint32(4, true);
  if (version !== NMR1_VERSION) {
    throw new Error(`Unsupported NMR1 version: ${version}`);
  }
  const numBins = view.getUint32(8, true);
  const flags = view.getUint32(12, true);
  const ppmLeft = view.getFloat32(16, true);
  const ppmRight = view.getFloat32(20, true);
  const yMin = view.getFloat32(24, true);
  const yMax = view.getFloat32(28, true);

  const expected = NMR1_HEADER_BYTES + numBins * 8;
  if (buffer.byteLength < expected) {
    throw new Error(`NMR1 payload truncated: expected ${expected}, got ${buffer.byteLength}`);
  }

  const minMaxBins = new Float32Array(buffer, NMR1_HEADER_BYTES, numBins * 2);

  return {
    numBins,
    flags,
    ppmLeft,
    ppmRight,
    yMin,
    yMax,
    minMaxBins,
    byteLength: buffer.byteLength,
  };
}

export function decodeDisplayScene(buffer: ArrayBuffer): DecodedDisplayScene {
  if (buffer.byteLength < BSDS_HEADER_BYTES) {
    throw new Error(`BSDS buffer truncated: ${buffer.byteLength} bytes`);
  }
  const view = new DataView(buffer);
  const magic = view.getUint32(0, true);
  if (magic !== BSDS_MAGIC) {
    throw new Error(`Invalid BSDS magic: 0x${magic.toString(16)}`);
  }
  const version = view.getUint32(4, true);
  if (version !== BSDS_VERSION) {
    throw new Error(`Unsupported BSDS version: ${version}`);
  }

  const numLines = view.getUint32(8, true);
  const numPolygons = view.getUint32(12, true);
  const numGlyphRuns = view.getUint32(16, true);
  const numHitEntries = view.getUint32(20, true);
  const stringTableBytes = view.getUint32(24, true);
  const flags = view.getUint32(28, true);
  const boundsMinX = view.getFloat32(32, true);
  const boundsMinY = view.getFloat32(36, true);
  const boundsMaxX = view.getFloat32(40, true);
  const boundsMaxY = view.getFloat32(44, true);

  let off = BSDS_HEADER_BYTES;

  // Section 1: Lines (28 bytes each)
  const lines: DecodedDisplayLine[] = new Array(numLines);
  for (let i = 0; i < numLines; i++) {
    const x1 = view.getFloat32(off, true);
    const y1 = view.getFloat32(off + 4, true);
    const x2 = view.getFloat32(off + 8, true);
    const y2 = view.getFloat32(off + 12, true);
    const widthPt = view.getFloat32(off + 16, true);
    const colorRgba = view.getUint32(off + 20, true);
    const capAndFlags = view.getUint32(off + 24, true);
    lines[i] = {
      x1,
      y1,
      x2,
      y2,
      widthPt,
      colorCss: rgbaToCss(colorRgba),
      cap: LINE_CAPS[capAndFlags & 0xff] ?? "round",
      dashed: (capAndFlags & (1 << 8)) !== 0,
    };
    off += 28;
  }

  // Section 2: Filled Polygons
  const polygons: DecodedDisplayPolygon[] = new Array(numPolygons);
  for (let i = 0; i < numPolygons; i++) {
    const vertexCount = view.getUint32(off, true);
    const colorRgba = view.getUint32(off + 4, true);
    off += 8;
    const points = new Float32Array(buffer, off, vertexCount * 2);
    off += vertexCount * 8;
    polygons[i] = {
      colorCss: rgbaToCss(colorRgba),
      points,
    };
  }

  // Section 3: Positioned Glyph Runs (32 bytes each)
  const rawGlyphs: Array<{
    x: number;
    y: number;
    fontSizePt: number;
    colorCss: string;
    fontFamily: string;
    bold: boolean;
    italic: boolean;
    textOff: number;
    textLen: number;
    inkWidthPt: number;
  }> = new Array(numGlyphRuns);

  for (let i = 0; i < numGlyphRuns; i++) {
    const x = view.getFloat32(off, true);
    const y = view.getFloat32(off + 4, true);
    const fontSizePt = view.getFloat32(off + 8, true);
    const colorRgba = view.getUint32(off + 12, true);
    const styleFlags = view.getUint32(off + 16, true);
    const textOff = view.getUint32(off + 20, true);
    const textLen = view.getUint32(off + 24, true);
    const inkWidthPt = view.getFloat32(off + 28, true);
    rawGlyphs[i] = {
      x,
      y,
      fontSizePt,
      colorCss: rgbaToCss(colorRgba),
      fontFamily: FONT_FAMILIES[styleFlags & 0x0f] ?? "Arimo",
      bold: (styleFlags & (1 << 4)) !== 0,
      italic: (styleFlags & (1 << 5)) !== 0,
      textOff,
      textLen,
      inkWidthPt,
    };
    off += 32;
  }

  // Section 4: Flat HitIndexBuffer AABBs (44 bytes each)
  const rawHits: Array<{
    kind: HitKind;
    idOff: number;
    idLen: number;
    minX: number;
    minY: number;
    maxX: number;
    maxY: number;
    anchorX: number;
    anchorY: number;
    auxX: number;
    auxY: number;
  }> = new Array(numHitEntries);

  for (let i = 0; i < numHitEntries; i++) {
    const kindIdx = view.getUint32(off, true);
    const idOff = view.getUint32(off + 4, true);
    const idLen = view.getUint32(off + 8, true);
    rawHits[i] = {
      kind: HIT_KINDS[kindIdx] ?? "atom",
      idOff,
      idLen,
      minX: view.getFloat32(off + 12, true),
      minY: view.getFloat32(off + 16, true),
      maxX: view.getFloat32(off + 20, true),
      maxY: view.getFloat32(off + 24, true),
      anchorX: view.getFloat32(off + 28, true),
      anchorY: view.getFloat32(off + 32, true),
      auxX: view.getFloat32(off + 36, true),
      auxY: view.getFloat32(off + 40, true),
    };
    off += 44;
  }

  // Section 5: UTF-8 String Table
  if (off + stringTableBytes > buffer.byteLength) {
    throw new Error("BSDS string table truncated");
  }
  const stringTable = new Uint8Array(buffer, off, stringTableBytes);
  const readStr = (sOff: number, sLen: number): string =>
    utf8Decoder.decode(stringTable.subarray(sOff, sOff + sLen));

  const glyphRuns: DecodedGlyphRun[] = rawGlyphs.map((g) => ({
    x: g.x,
    y: g.y,
    fontSizePt: g.fontSizePt,
    colorCss: g.colorCss,
    fontFamily: g.fontFamily,
    bold: g.bold,
    italic: g.italic,
    text: readStr(g.textOff, g.textLen),
    inkWidthPt: g.inkWidthPt,
  }));

  const hitEntries: DecodedHitEntry[] = rawHits.map((h) => ({
    kind: h.kind,
    id: readStr(h.idOff, h.idLen),
    minX: h.minX,
    minY: h.minY,
    maxX: h.maxX,
    maxY: h.maxY,
    anchorX: h.anchorX,
    anchorY: h.anchorY,
    auxX: h.auxX,
    auxY: h.auxY,
  }));

  return {
    flags,
    boundsMinX,
    boundsMinY,
    boundsMaxX,
    boundsMaxY,
    lines,
    polygons,
    glyphRuns,
    hitEntries,
    byteLength: buffer.byteLength,
  };
}
