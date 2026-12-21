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
/** Current wire version (v2 = v1 + trailing backdrop polygons / lines). */
export const BSDS_VERSION = 2;
export const BSDS_VERSION_V1 = 1;
export const BSDS_HEADER_BYTES = 48;
/** One line primitive: `x1, y1, x2, y2, width, rgba, cap|flags` (identical in v1 and v2). */
export const BSDS_LINE_BYTES = 28;

export type LineCapKind = "round" | "butt" | "square";
/** Wire tags `0..7`: atom, bond, superatom, label, arrow (`arr_*`), text box (`txt_*`), shape (`shp_*`), stamp (`stm_*`). */
export type HitKind = "atom" | "bond" | "superatom" | "label" | "arrow" | "textbox" | "shape" | "stamp";
/** Scheme-object hit kinds (everything that is not part of a molecule graph). */
export type SchemeHitKind = "arrow" | "textbox" | "shape" | "stamp";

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
  readonly version: number;
  readonly flags: number;
  readonly boundsMinX: number;
  readonly boundsMinY: number;
  readonly boundsMaxX: number;
  readonly boundsMaxY: number;
  /** v2 fills painted strictly behind bonds (callouts, header bars, ring fills, badges). Empty for v1. */
  readonly backdropPolygons: readonly DecodedDisplayPolygon[];
  /** v2 strokes painted behind bonds (box borders, arc brackets). Empty for v1. */
  readonly backdropLines: readonly DecodedDisplayLine[];
  readonly lines: readonly DecodedDisplayLine[];
  readonly polygons: readonly DecodedDisplayPolygon[];
  readonly glyphRuns: readonly DecodedGlyphRun[];
  readonly hitEntries: readonly DecodedHitEntry[];
  readonly byteLength: number;
}

const utf8Decoder = new TextDecoder("utf-8", { fatal: true });

const FONT_FAMILIES: readonly string[] = [
  "Arimo",
  "STIX Two Text",
  "STIX Two Math",
  "Inter",
  "JetBrains Mono",
];

const LINE_CAPS: readonly LineCapKind[] = ["round", "butt", "square"];
const HIT_KINDS: readonly HitKind[] = [
  "atom",
  "bond",
  "superatom",
  "label",
  "arrow",
  "textbox",
  "shape",
  "stamp",
];

export function isSchemeHitKind(kind: HitKind): kind is SchemeHitKind {
  return kind === "arrow" || kind === "textbox" || kind === "shape" || kind === "stamp";
}

function readLines(view: DataView, start: number, count: number): { lines: DecodedDisplayLine[]; end: number } {
  if (count < 0 || start + count * BSDS_LINE_BYTES > view.byteLength) {
    throw new Error("BSDS line section truncated");
  }
  const lines: DecodedDisplayLine[] = new Array(count);
  let off = start;
  for (let i = 0; i < count; i++) {
    const capAndFlags = view.getUint32(off + 24, true);
    const capTag = capAndFlags & 0xff;
    const cap = LINE_CAPS[capTag];
    if (cap === undefined) {
      throw new Error(`Invalid BSDS line cap discriminant: ${capTag}`);
    }
    lines[i] = {
      x1: view.getFloat32(off, true),
      y1: view.getFloat32(off + 4, true),
      x2: view.getFloat32(off + 8, true),
      y2: view.getFloat32(off + 12, true),
      widthPt: view.getFloat32(off + 16, true),
      colorCss: rgbaToCss(view.getUint32(off + 20, true)),
      cap,
      dashed: (capAndFlags & (1 << 8)) !== 0,
    };
    off += BSDS_LINE_BYTES;
  }
  return { lines, end: off };
}

/**
 * Polygon section reader. Main-section vertices are 4-byte aligned (zero-copy `Float32Array`
 * view); the v2 trailer follows the variable-length string table, so unaligned vertex runs are
 * copied through the `DataView` instead.
 */
function readPolygons(
  buffer: ArrayBuffer,
  view: DataView,
  start: number,
  count: number,
): { polygons: DecodedDisplayPolygon[]; end: number } {
  if (count < 0 || start + count * 8 > view.byteLength) {
    throw new Error("BSDS polygon section truncated");
  }
  const polygons: DecodedDisplayPolygon[] = new Array(count);
  let off = start;
  for (let i = 0; i < count; i++) {
    if (off + 8 > view.byteLength) throw new Error("BSDS polygon header truncated");
    const vertexCount = view.getUint32(off, true);
    const colorRgba = view.getUint32(off + 4, true);
    off += 8;
    if (off + vertexCount * 8 > view.byteLength) throw new Error("BSDS polygon vertices truncated");
    let points: Float32Array;
    if (off % 4 === 0) {
      points = new Float32Array(buffer, off, vertexCount * 2);
    } else {
      points = new Float32Array(vertexCount * 2);
      for (let k = 0; k < vertexCount * 2; k++) points[k] = view.getFloat32(off + k * 4, true);
    }
    off += vertexCount * 8;
    polygons[i] = { colorCss: rgbaToCss(colorRgba), points };
  }
  return { polygons, end: off };
}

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
  if (version !== BSDS_VERSION && version !== BSDS_VERSION_V1) {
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
  const lineSection = readLines(view, off, numLines);
  const lines = lineSection.lines;
  off = lineSection.end;

  // Section 2: Filled Polygons
  const polySection = readPolygons(buffer, view, off, numPolygons);
  const polygons = polySection.polygons;
  off = polySection.end;

  // Section 3: Positioned Glyph Runs (32 bytes each)
  if (off + numGlyphRuns * 32 > view.byteLength) {
    throw new Error("BSDS glyph run section truncated");
  }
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
    const familyTag = styleFlags & 0x0f;
    const fontFamily = FONT_FAMILIES[familyTag];
    if (fontFamily === undefined) {
      throw new Error(`Invalid BSDS font family discriminant: ${familyTag}`);
    }
    rawGlyphs[i] = {
      x,
      y,
      fontSizePt,
      colorCss: rgbaToCss(colorRgba),
      fontFamily,
      bold: (styleFlags & (1 << 4)) !== 0,
      italic: (styleFlags & (1 << 5)) !== 0,
      textOff,
      textLen,
      inkWidthPt,
    };
    off += 32;
  }

  // Section 4: Flat HitIndexBuffer AABBs (44 bytes each)
  if (off + numHitEntries * 44 > view.byteLength) {
    throw new Error("BSDS hit entry section truncated");
  }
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
    const kind = HIT_KINDS[kindIdx];
    if (kind === undefined) {
      throw new Error(`Invalid BSDS hit kind discriminant: ${kindIdx}`);
    }
    const idOff = view.getUint32(off + 4, true);
    const idLen = view.getUint32(off + 8, true);
    rawHits[i] = {
      kind,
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
  const readStr = (sOff: number, sLen: number): string => {
    if (sOff < 0 || sLen < 0 || sOff + sLen > stringTable.byteLength) {
      throw new Error(`BSDS string slice out of bounds: offset=${sOff} len=${sLen} table=${stringTable.byteLength}`);
    }
    return utf8Decoder.decode(stringTable.subarray(sOff, sOff + sLen));
  };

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

  // Sections 6-7 (v2 only): backdrop polygons + lines immediately after the string table.
  let backdropPolygons: DecodedDisplayPolygon[] = [];
  let backdropLines: DecodedDisplayLine[] = [];
  if (version === BSDS_VERSION) {
    let tail = off + stringTableBytes;
    if (tail + 4 > buffer.byteLength) throw new Error("BSDS v2 backdrop trailer truncated");
    const numBackdropPolys = view.getUint32(tail, true);
    const bp = readPolygons(buffer, view, tail + 4, numBackdropPolys);
    backdropPolygons = bp.polygons;
    tail = bp.end;
    if (tail + 4 > buffer.byteLength) throw new Error("BSDS v2 backdrop lines truncated");
    const numBackdropLines = view.getUint32(tail, true);
    backdropLines = readLines(view, tail + 4, numBackdropLines).lines;
  }

  return {
    version,
    flags,
    boundsMinX,
    boundsMinY,
    boundsMaxX,
    boundsMaxY,
    backdropPolygons,
    backdropLines,
    lines,
    polygons,
    glyphRuns,
    hitEntries,
    byteLength: buffer.byteLength,
  };
}
