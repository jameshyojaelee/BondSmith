export type StyleSheetId =
  | "acs_journal_14_4pt"
  | "rsc_journal_12_2pt"
  | "wiley_angewandte"
  | "nature_research"
  | "slide_16_9_hd";

export interface JournalStyleSpec {
  readonly id: StyleSheetId;
  readonly name: string;
  readonly shortName: string;
  readonly publisher: string;
  readonly fixedBondLengthPt: number;
  readonly plainLineWidthPt: number;
  readonly boldWedgeWidthPt: number;
  readonly hashSpacingPt: number;
  readonly marginWidthPt: number;
  readonly doubleBondSpacingPct: number;
  readonly atomFontFamily: string;
  readonly atomFontSizePt: number;
  readonly singleColumnCm: number | null;
  readonly doubleColumnCm: number | null;
  readonly slideWidthPx: number | null;
  readonly slideHeightPx: number | null;
}

/**
 * Canonical verified journal style sheet metadata matching `styles/*.toml`.
 * Used strictly for Inspector display, style switching IPC, and Print Preview column rulers.
 * All authoritative CAD layout & typography runs exclusively in Rust.
 */
export const CANONICAL_STYLES: readonly JournalStyleSpec[] = [
  {
    id: "acs_journal_14_4pt",
    name: "ACS Journal Style (14.4 pt)",
    shortName: "ACS 14.4 pt",
    publisher: "American Chemical Society",
    fixedBondLengthPt: 14.4,
    plainLineWidthPt: 0.6,
    boldWedgeWidthPt: 2.0,
    hashSpacingPt: 2.5,
    marginWidthPt: 1.6,
    doubleBondSpacingPct: 18,
    atomFontFamily: "Arimo",
    atomFontSizePt: 10.0,
    singleColumnCm: 8.25,
    doubleColumnCm: 17.78,
    slideWidthPx: null,
    slideHeightPx: null,
  },
  {
    id: "rsc_journal_12_2pt",
    name: "RSC Journal Style (12.2 pt)",
    shortName: "RSC 12.2 pt",
    publisher: "Royal Society of Chemistry",
    fixedBondLengthPt: 12.2,
    plainLineWidthPt: 0.45,
    boldWedgeWidthPt: 1.6,
    hashSpacingPt: 1.8,
    marginWidthPt: 1.2,
    doubleBondSpacingPct: 20,
    atomFontFamily: "Arimo",
    atomFontSizePt: 7.5,
    singleColumnCm: 8.3,
    doubleColumnCm: 17.1,
    slideWidthPx: null,
    slideHeightPx: null,
  },
  {
    id: "wiley_angewandte",
    name: "Wiley / Angewandte Style",
    shortName: "Wiley / Angew.",
    publisher: "Wiley-VCH",
    fixedBondLengthPt: 14.4,
    plainLineWidthPt: 0.6,
    boldWedgeWidthPt: 2.0,
    hashSpacingPt: 2.5,
    marginWidthPt: 1.6,
    doubleBondSpacingPct: 18,
    atomFontFamily: "Arimo",
    atomFontSizePt: 8.0,
    singleColumnCm: 8.4,
    doubleColumnCm: 17.8,
    slideWidthPx: null,
    slideHeightPx: null,
  },
  {
    id: "nature_research",
    name: "Nature Research Style (10.8 pt)",
    shortName: "Nature 10.8 pt",
    publisher: "Nature Portfolio",
    fixedBondLengthPt: 10.8,
    plainLineWidthPt: 0.6,
    boldWedgeWidthPt: 1.56,
    hashSpacingPt: 1.7,
    marginWidthPt: 1.19,
    doubleBondSpacingPct: 18,
    atomFontFamily: "Arimo",
    atomFontSizePt: 6.0,
    singleColumnCm: 8.9,
    doubleColumnCm: 18.3,
    slideWidthPx: null,
    slideHeightPx: null,
  },
  {
    id: "slide_16_9_hd",
    name: "Slide Deck 16:9 HD",
    shortName: "Slide 16:9 HD",
    publisher: "Bio for Humanity Presentation Standard",
    fixedBondLengthPt: 24.0,
    plainLineWidthPt: 1.4,
    boldWedgeWidthPt: 4.0,
    hashSpacingPt: 3.5,
    marginWidthPt: 2.4,
    doubleBondSpacingPct: 20,
    atomFontFamily: "Inter",
    atomFontSizePt: 16.0,
    singleColumnCm: null,
    doubleColumnCm: null,
    slideWidthPx: 1920,
    slideHeightPx: 1080,
  },
] as const;

export function getStyleSpec(id: StyleSheetId): JournalStyleSpec {
  return CANONICAL_STYLES.find((s) => s.id === id) ?? CANONICAL_STYLES[0]!;
}

/** Converts centimeters to PostScript points (72 pt = 2.54 cm). */
export function cmToPt(cm: number): number {
  return (cm * 72) / 2.54;
}
