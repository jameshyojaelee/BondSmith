import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import {
  buildHelmBiopolymer,
  type BiopolymerBuildResultDto,
} from "../ipc/client";
import { formatChemTypography } from "./MarkdownChem";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

export type HelmBuilderMode = "peptide" | "dna" | "rna" | "modified_oligo";

export interface HelmEsiIon {
  readonly label: string;
  readonly polarity: "positive" | "negative";
  readonly charge: number;
  readonly monoisotopicMz: number;
  readonly averageMz: number;
}

export interface ParsedBiopolymerMonomer {
  readonly code: string;
  readonly helmSymbol: string;
  readonly displayLabel: string;
  readonly kind: "amino_acid" | "dna" | "rna" | "ome_rna" | "fluoro_rna" | "lna";
  readonly linkageAfter?: "peptide" | "po" | "ps";
}

export interface HelmAnalysisResult {
  readonly ok: boolean;
  readonly error?: string;
  readonly mode: HelmBuilderMode;
  readonly cyclic: boolean;
  readonly nCap: string;
  readonly cCap: string;
  readonly monomers: readonly ParsedBiopolymerMonomer[];
  readonly helm: string;
  readonly canonicalSequence: string;
  readonly formulaAscii: string;
  readonly formulaFormatted: string;
  readonly monoisotopicMw: number;
  readonly averageMw: number;
  readonly esiIons: readonly HelmEsiIon[];
}

export interface HelmBuilderInsertPayload extends HelmAnalysisResult {
  readonly rawInput: string;
}

export interface HelmBuilderModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly initialMode?: HelmBuilderMode;
  readonly initialSequence?: string;
  readonly initialCyclic?: boolean;
  readonly onInsert?: (payload: HelmBuilderInsertPayload) => void | boolean | Promise<void | boolean>;
}

const MODE_META: readonly {
  readonly id: HelmBuilderMode;
  readonly label: string;
  readonly placeholder: string;
  readonly hint: string;
}[] = [
  {
    id: "peptide",
    label: "Peptide",
    placeholder: "Ac-RGD-NH2, Ala-Gly-Ser, Cyclo(RGDfV), or PEPTIDE1{A.G.S}$$$$",
    hint: "Supports 1-letter (RGD), 3-letter (Ala-Gly-Ser), lowercase D-residues (f -> dF), N/C caps (Ac-, -NH2), and HELM 1.0.",
  },
  {
    id: "dna",
    label: "DNA",
    placeholder: "5'-ATCGAT-3' or RNA1{d(A)P.d(T)P.d(C)P.d(G)P.d(A)P.d(T)}$$$$",
    hint: "Deoxyribonucleotide strand with phosphodiester (or * phosphorothioate) backbone.",
  },
  {
    id: "rna",
    label: "RNA",
    placeholder: "5'-GCAUGC-3' or RNA1{R(G)P.R(C)P.R(A)P.R(U)P.R(G)P.R(C)}$$$$",
    hint: "Ribonucleotide strand with 2'-OH ribose backbone.",
  },
  {
    id: "modified_oligo",
    label: "Modified Oligo / Phosphorothioate",
    placeholder: "5'-mA*mG*C*U-3' or 5'-mA*fG*mC*fU*mA*mG-3'",
    hint: "Prefix m = 2'-OMe, f = 2'-F, + or l = LNA, d = DNA, * = phosphorothioate ([sP]), 5'-PO4 = 5'-phosphate.",
  },
];

export interface HelmPresetSpec {
  readonly id: string;
  readonly label: string;
  readonly subtitle: string;
  readonly mode: HelmBuilderMode;
  readonly sequence: string;
  readonly cyclic: boolean;
}

export const HELM_BUILDER_PRESETS: readonly HelmPresetSpec[] = [
  {
    id: "cyclo-rgdfv",
    label: "Cyclo(RGDfV)",
    subtitle: "Cyclic pentapeptide · D-Phe",
    mode: "peptide",
    sequence: "RGDfV",
    cyclic: true,
  },
  {
    id: "glutathione",
    label: "Glutathione",
    subtitle: "H-Glu-Cys-Gly-OH · antioxidant",
    mode: "peptide",
    sequence: "H-Glu-Cys-Gly-OH",
    cyclic: false,
  },
  {
    id: "sirna-6mer",
    label: "siRNA 6-mer",
    subtitle: "2'-OMe / 2'-F / PS oligo",
    mode: "modified_oligo",
    sequence: "5'-mA*mG*C*U*mA*mG-3'",
    cyclic: false,
  },
  {
    id: "dna-6mer",
    label: "DNA 6-mer",
    subtitle: "5'-ATCGAT-3' hexamer",
    mode: "dna",
    sequence: "5'-ATCGAT-3'",
    cyclic: false,
  },
];

function mapBeadKind(
  mode: HelmBuilderMode,
  sugar: string,
): ParsedBiopolymerMonomer["kind"] {
  if (mode === "peptide") return "amino_acid";
  const s = sugar.toLowerCase();
  if (s.includes("ome") || s === "m") return "ome_rna";
  if (s.includes("fluoro") || s === "f") return "fluoro_rna";
  if (s.includes("lna") || s === "l") return "lna";
  if (s.includes("deoxy") || s === "d" || mode === "dna") return "dna";
  return "rna";
}

function mapLinkage(
  nextLinkage: string,
): ParsedBiopolymerMonomer["linkageAfter"] {
  const l = nextLinkage.toLowerCase();
  if (l === "terminal" || l === "none" || !l) return undefined;
  if (l.includes("ps") || l.includes("thio")) return "ps";
  if (l.includes("po") || l.includes("phospho")) return "po";
  return "peptide";
}

function dtoToAnalysis(
  dto: BiopolymerBuildResultDto,
  mode: HelmBuilderMode,
): HelmAnalysisResult {
  const monomers: ParsedBiopolymerMonomer[] = dto.beads.map((b) => ({
    code: b.short_code || b.symbol,
    helmSymbol: b.symbol,
    displayLabel: b.is_d_isomer ? `d-${b.symbol}` : b.symbol,
    kind: mapBeadKind(mode, b.sugar),
    linkageAfter: mapLinkage(b.next_linkage),
  }));
  const esiIons: HelmEsiIon[] = dto.esi_envelope.map((ion) => ({
    label: ion.label,
    polarity: ion.charge < 0 ? "negative" : "positive",
    charge: Math.abs(ion.charge) || 1,
    monoisotopicMz: ion.mz,
    averageMz: ion.average_mz,
  }));
  return {
    ok: true,
    mode,
    cyclic: dto.cyclic,
    nCap: mode === "peptide" ? "H-" : "5'-",
    cCap: mode === "peptide" ? "-OH" : "-3'",
    monomers,
    helm: dto.helm,
    canonicalSequence: dto.normalized_sequence,
    formulaAscii: dto.formula,
    formulaFormatted: formatChemTypography(dto.formula),
    monoisotopicMw: dto.monoisotopic_mass,
    averageMw: dto.average_mw,
    esiIons,
  };
}

function errorAnalysis(
  mode: HelmBuilderMode,
  cyclic: boolean,
  error: string,
): HelmAnalysisResult {
  return {
    ok: false,
    error,
    mode,
    cyclic,
    nCap: mode === "peptide" ? "H-" : "5'-",
    cCap: mode === "peptide" ? "-OH" : "-3'",
    monomers: [],
    helm: "",
    canonicalSequence: "",
    formulaAscii: "",
    formulaFormatted: "",
    monoisotopicMw: 0,
    averageMw: 0,
    esiIons: [],
  };
}

export const HelmBuilderModal: React.FC<HelmBuilderModalProps> = ({
  open,
  onClose,
  initialMode = "peptide",
  initialSequence = "Ac-RGD-NH2",
  initialCyclic = false,
  onInsert,
}) => {
  const titleId = useId();
  const seqInputId = useId();

  const [mode, setMode] = useState<HelmBuilderMode>(initialMode);
  const [sequence, setSequence] = useState(initialSequence);
  const [cyclic, setCyclic] = useState(initialCyclic);
  const [activePresetId, setActivePresetId] = useState<string | null>(null);
  const [copiedKey, setCopiedKey] = useState<string | null>(null);
  const [inserting, setInserting] = useState(false);
  const [computing, setComputing] = useState(false);
  const [analysis, setAnalysis] = useState<HelmAnalysisResult>(() =>
    errorAnalysis(initialMode, initialCyclic, ""),
  );
  const dialogRef = useRef<HTMLDivElement | null>(null);
  const reqSeqRef = useRef(0);
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!inserting) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, inserting, onClose]);

  // Delegate all HELM parsing, elemental formula, CODATA exact mass, and ESI envelope
  // calculation to the pure-Rust `chem_build_helm_biopolymer` IPC engine (Desktop & WASM).
  useEffect(() => {
    if (!open) return;
    const trimmed = sequence.trim();
    if (!trimmed) {
      setAnalysis(errorAnalysis(mode, cyclic, "Enter a peptide, DNA, RNA, or HELM 1.0 sequence."));
      setComputing(false);
      return;
    }
    const seqId = ++reqSeqRef.current;
    setComputing(true);
    const timer = window.setTimeout(() => {
      void buildHelmBiopolymer({
        sequence: trimmed,
        kind: mode,
        cyclic,
        insert_into_canvas: false,
      })
        .then((dto) => {
          if (reqSeqRef.current !== seqId) return;
          setAnalysis(dtoToAnalysis(dto, mode));
        })
        .catch((err: unknown) => {
          if (reqSeqRef.current !== seqId) return;
          setAnalysis(
            errorAnalysis(mode, cyclic, err instanceof Error ? err.message : String(err)),
          );
        })
        .finally(() => {
          if (reqSeqRef.current === seqId) setComputing(false);
        });
    }, 90);
    return () => window.clearTimeout(timer);
  }, [open, sequence, mode, cyclic]);

  const activeModeMeta = useMemo(
    () => MODE_META.find((m) => m.id === mode) ?? MODE_META[0],
    [mode],
  );

  const handleModeSwitch = useCallback((nextMode: HelmBuilderMode) => {
    setMode(nextMode);
    setActivePresetId(null);
    setCyclic(false);
    if (nextMode === "peptide") setSequence("Ac-RGD-NH2");
    else if (nextMode === "dna") setSequence("5'-ATCGAT-3'");
    else if (nextMode === "rna") setSequence("5'-GCAUGC-3'");
    else setSequence("5'-mA*mG*C*U-3'");
  }, []);

  const applyPreset = useCallback((preset: HelmPresetSpec) => {
    setMode(preset.mode);
    setSequence(preset.sequence);
    setCyclic(preset.cyclic);
    setActivePresetId(preset.id);
  }, []);

  const copyText = useCallback(async (key: string, text: string) => {
    try {
      await navigator.clipboard?.writeText(text);
    } catch {
      // Clipboard may be unavailable in restricted sandboxes
    }
    setCopiedKey(key);
    window.setTimeout(() => {
      setCopiedKey((prev) => (prev === key ? null : prev));
    }, 1600);
  }, []);

  const handleInsert = useCallback(async () => {
    if (!analysis.ok || inserting || computing) return;
    const payload: HelmBuilderInsertPayload = {
      ...analysis,
      rawInput: sequence.trim(),
    };
    if (!onInsert) {
      onClose();
      return;
    }
    setInserting(true);
    try {
      const result = await onInsert(payload);
      if (result !== false) {
        onClose();
      }
    } finally {
      setInserting(false);
    }
  }, [analysis, inserting, computing, sequence, onInsert, onClose]);

  if (!open) return null;

  return (
    <div
      className="palette-backdrop bs-helm-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && !inserting) onClose();
      }}
    >
      <div
        ref={dialogRef}
        className="bs-helm-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
      >
        <header className="bs-helm-head">
          <div className="bs-helm-head-left">
            <div className="bs-helm-title-row">
              <h2 id={titleId}>Biopolymer &amp; HELM Builder</h2>
              <span className="bs-helm-badge">HELM 1.0 · Rust Engine</span>
            </div>
            <p className="bs-helm-sub">
              Build peptides, DNA, RNA, and modified phosphorothioate oligonucleotides with live Rust CODATA exact mass and multi-charge ESI m/z.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={inserting}
            onClick={() => {
              if (!inserting) onClose();
            }}
            aria-label="Close HELM builder modal"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-helm-body">
          <div className="bs-helm-mode-bar" role="radiogroup" aria-label="Biopolymer class">
            {MODE_META.map((item) => {
              const active = item.id === mode;
              return (
                <button
                  key={item.id}
                  type="button"
                  role="radio"
                  aria-checked={active}
                  className={`bs-helm-mode-btn ${active ? "is-active" : ""}`}
                  onClick={() => handleModeSwitch(item.id)}
                >
                  {item.label}
                </button>
              );
            })}
          </div>

          <div className="bs-helm-presets-row" aria-label="Quick presets">
            <span className="bs-helm-presets-label">Presets</span>
            {HELM_BUILDER_PRESETS.map((preset) => (
              <button
                key={preset.id}
                type="button"
                className={`bs-helm-preset-chip ${activePresetId === preset.id ? "is-active" : ""}`}
                onClick={() => applyPreset(preset)}
                title={preset.subtitle}
              >
                <span>{preset.label}</span>
              </button>
            ))}
          </div>

          <div className="bs-helm-input-row">
            <input
              id={seqInputId}
              type="text"
              className="bs-helm-input"
              value={sequence}
              onChange={(e) => {
                setSequence(e.target.value);
                setActivePresetId(null);
              }}
              placeholder={activeModeMeta?.placeholder}
              aria-label="Biopolymer sequence or HELM 1.0 string"
              spellCheck={false}
            />
            <button
              type="button"
              role="switch"
              aria-checked={cyclic}
              className={`bs-helm-cyclic-btn ${cyclic ? "is-on" : ""}`}
              onClick={() => {
                setCyclic((v) => !v);
                setActivePresetId(null);
              }}
              title="Toggle head-to-tail macrocyclization"
            >
              <span>{cyclic ? "●" : "○"}</span>
              <span>Cyclic</span>
            </button>
          </div>
          <div className="bs-helm-hint">
            {computing ? "Computing HELM & CODATA exact mass in Rust…" : activeModeMeta?.hint}
          </div>

          {!analysis.ok && analysis.error && (
            <div className="bs-helm-error" role="alert">
              {analysis.error}
            </div>
          )}

          {analysis.ok && (
            <>
              <div className="bs-helm-chain-box">
                <div className="bs-helm-chain-head">
                  <span>
                    {analysis.monomers.length} monomer{analysis.monomers.length === 1 ? "" : "s"} ·{" "}
                    {analysis.cyclic ? "Head-to-tail cyclic" : `${analysis.nCap} to ${analysis.cCap}`}
                  </span>
                  <span className="mono">{analysis.canonicalSequence}</span>
                </div>

                <div className="bs-helm-beads" aria-label="Parsed monomer chain">
                  {analysis.cyclic ? (
                    <span className="bs-helm-cap">cyclo(</span>
                  ) : (
                    <span className="bs-helm-cap">{analysis.nCap}</span>
                  )}
                  {analysis.monomers.map((m, idx) => (
                    <React.Fragment key={`${m.code}-${idx}`}>
                      <span className={`bs-helm-bead is-${m.kind}`}>{m.displayLabel}</span>
                      {m.linkageAfter && (
                        <span
                          className={`bs-helm-link ${m.linkageAfter === "ps" ? "is-ps" : ""}`}
                          title={
                            m.linkageAfter === "ps"
                              ? "Phosphorothioate linkage ([sP])"
                              : m.linkageAfter === "po"
                                ? "Phosphodiester linkage (P)"
                                : "Peptide amide bond"
                          }
                        >
                          {m.linkageAfter === "ps" ? "*" : "-"}
                        </span>
                      )}
                    </React.Fragment>
                  ))}
                  {analysis.cyclic ? (
                    <span className="bs-helm-cap">)</span>
                  ) : (
                    <span className="bs-helm-cap">{analysis.cCap}</span>
                  )}
                </div>

                <div className="bs-helm-string-bar">
                  <span className="bs-helm-string-code" title={analysis.helm}>
                    {analysis.helm}
                  </span>
                  <button
                    type="button"
                    className="bs-helm-copy-mini"
                    onClick={() => void copyText("helm", analysis.helm)}
                  >
                    {copiedKey === "helm" ? "Copied ✓" : "Copy HELM"}
                  </button>
                </div>
              </div>

              <div className="bs-helm-metrics">
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Neutral Formula</span>
                  <span className="bs-helm-metric-value">{analysis.formulaFormatted}</span>
                </div>
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Monoisotopic MW</span>
                  <span className="bs-helm-metric-value">
                    {analysis.monoisotopicMw.toFixed(4)} Da
                  </span>
                </div>
                <div className="bs-helm-metric-card">
                  <span className="bs-helm-metric-label">Average MW</span>
                  <span className="bs-helm-metric-value">
                    {analysis.averageMw.toFixed(2)} Da
                  </span>
                </div>
              </div>

              <div className="bs-helm-esi-wrap">
                <table className="bs-helm-esi-table" aria-label="Multi-charge ESI m/z table">
                  <thead>
                    <tr>
                      <th>ESI Ion</th>
                      <th>Mode</th>
                      <th className="is-num">Monoisotopic m/z</th>
                      <th className="is-num">Average m/z</th>
                      <th className="is-num">Copy</th>
                    </tr>
                  </thead>
                  <tbody>
                    {analysis.esiIons.map((ion) => (
                      <tr key={ion.label}>
                        <td className="mono">{ion.label}</td>
                        <td>
                          <span
                            className={`bs-helm-pol ${ion.polarity === "positive" ? "is-pos" : "is-neg"}`}
                          >
                            {ion.polarity === "positive" ? "ESI+" : "ESI-"}
                          </span>
                        </td>
                        <td className="is-num">{ion.monoisotopicMz.toFixed(4)}</td>
                        <td className="is-num">{ion.averageMz.toFixed(2)}</td>
                        <td className="is-num">
                          <button
                            type="button"
                            className="bs-helm-copy-mini"
                            onClick={() =>
                              void copyText(ion.label, ion.monoisotopicMz.toFixed(4))
                            }
                          >
                            {copiedKey === ion.label ? "Copied" : "m/z"}
                          </button>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}
        </div>

        <footer className="bs-helm-footer">
          <button
            type="button"
            className="secondary-btn"
            disabled={inserting}
            onClick={() => {
              if (!inserting) onClose();
            }}
          >
            Cancel
          </button>
          <div className="bs-helm-footer-right">
            <button
              type="button"
              className={`primary-btn ${!analysis.ok || inserting || computing ? "bs-helm-btn-disabled" : ""}`}
              disabled={!analysis.ok || inserting || computing}
              onClick={() => void handleInsert()}
            >
              {inserting ? "Inserting..." : "Insert on Canvas"}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};
