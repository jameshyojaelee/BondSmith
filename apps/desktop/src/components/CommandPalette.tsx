import React, { useEffect, useMemo, useRef, useState } from "react";
import { ALL_PALETTE_BINDINGS, formatChord, type KeyBinding } from "../data/keymaps";
import type { RuntimeCapabilities } from "../ipc/client";

export interface CommandPaletteProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly onExecute: (action: string) => void;
  readonly capabilities?: RuntimeCapabilities;
}

const SCOPE_LABEL: Record<KeyBinding["scope"], string> = {
  Global: "Global",
  DrawOpenSpace: "Draw",
  DrawHoverAtom: "Hover Atom",
  DrawHoverBond: "Hover Bond",
  Spectra: "Spectra",
};

const V04_PALETTE_BINDINGS: readonly KeyBinding[] = [
  {
    scope: "Global",
    chord: "Shift+Mod+N",
    action: "ui.quick_insert",
    description: "Quick Insert Name / CAS / Template (⇧⌘N)",
    keywords: "quick insert name cas smiles iupac template boc binap omnibar",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ui.examples_gallery",
    description: "Lab Examples Gallery",
    keywords: "examples gallery suzuki paclitaxel ibuprofen phenylacetaldehyde demo",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "chem.conformer_3d",
    description: "3D Conformer Viewer",
    keywords: "3d conformer xyz view ball stick spacefill geometry",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.predict_shifts",
    description: "Predict ¹H/¹³C NMR Shifts",
    keywords: "predict nmr shifts 1h 13c chemical shift overlay ghost",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.auto_assign",
    description: "Auto-Assign NMR (Hungarian)",
    keywords: "auto assign hungarian nmr peaks match multiplet",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.open_multi_vendor",
    description: "Open JCAMP-DX / Varian / CSV Spectrum",
    keywords: "open jcamp dx jdx varian agilent csv tsv spectrum nmr",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ui.export_chemical_formats",
    description: "Export CDX / CDXML / MOL / SDF / XYZ",
    keywords: "export cdx cdxml mol sdf xyz v2000 v3000 interchange",
  },
];

const V05_PALETTE_BINDINGS: readonly KeyBinding[] = [
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.open_2d",
    description: "Open 2D NMR Spectrum",
    keywords: "2d nmr hsqc hmbc cosy noesy roesy tocsy dosy contour spectrum",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.open_2d_file",
    description: "Open 2D NMR File (.ft2 / .dat)",
    keywords: "2d nmr open file nmrpipe ft2 ft1 dat ser 2rr hsqc cosy hmbc",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.auto_assign_2d",
    description: "Joint 1D+2D Auto-Assign",
    keywords: "2d auto assign joint hsqc hmbc cosy noesy correlation arcs",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "chem.tlc_plate",
    description: "TLC Plate Builder",
    keywords: "tlc plate chromatography rf uv254 kmno4 ninhydrin stain svg",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "chem.helm_builder",
    description: "HELM Biopolymer Builder",
    keywords: "helm biopolymer peptide dna rna oligonucleotide phosphorothioate cyclic esi",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "chem.check_mechanism",
    description: "Check Mechanism Step",
    keywords: "mechanism curved arrow fishhook electron push octet charge conservation",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.supporting_info",
    description: "Supporting Information Compiler",
    keywords: "supporting information si pdf docx compiler jacs acs rsc nature experimental",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.batch_folder",
    description: "Batch NMR Folder Processor",
    keywords: "batch nmr folder auto process group multi nucleus fulmer",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.deconvolve_region",
    description: "Deconvolve Visible NMR Region",
    keywords: "deconvolve deconvolution voigt pseudo voigt lorentzian gaussian line shape fit",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.detect_impurities",
    description: "Detect Trace Impurities (Fulmer)",
    keywords: "trace impurities fulmer 2010 solvent etoac dcm water grease badges",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "view.toggle_cip_labels",
    description: "Toggle CIP (R/S/E/Z) Labels",
    keywords: "cip stereochemistry r s e z stereocenter labels toggle",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "view.toggle_atom_numbers",
    description: "Toggle Atom Numbers",
    keywords: "atom numbers numbering index labels toggle",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.latex_chemfig",
    description: "Export LaTeX chemfig",
    keywords: "export latex chemfig tikz tex manuscript macro",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.nmredata",
    description: "Export NMReData v2.0",
    keywords: "export nmredata sdf fair archive nmr assignments v2.0",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ai.rank_regioisomers_case",
    description: "Rank Regioisomers (CASE)",
    keywords: "case referee rank regioisomers isomers elucidation posterior hrms hsqc hmbc",
  },
];

const V11_PALETTE_BINDINGS: readonly KeyBinding[] = [
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.dft_giao",
    description: "DFT-GIAO Boltzmann NMR & DP4+...",
    keywords: "dft giao orca gaussian xtb crest dp4 dp4+ boltzmann cheshire nmr spectra",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "ms.adductomics",
    description: "LC-HRMS/MS Adductomics & .mzML Screener...",
    keywords: "adduct adductomics dna rna protein gsh microplastic polymer cisplatin mzml hrms exposomics ms",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ai.case_verification_25_gates",
    description: "25-Gate RDKit CASE Verification...",
    keywords: "case 25-gate gates verify elucidation isomer regioisomer rdkit 3d forward ai verification",
  },
];

const V12_PALETTE_BINDINGS: readonly KeyBinding[] = [
  {
    scope: "Global",
    chord: "Shift+Mod+I",
    action: "ui.toggle_ai",
    description: "Toggle Opt-In AI Assistant & MCP Hub",
    keywords: "ai assistant mcp hub opt-in byo llm drawer settings",
  },
  {
    scope: "Spectra",
    chord: ":",
    action: "spectra.focus_cli",
    description: "Focus Spectroscopy CLI Prompt (efp; apk; abs; sref; xfb)",
    keywords: "spectroscopy cli command prompt efp apk abs lb sref pp int xfb chain",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "ms.load_mzml",
    description: "Load LC-HRMS/MS .mzML Run (EIC & HRMS Match)",
    keywords: "mzml lcms hrms eic tic bpc uv dad chiral ee numpress",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.reviewer2_audit",
    description: "Reviewer #2 Pre-Submission Audit & Supporting Info",
    keywords: "reviewer 2 audit pre-flight blockers hrms fid provenance supporting info",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.collaborator_bundle",
    description: "Export Air-Gapped .nmr.html Collaborator Bundle",
    keywords: "collaborator bundle air-gapped nmr html offline viewer cdx docx sdf",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.overleaf_sty",
    description: "Export Overleaf / LaTeX compounds.sty",
    keywords: "overleaf latex compounds sty macro synchronized numbering",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "export.patch_docx",
    description: "Track-Changes-Safe .docx In-Place Patch",
    keywords: "docx word track changes ooxml patch experimental",
  },
];

const PALETTE_ITEMS: readonly KeyBinding[] = [
  ...ALL_PALETTE_BINDINGS,
  ...V04_PALETTE_BINDINGS,
  ...V05_PALETTE_BINDINGS,
  ...V11_PALETTE_BINDINGS,
  ...V12_PALETTE_BINDINGS,
];

function isActionSupported(action: string, caps?: RuntimeCapabilities): boolean {
  if (!caps) return true;
  if (action === "ui.toggle_ai" || action === "ai.rank_regioisomers_case") {
    return caps.ai;
  }
  if (action === "ai.case_verification_25_gates") {
    return caps.rdkit;
  }
  if (action === "spectra.open_2d" || action === "spectra.open_2d_file" || action === "spectra.auto_assign_2d") {
    return caps.nmr2d;
  }
  if (action === "ms.load_mzml" || action === "ms.adductomics") {
    return caps.mzml;
  }
  if (action === "spectra.batch_folder") {
    return caps.nativeFs;
  }
  return true;
}

export const CommandPalette: React.FC<CommandPaletteProps> = ({
  open,
  onClose,
  onExecute,
  capabilities,
}) => {
  const [query, setQuery] = useState("");
  const [activeIndex, setActiveIndex] = useState(0);
  const listRef = useRef<HTMLDivElement | null>(null);

  const availableItems = useMemo(
    () => PALETTE_ITEMS.filter((b) => isActionSupported(b.action, capabilities)),
    [capabilities],
  );

  const matches = useMemo<readonly KeyBinding[]>(() => {
    const q = query.trim().toLowerCase();
    if (!q) return availableItems.slice(0, 14);
    const scored: Array<{ item: KeyBinding; score: number }> = [];
    for (const b of availableItems) {
      const desc = b.description.toLowerCase();
      const act = b.action.toLowerCase();
      const chord = b.chord.toLowerCase();
      const kw = (b.keywords ?? "").toLowerCase();
      let score = 0;
      if (desc.startsWith(q)) score = 100;
      else if (desc.includes(q)) score = 70;
      else if (kw.includes(q)) score = 60;
      else if (act.includes(q)) score = 40;
      else if (chord.includes(q)) score = 20;
      if (score > 0) scored.push({ item: b, score });
    }
    scored.sort((a, b) => b.score - a.score);
    return scored.slice(0, 14).map((s) => s.item);
  }, [availableItems, query]);

  useEffect(() => {
    setActiveIndex(0);
  }, [query, open]);

  useEffect(() => {
    if (!open) return;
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

  useEffect(() => {
    if (!open) return;
    const activeEl = listRef.current?.querySelector<HTMLElement>(".palette-row.is-active");
    activeEl?.scrollIntoView({ block: "nearest" });
  }, [activeIndex, open, matches]);

  if (!open) return null;

  const runItem = (item: KeyBinding | undefined): void => {
    if (!item) return;
    onExecute(item.action);
    setQuery("");
    setActiveIndex(0);
    onClose();
  };

  return (
    <div className="palette-backdrop" onClick={onClose}>
      <div
        className="palette-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="BondSmith Command Palette"
        onClick={(e) => e.stopPropagation()}
      >
        <input
          type="text"
          className="palette-input"
          autoFocus
          value={query}
          onChange={(e) => setQuery(e.target.value)}
          onKeyDown={(e) => {
            if (e.key === "Escape") {
              e.preventDefault();
              e.stopPropagation();
              onClose();
            } else if (e.key === "ArrowDown") {
              e.preventDefault();
              setActiveIndex((idx) => (matches.length > 0 ? (idx + 1) % matches.length : 0));
            } else if (e.key === "ArrowUp") {
              e.preventDefault();
              setActiveIndex((idx) =>
                matches.length > 0 ? (idx - 1 + matches.length) % matches.length : 0,
              );
            } else if (e.key === "Enter") {
              e.preventDefault();
              runItem(matches[activeIndex] ?? matches[0]);
            }
          }}
          placeholder="Search commands, elements, rings, NMR actions (e.g. Nitrogen, Benzene, Zoom, Guide)…"
        />
        <div ref={listRef} className="palette-list" role="listbox" aria-label="Matching commands">
          {matches.length === 0 ? (
            <div className="palette-empty">No matching commands for “{query}”</div>
          ) : (
            matches.map((item, idx) => {
              const active = idx === activeIndex;
              return (
                <button
                  key={`${item.scope}:${item.action}:${item.chord}`}
                  type="button"
                  role="option"
                  aria-selected={active}
                  className={`palette-row ${active ? "is-active" : ""}`}
                  onMouseEnter={() => setActiveIndex(idx)}
                  onClick={() => runItem(item)}
                >
                  <span className="palette-desc">{item.description}</span>
                  <span className="palette-meta">
                    <span className="palette-scope">{SCOPE_LABEL[item.scope]}</span>
                    <kbd>{formatChord(item.chord)}</kbd>
                  </span>
                </button>
              );
            })
          )}
        </div>
      </div>
    </div>
  );
};
