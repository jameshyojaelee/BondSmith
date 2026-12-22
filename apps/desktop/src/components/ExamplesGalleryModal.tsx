import React, { useCallback, useEffect, useState } from "react";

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
    title: "Suzuki–Miyaura Reaction + Stoichiometry",
    categoryTag: "Draw + Stoich",
    metaTag: "Pd(PPh₃)₄ · Cross-Coupling",
    description:
      "4-bromoanisole + phenylboronic acid → 4-methoxybiphenyl with Pd(PPh₃)₄ conditions, ready for live stoichiometry & Structure Check.",
    highlights: [
      "Complete reaction scheme with catalyst & base conditions",
      "Live limiting-reagent stoichiometry & molar mass table",
      "Real-time Structure Check & valence inspection",
    ],
    ctaLabel: "Open Suzuki Scheme",
  },
  {
    id: "paclitaxel_plate",
    title: "Paclitaxel ACS 14.4 pt Publication Plate",
    categoryTag: "Draw + Med-Chem + 3D",
    metaTag: "C₄₇H₅₁NO₁₄ · 11 Stereocenters",
    description:
      "11 stereocenters, 0 ink overlaps, instant 3D conformer, Lipinski/QED & isotope pattern.",
    highlights: [
      "ACS 14.4 pt publication geometry with zero label collisions",
      "Instant 3D conformer preview & stereochemical wedges",
      "Live Lipinski / QED scorecard & high-res isotope envelope",
    ],
    ctaLabel: "Open Paclitaxel Plate",
  },
  {
    id: "phenylacetaldehyde_nmr",
    title: "Phenylacetaldehyde ¹H + DEPT-135 Bruker NMR",
    categoryTag: "Spectra + Live Auto-Assign",
    metaTag: "BMRB bmse000427 · 1D NMR",
    description:
      "Real BMRB bmse000427 dataset with predicted shift overlay & 1-click Hungarian Auto-Assign.",
    highlights: [
      "Authentic Bruker ¹H and DEPT-135 experimental spectra",
      "Predicted shift overlay aligned to every proton & carbon",
      "1-click Hungarian Auto-Assign directly onto the structure",
    ],
    ctaLabel: "Open Bruker NMR Study",
  },
  {
    id: "ibuprofen_stereo",
    title: "(S)-Ibuprofen Stereocenter & Live Structure Check",
    categoryTag: "Draw + Lint + AI",
    metaTag: "C₁₃H₁₈O₂ · Chiral (S)-Isomer",
    description:
      "Chiral drug ready for wedge inspection, pKa/cLogP/TPSA, and BYO AI prompting.",
    highlights: [
      "Explicit (S)-stereocenter ready for wedge & CIP inspection",
      "Instant pKa, cLogP, TPSA & exact mass med-chem readout",
      "Prepared context for BYO AI chemistry assistant prompts",
    ],
    ctaLabel: "Open (S)-Ibuprofen",
  },
];

/** Minimal archival vector schematics for each lab workflow (100% inline SVG, zero external assets). */
const ExampleSchematic: React.FC<{ readonly id: LabExampleId }> = ({ id }) => {
  if (id === "suzuki_scheme") {
    return (
      <svg
        width="100%"
        height="54"
        viewBox="0 0 320 54"
        fill="none"
        aria-hidden="true"
      >
        {/* 4-bromoanisole */}
        <g stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round">
          <polygon points="36,15 48,22 48,36 36,43 24,36 24,22" />
          <line x1="36" y1="19" x2="44.5" y2="24" />
          <line x1="44.5" y1="34" x2="36" y2="39" />
          <line x1="27.5" y1="24" x2="27.5" y2="34" />
          <line x1="24" y1="29" x2="14" y2="29" />
          <line x1="48" y1="29" x2="58" y2="29" />
        </g>
        <text x="61" y="32.5" fontSize="9.5" fill="var(--accent-ink)" fontFamily="var(--font-mono)" fontWeight="600">
          Br
        </text>
        <text x="80" y="32" fontSize="11" fill="var(--ink-muted)" fontFamily="var(--font-ui)">
          +
        </text>
        {/* phenylboronic acid */}
        <g stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round">
          <polygon points="109,15 121,22 121,36 109,43 97,36 97,22" />
          <line x1="109" y1="19" x2="117.5" y2="24" />
          <line x1="117.5" y1="34" x2="109" y2="39" />
          <line x1="100.5" y1="24" x2="100.5" y2="34" />
          <line x1="121" y1="29" x2="131" y2="29" />
        </g>
        <text x="134" y="32.5" fontSize="9" fill="var(--ink-secondary)" fontFamily="var(--font-mono)">
          B(OH)₂
        </text>
        {/* reaction arrow */}
        <g stroke="var(--accent)" strokeWidth="1.5" strokeLinecap="round" strokeLinejoin="round">
          <line x1="176" y1="29" x2="222" y2="29" />
          <polyline points="216.5,24.5 222,29 216.5,33.5" />
        </g>
        <text
          x="199"
          y="21"
          textAnchor="middle"
          fontSize="8.5"
          fill="var(--ink-muted)"
          fontFamily="var(--font-mono)"
        >
          Pd(PPh₃)₄
        </text>
        {/* 4-methoxybiphenyl */}
        <g stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round">
          <polygon points="249,15 261,22 261,36 249,43 237,36 237,22" />
          <line x1="261" y1="29" x2="273" y2="29" stroke="var(--accent)" strokeWidth="1.8" />
          <polygon points="285,15 297,22 297,36 285,43 273,36 273,22" />
          <line x1="237" y1="29" x2="228" y2="29" />
        </g>
      </svg>
    );
  }

  if (id === "paclitaxel_plate") {
    return (
      <svg
        width="100%"
        height="54"
        viewBox="0 0 320 54"
        fill="none"
        aria-hidden="true"
      >
        {/* Stylized polycyclic taxane core + stereogenic wedges */}
        <g stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round">
          <polygon points="104,17 120,12 135,20 135,36 120,44 104,35" />
          <polyline points="135,20 154,13 173,19 180,35 164,45 144,42 135,36" />
          <polyline points="173,19 191,17 199,31 188,43 180,35" />
          <rect x="197" y="25" width="13" height="13" rx="1" />
          <line x1="104" y1="26" x2="84" y2="26" />
          <polygon points="71,16 84,23 84,36 71,43 58,36 58,23" opacity="0.65" />
          <line x1="154" y1="13" x2="154" y2="5" />
          <line x1="173" y1="19" x2="180" y2="9" />
        </g>
        {/* Solid stereogenic wedges in crimson accent */}
        <polygon points="135,20 129,9 135,8" fill="var(--accent)" />
        <polygon points="164,45 170,51 164,52" fill="var(--accent)" />
        {/* Hashed wedge cue */}
        <g stroke="var(--accent)" strokeWidth="1.2" strokeLinecap="round">
          <line x1="145" y1="34" x2="148" y2="37" />
          <line x1="148" y1="30" x2="152" y2="34" />
          <line x1="151" y1="26" x2="156" y2="31" />
        </g>
        <text
          x="226"
          y="24"
          fontSize="9"
          fill="var(--ink-secondary)"
          fontFamily="var(--font-mono)"
          fontWeight="600"
        >
          ACS 14.4 pt
        </text>
        <text
          x="226"
          y="37"
          fontSize="8.5"
          fill="var(--ink-muted)"
          fontFamily="var(--font-mono)"
        >
          11 chiral · 0 overlap
        </text>
      </svg>
    );
  }

  if (id === "phenylacetaldehyde_nmr") {
    return (
      <svg
        width="100%"
        height="54"
        viewBox="0 0 320 54"
        fill="none"
        aria-hidden="true"
      >
        {/* Baseline */}
        <line x1="16" y1="38" x2="304" y2="38" stroke="var(--border-strong)" strokeWidth="1" />
        {/* 1H spectrum trace: aldehyde ~9.7 ppm, aromatic ~7.3 ppm, CH2 ~3.7 ppm */}
        <path
          d="M 18 38 L 44 38 L 46 11 L 48 38 L 112 38 L 115 24 L 117 16 L 119 26 L 122 13 L 124 25 L 127 18 L 129 38 L 236 38 L 238 19 L 240 38 L 242 19 L 244 38 L 302 38"
          stroke="currentColor"
          strokeWidth="1.4"
          strokeLinecap="round"
          strokeLinejoin="round"
        />
        {/* Inverted DEPT-135 CH2 resonance */}
        <path
          d="M 239 38 L 241 50 L 243 38"
          stroke="var(--accent)"
          strokeWidth="1.5"
          strokeLinecap="round"
          strokeLinejoin="round"
        />
        {/* Predicted shift markers */}
        <circle cx="46" cy="8" r="2.2" fill="var(--accent)" />
        <circle cx="122" cy="9" r="2.2" fill="var(--accent)" />
        <circle cx="241" cy="14" r="2.2" fill="var(--accent)" />
        <text x="46" y="49" textAnchor="middle" fontSize="8" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
          9.7 ppm
        </text>
        <text x="122" y="49" textAnchor="middle" fontSize="8" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
          7.3 ppm
        </text>
        <text x="241" y="49" textAnchor="middle" fontSize="8" fill="var(--accent-ink)" fontFamily="var(--font-mono)">
          3.7
        </text>
      </svg>
    );
  }

  return (
    <svg
      width="100%"
      height="54"
      viewBox="0 0 320 54"
      fill="none"
      aria-hidden="true"
    >
      {/* (S)-Ibuprofen stylized schematic */}
      <g stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round">
        {/* Isobutyl tail */}
        <polyline points="56,18 70,29 56,40" />
        <line x1="70" y1="29" x2="90" y2="29" />
        <line x1="90" y1="29" x2="104" y2="29" />
        {/* Para-phenylene ring */}
        <polygon points="118,15 132,22 132,36 118,43 104,36 104,22" />
        <line x1="118" y1="19" x2="128" y2="24" />
        <line x1="128" y1="34" x2="118" y2="39" />
        <line x1="108" y1="24" x2="108" y2="34" />
        {/* Stereocenter & propanoic acid */}
        <line x1="132" y1="29" x2="152" y2="29" />
        <line x1="152" y1="29" x2="169" y2="20" />
        <line x1="167.5" y1="20" x2="167.5" y2="9" />
        <line x1="170.5" y1="20" x2="170.5" y2="9" />
        <line x1="169" y1="20" x2="184" y2="28" />
      </g>
      {/* Solid (S) methyl wedge */}
      <polygon points="152,29 148,44 156,44" fill="var(--accent)" />
      <circle cx="152" cy="29" r="2.2" fill="var(--accent)" />
      <text x="187" y="31.5" fontSize="9.5" fill="var(--ink-secondary)" fontFamily="var(--font-mono)" fontWeight="600">
        OH
      </text>
      <text x="165" y="7.5" fontSize="8.5" fill="var(--ink-secondary)" fontFamily="var(--font-mono)">
        O
      </text>
      <text x="220" y="24" fontSize="9" fill="var(--accent-ink)" fontFamily="var(--font-mono)" fontWeight="600">
        (S)-Center
      </text>
      <text x="220" y="37" fontSize="8.5" fill="var(--ink-muted)" fontFamily="var(--font-mono)">
        pKa 4.9 · cLogP 3.5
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
        border: "rgba(var(--accent-rgb), 0.24)",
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
  width: min(840px, 100%);
  max-height: min(90vh, 760px);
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
  padding: 4px 8px;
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
  line-height: 1.3;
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
              BondSmith Curated Lab Workflows
            </span>
            <h2 id="bs-eg-modal-title" className="bs-eg-title">
              Start from a Real Lab Example
            </h2>
            <p className="bs-eg-subtitle">
              Launch a publication-grade reaction, natural product plate, or experimental Bruker NMR study in one click.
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
                  className="bs-eg-card"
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
                    <ExampleSchematic id={example.id} />
                  </div>

                  <h3 className="bs-eg-card-title">{example.title}</h3>
                  <p className="bs-eg-card-desc">{example.description}</p>

                  <div>
                    <div className="bs-eg-list-label">What you’ll see</div>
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
