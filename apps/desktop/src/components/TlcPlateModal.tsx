import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import { renderTlcSvg, type TlcPlateDto } from "../ipc/client";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

export type TlcStainPresetId =
  | "uv254"
  | "kmno4"
  | "ninhydrin"
  | "pma"
  | "i2"
  | "cam"
  | "anisaldehyde";

export type TlcSpotShape = "round" | "oval" | "tailing" | "fronting";

export interface TlcStainPreset {
  readonly id: TlcStainPresetId;
  readonly label: string;
  readonly captionLabel: string;
  readonly plateFill: string;
  readonly plateBorder: string;
  readonly defaultSpotColor: string;
  readonly lineInk: string;
  readonly description: string;
}

export interface TlcLane {
  readonly id: string;
  readonly label: string;
}

export interface TlcSpot {
  readonly id: string;
  readonly laneIndex: number;
  readonly rf: number;
  readonly diameter: number;
  readonly shape: TlcSpotShape;
  readonly tailing: number;
  readonly intensity: number;
  readonly color?: string;
  readonly label?: string;
}

export interface TlcPlateConfig {
  readonly lanes: readonly TlcLane[];
  readonly spots: readonly TlcSpot[];
  readonly eluent: string;
  readonly stain: TlcStainPresetId;
  readonly publicationMonochrome: boolean;
  readonly showRfCallouts: boolean;
  readonly showEluentCaption: boolean;
  readonly showStainBadge: boolean;
}

export interface TlcPlateResult {
  readonly config: TlcPlateConfig;
  readonly svg: string;
  readonly widthPx: number;
  readonly heightPx: number;
}

export interface TlcPlateModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly initialConfig?: Partial<TlcPlateConfig>;
  readonly onInsertOntoCanvas?: (result: TlcPlateResult) => void | boolean | Promise<void | boolean>;
  readonly onExportSvg?: (result: TlcPlateResult) => void | boolean | Promise<void | boolean>;
  readonly title?: string;
}

export const TLC_STAIN_PRESETS: readonly TlcStainPreset[] = [
  { id: "uv254", label: "UV 254 nm", captionLabel: "UV (254 nm)", plateFill: "#dff2d4", plateBorder: "#7a9b6d", defaultSpotColor: "#1d271e", lineInk: "#283629", description: "Fluorescence quenching on F254 silica" },
  { id: "kmno4", label: "KMnO₄", captionLabel: "KMnO₄ stain", plateFill: "#f1d7e4", plateBorder: "#a87791", defaultSpotColor: "#d99b00", lineInk: "#542c41", description: "Alkenes, alkynes, alcohols & oxidizable groups" },
  { id: "ninhydrin", label: "Ninhydrin", captionLabel: "Ninhydrin", plateFill: "#faf3e6", plateBorder: "#b8a68a", defaultSpotColor: "#6d2879", lineInk: "#433425", description: "Primary/secondary amines & amino acids" },
  { id: "pma", label: "PMA", captionLabel: "PMA stain", plateFill: "#ebf2d6", plateBorder: "#8f9e69", defaultSpotColor: "#1b3d6f", lineInk: "#323c20", description: "Phosphomolybdic acid (general organic stain)" },
  { id: "i2", label: "I₂", captionLabel: "I₂ vapor", plateFill: "#f7eedb", plateBorder: "#b69f78", defaultSpotColor: "#8b4f18", lineInk: "#493822", description: "Reversible iodine chamber visualization" },
  { id: "cam", label: "CAM", captionLabel: "CAM (Hanessian)", plateFill: "#eef4f8", plateBorder: "#8ca4b5", defaultSpotColor: "#1c4d8f", lineInk: "#233748", description: "Ceric ammonium molybdate (general stain)" },
  { id: "anisaldehyde", label: "Anisaldehyde", captionLabel: "p-Anisaldehyde", plateFill: "#f6ece5", plateBorder: "#b39485", defaultSpotColor: "#7e2553", lineInk: "#422c24", description: "Nucleophiles, alcohols, aldehydes & terpenes" },
];

const ELUENT_PRESETS: readonly string[] = [
  "20% EtOAc / Hexanes",
  "30% EtOAc / Hexanes",
  "50% EtOAc / Hexanes",
  "5% MeOH / DCM",
  "10% MeOH / DCM",
];

const SPOT_COLOR_SWATCHES: readonly { readonly hex: string; readonly name: string }[] = [
  { hex: "", name: "Stain Default" },
  { hex: "#0072B2", name: "Navy" },
  { hex: "#009E73", name: "Teal" },
  { hex: "#D55E00", name: "Vermilion" },
  { hex: "#E69F00", name: "Orange" },
  { hex: "#CC79A7", name: "Purple" },
  { hex: "#111214", name: "Carbon Ink" },
];

const DEFAULT_LANE_NAMES: readonly string[] = ["SM", "Co", "Rxn", "Std", "F1", "F2", "F3", "F4"];
const MIN_LANES = 2;
const MAX_LANES = 8;

function clamp(v: number, lo: number, hi: number): number {
  return Number.isFinite(v) ? Math.max(lo, Math.min(hi, v)) : lo;
}
function round2(v: number): number {
  return Math.round(v * 100) / 100;
}
function makeId(prefix: string): string {
  return `${prefix}-${Math.random().toString(36).slice(2, 8)}`;
}
function getStainPreset(id: TlcStainPresetId): TlcStainPreset {
  return TLC_STAIN_PRESETS.find((p) => p.id === id) ?? TLC_STAIN_PRESETS[0]!;
}

function buildDefaultConfig(overrides?: Partial<TlcPlateConfig>): TlcPlateConfig {
  const lanes: readonly TlcLane[] = overrides?.lanes ?? [
    { id: "lane-0", label: "SM" },
    { id: "lane-1", label: "Co" },
    { id: "lane-2", label: "Rxn" },
  ];
  const spots: readonly TlcSpot[] = overrides?.spots ?? [
    { id: "spot-sm", laneIndex: 0, rf: 0.62, diameter: 11, shape: "round", tailing: 0.12, intensity: 0.85, label: "SM" },
    { id: "spot-co-1", laneIndex: 1, rf: 0.62, diameter: 10, shape: "round", tailing: 0.1, intensity: 0.65 },
    { id: "spot-co-2", laneIndex: 1, rf: 0.34, diameter: 12, shape: "oval", tailing: 0.2, intensity: 0.9, label: "1a" },
    { id: "spot-rxn", laneIndex: 2, rf: 0.34, diameter: 12, shape: "oval", tailing: 0.22, intensity: 0.92, label: "Prod" },
  ];
  return {
    lanes,
    spots,
    eluent: overrides?.eluent ?? "20% EtOAc / Hexanes",
    stain: overrides?.stain ?? "uv254",
    publicationMonochrome: overrides?.publicationMonochrome ?? false,
    showRfCallouts: overrides?.showRfCallouts ?? true,
    showEluentCaption: overrides?.showEluentCaption ?? true,
    showStainBadge: overrides?.showStainBadge ?? true,
  };
}

function toRustPlateDto(config: TlcPlateConfig, width: number, height: number): TlcPlateDto {
  const preset = getStainPreset(config.stain);
  return {
    lanes: config.lanes.map((lane, idx) => ({
      label: lane.label,
      spots: config.spots
        .filter((s) => s.laneIndex === idx)
        .map((s) => ({
          rf: s.rf,
          diameter: s.diameter,
          radius_pt: s.diameter / 2,
          tailing: s.tailing,
          shape: s.shape,
          intensity: s.intensity,
          color_hex: config.publicationMonochrome ? "#111214" : s.color?.trim() || preset.defaultSpotColor,
          label: s.label,
        })),
    })),
    eluent: config.showEluentCaption ? config.eluent : "",
    stain: config.stain,
    show_rf_values: config.showRfCallouts,
    width_pt: width,
    height_pt: height,
  };
}

export const TlcPlateModal: React.FC<TlcPlateModalProps> = ({
  open,
  onClose,
  initialConfig,
  onInsertOntoCanvas,
  onExportSvg,
  title = "TLC Plate Builder",
}) => {
  const titleId = useId();
  const [config, setConfig] = useState<TlcPlateConfig>(() => buildDefaultConfig(initialConfig));
  const [selectedSpotId, setSelectedSpotId] = useState<string | null>(
    () => buildDefaultConfig(initialConfig).spots[0]?.id ?? null,
  );
  const [rustSvg, setRustSvg] = useState<string>("");
  const [busyAction, setBusyAction] = useState<"insert" | "export" | null>(null);
  const [statusMessage, setStatusMessage] = useState<string | null>(null);

  const svgRef = useRef<SVGSVGElement | null>(null);
  const dragRef = useRef<{ readonly pointerId: number; readonly spotId: string; moved: boolean } | null>(null);
  const prevOpenRef = useRef(false);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  const renderSeqRef = useRef(0);
  useModalFocusTrap(open, dialogRef);

  const geometry = useMemo(() => {
    const laneCount = Math.max(MIN_LANES, config.lanes.length);
    const plateW = Math.max(150, laneCount * 42 + 24);
    const plateH = 228;
    const plateX = 24;
    const plateY = 18;
    const width = plateX * 2 + plateW + (config.showRfCallouts ? 56 : 0);
    const height = plateY + plateH + 46;
    const solventFrontY = plateY + 20;
    const baselineY = plateY + plateH - 26;
    const travelH = baselineY - solventFrontY;
    const laneCentersX = config.lanes.map(
      (_, i) => plateX + 14 + ((plateW - 28) * (i + 0.5)) / laneCount,
    );
    return { width, height, plateX, plateY, plateW, plateH, solventFrontY, baselineY, travelH, laneCentersX };
  }, [config.lanes, config.showRfCallouts]);

  useEffect(() => {
    if (open && !prevOpenRef.current) {
      const next = buildDefaultConfig(initialConfig);
      setConfig(next);
      setSelectedSpotId(next.spots[0]?.id ?? null);
      setStatusMessage(null);
      setBusyAction(null);
    }
    prevOpenRef.current = open;
  }, [open, initialConfig]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (busyAction === null) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, busyAction, onClose]);

  // Delegate standalone vector SVG generation to the pure-Rust `chem_render_tlc_svg` IPC engine.
  useEffect(() => {
    if (!open) return;
    const seq = ++renderSeqRef.current;
    const timer = window.setTimeout(() => {
      void renderTlcSvg(toRustPlateDto(config, geometry.width, geometry.height))
        .then((res) => {
          if (renderSeqRef.current === seq && res?.svg) setRustSvg(res.svg);
        })
        .catch(() => undefined);
    }, 60);
    return () => window.clearTimeout(timer);
  }, [open, config, geometry.width, geometry.height]);

  useEffect(() => {
    if (selectedSpotId !== null && !config.spots.some((s) => s.id === selectedSpotId)) {
      setSelectedSpotId(config.spots[0]?.id ?? null);
    }
  }, [config.spots, selectedSpotId]);

  const preset = useMemo(() => getStainPreset(config.stain), [config.stain]);
  const selectedSpot = useMemo(
    () => config.spots.find((s) => s.id === selectedSpotId) ?? null,
    [config.spots, selectedSpotId],
  );

  const rfToY = useCallback(
    (rf: number) => geometry.baselineY - clamp(rf, 0, 1) * geometry.travelH,
    [geometry.baselineY, geometry.travelH],
  );
  const yToRf = useCallback(
    (y: number) => round2(clamp((geometry.baselineY - y) / geometry.travelH, 0, 1)),
    [geometry.baselineY, geometry.travelH],
  );

  const updateSpot = useCallback((spotId: string, patch: Partial<TlcSpot>) => {
    setConfig((prev) => ({
      ...prev,
      spots: prev.spots.map((s) => (s.id === spotId ? { ...s, ...patch } : s)),
    }));
  }, []);

  const addSpot = useCallback(
    (laneIndex: number, rf: number) => {
      const id = makeId("spot");
      const spot: TlcSpot = {
        id,
        laneIndex: clamp(laneIndex, 0, config.lanes.length - 1),
        rf: round2(clamp(rf, 0, 1)),
        diameter: 11,
        shape: "round",
        tailing: 0.15,
        intensity: 0.85,
      };
      setConfig((prev) => ({ ...prev, spots: [...prev.spots, spot] }));
      setSelectedSpotId(id);
    },
    [config.lanes.length],
  );

  const deleteSpot = useCallback((spotId: string) => {
    setConfig((prev) => ({ ...prev, spots: prev.spots.filter((s) => s.id !== spotId) }));
  }, []);

  const setLaneCount = useCallback((nextCount: number) => {
    const count = clamp(nextCount, MIN_LANES, MAX_LANES);
    setConfig((prev) => {
      const lanes: TlcLane[] = [];
      for (let i = 0; i < count; i++) {
        lanes.push(prev.lanes[i] ?? { id: `lane-${i}`, label: DEFAULT_LANE_NAMES[i] ?? `L${i + 1}` });
      }
      return { ...prev, lanes, spots: prev.spots.filter((s) => s.laneIndex < count) };
    });
  }, []);

  const clientToSvgPoint = useCallback(
    (clientX: number, clientY: number) => {
      const svg = svgRef.current;
      if (!svg) return null;
      const rect = svg.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return null;
      return {
        x: ((clientX - rect.left) / rect.width) * geometry.width,
        y: ((clientY - rect.top) / rect.height) * geometry.height,
      };
    },
    [geometry.height, geometry.width],
  );

  const nearestLaneIndex = useCallback(
    (svgX: number) => {
      let best = 0;
      let dist = Infinity;
      geometry.laneCentersX.forEach((cx, i) => {
        const d = Math.abs(cx - svgX);
        if (d < dist) {
          dist = d;
          best = i;
        }
      });
      return best;
    },
    [geometry.laneCentersX],
  );

  const buildLatestResult = useCallback(async (): Promise<TlcPlateResult> => {
    let svg = rustSvg;
    if (!svg) {
      const rendered = await renderTlcSvg(toRustPlateDto(config, geometry.width, geometry.height));
      svg = rendered.svg;
    }
    return { config, svg, widthPx: geometry.width, heightPx: geometry.height };
  }, [config, geometry.height, geometry.width, rustSvg]);

  const handleExportSvg = useCallback(async () => {
    setBusyAction("export");
    setStatusMessage(null);
    try {
      const result = await buildLatestResult();
      if (onExportSvg) {
        const res = await Promise.resolve(onExportSvg(result));
        if (res !== false) setStatusMessage("Exported SVG");
      } else {
        const blob = new Blob([result.svg], { type: "image/svg+xml;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const link = document.createElement("a");
        link.href = url;
        link.download = "tlc-plate.svg";
        document.body.appendChild(link);
        link.click();
        link.remove();
        URL.revokeObjectURL(url);
        setStatusMessage("Downloaded tlc-plate.svg");
      }
    } finally {
      setBusyAction(null);
    }
  }, [buildLatestResult, onExportSvg]);

  const handleInsertOntoCanvas = useCallback(async () => {
    if (!onInsertOntoCanvas) return;
    setBusyAction("insert");
    setStatusMessage(null);
    try {
      const result = await buildLatestResult();
      const res = await Promise.resolve(onInsertOntoCanvas(result));
      if (res !== false) onClose();
    } finally {
      setBusyAction(null);
    }
  }, [buildLatestResult, onClose, onInsertOntoCanvas]);

  if (!open) return null;

  const mono = config.publicationMonochrome;
  const plateFill = mono ? "#ffffff" : preset.plateFill;
  const plateBorder = mono ? "#111214" : preset.plateBorder;
  const lineInk = mono ? "#111214" : preset.lineInk;

  return (
    <div
      className="palette-backdrop bs-tlc-backdrop"
      role="presentation"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && busyAction === null) onClose();
      }}
    >
      <div
        ref={dialogRef}
        className="bs-tlc-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
        onKeyDown={(e) => e.stopPropagation()}
      >
        <header className="bs-tlc-head">
          <div className="bs-tlc-head-left">
            <div className="bs-tlc-title-row">
              <h2 id={titleId}>{title}</h2>
              <span className="bs-tlc-badge">{config.lanes.length} Lanes · Rust Vector SVG</span>
            </div>
            <p className="bs-tlc-sub">
              Click a lane to add a spot, drag spots to adjust Rf or lane, or fine-tune in the inspector.
            </p>
          </div>
          <button
            type="button"
            className="bs-tlc-close"
            aria-label="Close TLC Plate Builder"
            disabled={busyAction !== null}
            onClick={() => {
              if (busyAction === null) onClose();
            }}
          >
            ×
          </button>
        </header>

        <div className="bs-tlc-body">
          <div className="bs-tlc-preview-pane">
            <div className="bs-tlc-stage">
              <svg
                ref={svgRef}
                className="bs-tlc-svg"
                width={geometry.width}
                height={geometry.height}
                viewBox={`0 0 ${geometry.width} ${geometry.height}`}
                role="img"
                aria-label="Interactive TLC plate preview"
                onPointerMove={(e) => {
                  const active = dragRef.current;
                  if (!active || active.pointerId !== e.pointerId) return;
                  const pt = clientToSvgPoint(e.clientX, e.clientY);
                  if (!pt) return;
                  active.moved = true;
                  updateSpot(active.spotId, { laneIndex: nearestLaneIndex(pt.x), rf: yToRf(pt.y) });
                }}
                onPointerUp={(e) => {
                  const active = dragRef.current;
                  if (active && active.pointerId === e.pointerId) {
                    if (e.currentTarget.hasPointerCapture(e.pointerId)) {
                      e.currentTarget.releasePointerCapture(e.pointerId);
                    }
                    dragRef.current = null;
                  }
                }}
              >
                <rect x={0} y={0} width={geometry.width} height={geometry.height} fill="#ffffff" rx={6} />
                <rect
                  x={geometry.plateX}
                  y={geometry.plateY}
                  width={geometry.plateW}
                  height={geometry.plateH}
                  rx={4}
                  fill={plateFill}
                  stroke={plateBorder}
                  strokeWidth={1.25}
                  style={{ cursor: "crosshair" }}
                  onClick={(e) => {
                    if (dragRef.current?.moved) return;
                    const pt = clientToSvgPoint(e.clientX, e.clientY);
                    if (!pt || pt.y < geometry.solventFrontY - 4 || pt.y > geometry.baselineY + 4) return;
                    addSpot(nearestLaneIndex(pt.x), yToRf(pt.y));
                  }}
                />
                <line
                  x1={geometry.plateX + 6}
                  y1={geometry.solventFrontY}
                  x2={geometry.plateX + geometry.plateW - 6}
                  y2={geometry.solventFrontY}
                  stroke={lineInk}
                  strokeWidth={0.9}
                  strokeDasharray="4 3"
                  opacity={0.7}
                  pointerEvents="none"
                />
                <line
                  x1={geometry.plateX + 6}
                  y1={geometry.baselineY}
                  x2={geometry.plateX + geometry.plateW - 6}
                  y2={geometry.baselineY}
                  stroke={lineInk}
                  strokeWidth={1}
                  opacity={0.85}
                  pointerEvents="none"
                />
                {config.lanes.map((lane, i) => {
                  const cx = geometry.laneCentersX[i] ?? geometry.plateX + 30;
                  return (
                    <g key={lane.id} pointerEvents="none">
                      <line x1={cx} y1={geometry.baselineY - 3} x2={cx} y2={geometry.baselineY + 3} stroke={lineInk} strokeWidth={1} />
                      <text x={cx} y={geometry.baselineY + 15} textAnchor="middle" fontSize={10} fontWeight={600} fill={lineInk}>
                        {lane.label}
                      </text>
                    </g>
                  );
                })}
                {config.spots.map((spot) => {
                  const cx = geometry.laneCentersX[spot.laneIndex] ?? geometry.plateX + 30;
                  const cy = rfToY(spot.rf);
                  const rx = Math.max(3, spot.diameter * (spot.shape === "oval" ? 0.56 : 0.45));
                  const ry = Math.max(3, spot.diameter * (spot.shape === "tailing" || spot.shape === "fronting" ? 0.65 + spot.tailing * 0.6 : 0.45));
                  const fill = mono ? "#111214" : spot.color?.trim() || preset.defaultSpotColor;
                  const isSel = spot.id === selectedSpotId;
                  return (
                    <g
                      key={spot.id}
                      style={{ cursor: "grab" }}
                      onPointerDown={(e) => {
                        e.stopPropagation();
                        setSelectedSpotId(spot.id);
                        svgRef.current?.setPointerCapture(e.pointerId);
                        dragRef.current = { pointerId: e.pointerId, spotId: spot.id, moved: false };
                      }}
                    >
                      <ellipse cx={cx} cy={cy} rx={rx} ry={ry} fill={fill} fillOpacity={clamp(spot.intensity, 0.15, 1)} />
                      {isSel && (
                        <ellipse cx={cx} cy={cy} rx={rx + 3} ry={ry + 3} fill="none" stroke="var(--accent, #9e1b32)" strokeWidth={1.3} strokeDasharray="2 2" />
                      )}
                      {config.showRfCallouts && (
                        <text x={geometry.plateX + geometry.plateW + 6} y={cy + 3} fontSize={9.5} fontFamily="var(--font-mono)" fill={lineInk}>
                          {spot.label ? `${spot.label} ` : ""}Rf {spot.rf.toFixed(2)}
                        </text>
                      )}
                    </g>
                  );
                })}
                {config.showEluentCaption && config.eluent.trim() && (
                  <text x={geometry.plateX + geometry.plateW / 2} y={geometry.height - 14} textAnchor="middle" fontSize={10.5} fill="#111214">
                    {config.eluent}{config.showStainBadge ? ` · ${preset.captionLabel}` : ""}
                  </text>
                )}
              </svg>
            </div>
          </div>

          <div className="bs-tlc-controls-pane">
            <div className="bs-tlc-section">
              <div className="bs-tlc-section-head">
                <span className="bs-tlc-section-label">Stain &amp; Eluent</span>
                <label className="bs-tlc-check">
                  <input
                    type="checkbox"
                    checked={config.publicationMonochrome}
                    onChange={(e) => setConfig((p) => ({ ...p, publicationMonochrome: e.target.checked }))}
                  />
                  Monochrome
                </label>
              </div>
              <div className="bs-tlc-stain-grid">
                {TLC_STAIN_PRESETS.map((st) => (
                  <button
                    key={st.id}
                    type="button"
                    className={`bs-tlc-stain-btn ${config.stain === st.id ? "is-active" : ""}`}
                    onClick={() => setConfig((p) => ({ ...p, stain: st.id }))}
                    title={st.description}
                  >
                    {st.label}
                  </button>
                ))}
              </div>
              <input
                type="text"
                className="bs-tlc-input"
                value={config.eluent}
                onChange={(e) => setConfig((p) => ({ ...p, eluent: e.target.value }))}
                placeholder="20% EtOAc / Hexanes"
              />
              <div className="bs-tlc-preset-chips">
                {ELUENT_PRESETS.map((el) => (
                  <button
                    key={el}
                    type="button"
                    className="bs-tlc-chip"
                    onClick={() => setConfig((p) => ({ ...p, eluent: el }))}
                  >
                    {el}
                  </button>
                ))}
              </div>
            </div>

            <div className="bs-tlc-section">
              <div className="bs-tlc-section-head">
                <span className="bs-tlc-section-label">Lanes ({config.lanes.length})</span>
                <div style={{ display: "flex", gap: 4 }}>
                  <button type="button" className="secondary-btn" disabled={config.lanes.length <= MIN_LANES} onClick={() => setLaneCount(config.lanes.length - 1)}>−</button>
                  <button type="button" className="secondary-btn" disabled={config.lanes.length >= MAX_LANES} onClick={() => setLaneCount(config.lanes.length + 1)}>+</button>
                </div>
              </div>
              <div className="bs-tlc-lane-inputs">
                {config.lanes.map((lane, i) => (
                  <input
                    key={lane.id}
                    type="text"
                    className="bs-tlc-lane-input"
                    value={lane.label}
                    onChange={(e) =>
                      setConfig((p) => ({
                        ...p,
                        lanes: p.lanes.map((l, idx) => (idx === i ? { ...l, label: e.target.value } : l)),
                      }))
                    }
                  />
                ))}
              </div>
            </div>

            {selectedSpot && (
              <div className="bs-tlc-section">
                <div className="bs-tlc-section-head">
                  <span className="bs-tlc-section-label">Selected Spot (Rf {selectedSpot.rf.toFixed(2)})</span>
                  <button type="button" className="secondary-btn danger" onClick={() => deleteSpot(selectedSpot.id)}>
                    Delete
                  </button>
                </div>
                <div className="bs-tlc-spot-grid">
                  <label>
                    Rf
                    <input
                      type="range"
                      min={0}
                      max={1}
                      step={0.01}
                      value={selectedSpot.rf}
                      onChange={(e) => updateSpot(selectedSpot.id, { rf: Number(e.target.value) })}
                    />
                  </label>
                  <label>
                    Size
                    <input
                      type="range"
                      min={4}
                      max={22}
                      step={1}
                      value={selectedSpot.diameter}
                      onChange={(e) => updateSpot(selectedSpot.id, { diameter: Number(e.target.value) })}
                    />
                  </label>
                  <label>
                    Intensity
                    <input
                      type="range"
                      min={0.15}
                      max={1}
                      step={0.05}
                      value={selectedSpot.intensity}
                      onChange={(e) => updateSpot(selectedSpot.id, { intensity: Number(e.target.value) })}
                    />
                  </label>
                  <label>
                    Label
                    <input
                      type="text"
                      className="bs-tlc-input"
                      value={selectedSpot.label ?? ""}
                      onChange={(e) => updateSpot(selectedSpot.id, { label: e.target.value || undefined })}
                      placeholder="SM / Prod"
                    />
                  </label>
                </div>
                <div className="bs-tlc-swatches">
                  {SPOT_COLOR_SWATCHES.map((sw) => (
                    <button
                      key={sw.name}
                      type="button"
                      className={`bs-tlc-swatch ${(selectedSpot.color ?? "") === sw.hex ? "is-active" : ""}`}
                      style={{ background: sw.hex || preset.defaultSpotColor }}
                      title={sw.name}
                      onClick={() => updateSpot(selectedSpot.id, { color: sw.hex || undefined })}
                    />
                  ))}
                </div>
              </div>
            )}
          </div>
        </div>

        <footer className="bs-tlc-footer">
          <span className="bs-tlc-status">{statusMessage ?? `${config.spots.length} spot(s) · Rust SVG ready`}</span>
          <div className="bs-tlc-footer-actions">
            <button type="button" className="secondary-btn" disabled={busyAction !== null} onClick={onClose}>
              Cancel
            </button>
            <button type="button" className="secondary-btn" disabled={busyAction !== null} onClick={() => void handleExportSvg()}>
              {busyAction === "export" ? "Exporting..." : "Export SVG"}
            </button>
            {onInsertOntoCanvas && (
              <button type="button" className="primary-btn" disabled={busyAction !== null} onClick={() => void handleInsertOntoCanvas()}>
                {busyAction === "insert" ? "Inserting..." : "Insert on Canvas"}
              </button>
            )}
          </div>
        </footer>
      </div>
    </div>
  );
};
