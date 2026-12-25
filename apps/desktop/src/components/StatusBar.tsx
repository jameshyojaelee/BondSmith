import React, { useCallback, useEffect, useRef, useState } from "react";
import type {
  RuntimeStatus,
  SpectroscopyCliResult,
  StructureWarningDto,
} from "../ipc/client";
import { useEphemeralSnapshot } from "../state/ephemeral";
import type { AppMode } from "./TitleBar";

export interface StatusBarProps {
  readonly mode: AppMode;
  readonly statusMessage: string;
  readonly runtimeStatus: RuntimeStatus | null;
  readonly printPreviewLock: boolean;
  readonly hoverKeysEnabled?: boolean;
  readonly onToggleHoverKeys?: () => void;
  readonly warnings?: readonly StructureWarningDto[];
  readonly showWarnings?: boolean;
  readonly onToggleWarnings?: () => void;
  readonly onFocusStructureCheck?: () => void;
  readonly onExecSpectroscopyCli?: (
    commandLine: string,
  ) => Promise<SpectroscopyCliResult | void> | SpectroscopyCliResult | void;
  readonly cliHistory?: readonly string[];
}

const CLI_STYLES = `
.status-cli-form {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  height: 20px;
  padding: 0 6px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  max-width: 310px;
  min-width: 170px;
  transition: border-color 110ms ease, box-shadow 110ms ease;
}
.status-cli-form:focus-within {
  border-color: var(--accent);
  box-shadow: 0 0 0 1px var(--accent-tint);
}
.status-cli-prefix {
  font-family: var(--font-mono);
  font-size: 10.5px;
  font-weight: 700;
  color: var(--accent);
  user-select: none;
}
.status-cli-input {
  width: 100%;
  min-width: 110px;
  border: none;
  outline: none;
  background: transparent;
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 10.5px;
  padding: 0;
  user-select: text;
}
.status-cli-input::placeholder {
  color: var(--ink-muted);
}
.status-cli-feedback {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 1px 6px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  max-width: 240px;
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
}
.status-cli-feedback.is-ok {
  border-color: color-mix(in srgb, var(--ok) 45%, var(--border-subtle));
  color: var(--ok);
}
.status-cli-feedback.is-err {
  border-color: color-mix(in srgb, var(--danger) 45%, var(--border-subtle));
  color: var(--danger);
}
`;

function isEditableElement(target: EventTarget | null): boolean {
  if (!(target instanceof HTMLElement)) return false;
  const tag = target.tagName;
  if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") return true;
  return target.isContentEditable;
}

export const StatusBar: React.FC<StatusBarProps> = React.memo(({
  mode,
  statusMessage,
  runtimeStatus,
  printPreviewLock,
  hoverKeysEnabled = true,
  onToggleHoverKeys,
  warnings = [],
  showWarnings = true,
  onToggleWarnings,
  onFocusStructureCheck,
  onExecSpectroscopyCli,
  cliHistory = [],
}) => {
  const { hoveredHit, cursorWorldPt, hoverLabel, hoverWarningSeverity, cursorPpm, telemetry, rustIpcMs } =
    useEphemeralSnapshot();
  const [showDevTelemetry, setShowDevTelemetry] = useState<boolean>(false);
  const [cliText, setCliText] = useState<string>("");
  const [cliBusy, setCliBusy] = useState<boolean>(false);
  const [historyCursor, setHistoryCursor] = useState<number>(-1);
  const [cliFeedback, setCliFeedback] = useState<{ readonly ok: boolean; readonly text: string } | null>(null);
  const cliInputRef = useRef<HTMLInputElement | null>(null);
  const feedbackTimerRef = useRef<number | null>(null);

  const showCliPrompt = Boolean(onExecSpectroscopyCli);

  const flashFeedback = useCallback((ok: boolean, text: string) => {
    setCliFeedback({ ok, text });
    if (feedbackTimerRef.current !== null) {
      window.clearTimeout(feedbackTimerRef.current);
    }
    feedbackTimerRef.current = window.setTimeout(() => {
      setCliFeedback(null);
      feedbackTimerRef.current = null;
    }, 4500);
  }, []);

  useEffect(() => {
    return () => {
      if (feedbackTimerRef.current !== null) {
        window.clearTimeout(feedbackTimerRef.current);
      }
    };
  }, []);

  // Keyboard shortcut: press `/` or `:` outside text inputs to focus the spectroscopy CLI prompt.
  useEffect(() => {
    if (!showCliPrompt) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.metaKey || e.ctrlKey || e.altKey) return;
      if (isEditableElement(e.target)) return;
      if (document.querySelector('[role="dialog"]')) return;
      if (e.key === "/" || e.key === ":") {
        // In draw mode, only grab `:` so `/` never interferes with drawing hotkeys.
        if (mode === "draw" && e.key === "/") return;
        e.preventDefault();
        cliInputRef.current?.focus();
        cliInputRef.current?.select();
      }
    };
    const onFocusCliEvent = (): void => {
      cliInputRef.current?.focus();
      cliInputRef.current?.select();
    };
    window.addEventListener("keydown", onKeyDown);
    window.addEventListener("bondsmith:focus-cli", onFocusCliEvent);
    return () => {
      window.removeEventListener("keydown", onKeyDown);
      window.removeEventListener("bondsmith:focus-cli", onFocusCliEvent);
    };
  }, [mode, showCliPrompt]);

  const handleSubmitCli = useCallback(
    async (e: React.FormEvent) => {
      e.preventDefault();
      if (!onExecSpectroscopyCli || cliBusy) return;
      const trimmed = cliText.trim().replace(/^[:/]\s*/, "");
      if (!trimmed) {
        cliInputRef.current?.blur();
        return;
      }
      setCliBusy(true);
      try {
        const res = await onExecSpectroscopyCli(trimmed);
        if (res) {
          flashFeedback(res.ok, res.summary);
        } else {
          flashFeedback(true, `Ran: ${trimmed}`);
        }
        setCliText("");
        setHistoryCursor(-1);
        cliInputRef.current?.blur();
      } catch (err) {
        flashFeedback(false, err instanceof Error ? err.message : String(err));
      } finally {
        setCliBusy(false);
      }
    },
    [cliBusy, cliText, flashFeedback, onExecSpectroscopyCli],
  );

  const handleCliKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLInputElement>) => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        setCliText("");
        setHistoryCursor(-1);
        cliInputRef.current?.blur();
        return;
      }
      if (e.key === "ArrowUp" && cliHistory.length > 0) {
        e.preventDefault();
        const nextIdx =
          historyCursor < 0 ? cliHistory.length - 1 : Math.max(0, historyCursor - 1);
        setHistoryCursor(nextIdx);
        setCliText(cliHistory[nextIdx] ?? "");
        return;
      }
      if (e.key === "ArrowDown" && cliHistory.length > 0) {
        e.preventDefault();
        if (historyCursor < 0) return;
        const nextIdx = historyCursor + 1;
        if (nextIdx >= cliHistory.length) {
          setHistoryCursor(-1);
          setCliText("");
        } else {
          setHistoryCursor(nextIdx);
          setCliText(cliHistory[nextIdx] ?? "");
        }
      }
    },
    [cliHistory, historyCursor],
  );

  let errorCount = 0;
  let warningCount = 0;
  let infoCount = 0;
  for (let i = 0; i < warnings.length; i++) {
    const sev = warnings[i]!.severity;
    if (sev === "error") errorCount += 1;
    else if (sev === "warning") warningCount += 1;
    else infoCount += 1;
  }
  const hasIssues = warnings.length > 0;
  const lintPillTone = errorCount > 0 ? "is-error" : warningCount > 0 ? "is-warning" : infoCount > 0 ? "is-info" : "is-valid";
  const lintPillParts: string[] = [];
  if (errorCount > 0) lintPillParts.push(`✕ ${errorCount} error${errorCount === 1 ? "" : "s"}`);
  if (warningCount > 0) lintPillParts.push(`⚠ ${warningCount} warning${warningCount === 1 ? "" : "s"}`);
  if (infoCount > 0 && lintPillParts.length === 0) lintPillParts.push(`ℹ ${infoCount} note${infoCount === 1 ? "" : "s"}`);
  const lintPillLabel = hasIssues ? lintPillParts.join(" · ") : "✓ Valid";
  const lintPillTooltip = hasIssues
    ? `Structure Check: ${lintPillLabel} (click to view in Inspector · ⌥-click to toggle on-canvas halos)`
    : showWarnings
      ? "Structure Check: ON (click to toggle)"
      : "Structure Check: OFF (click to toggle)";

  const promotionLabel =
    runtimeStatus?.promotion_status === "unlocked_via_features"
      ? "120Hz ProMotion"
      : runtimeStatus?.promotion_status === "native_mac_os26_plus"
        ? "macOS 26 Native 120Hz"
        : runtimeStatus?.promotion_status === "mas_build_disabled"
          ? "60Hz (MAS)"
          : "Demand-Driven";

  return (
    <footer
      className="status-bar"
      aria-label="Viewport telemetry status bar"
      title="⌥-click to toggle Rust IPC & refresh telemetry"
      onClick={(e) => {
        if (e.altKey) setShowDevTelemetry((v) => !v);
      }}
    >
      <style>{CLI_STYLES}</style>
      <div className="status-left">
        <span className="status-item">{statusMessage}</span>
        {mode === "draw" && hoveredHit && hoverLabel && (
          <span
            className={`status-badge ${hoverWarningSeverity ? `is-lint-${hoverWarningSeverity}` : ""}`}
            data-hit-kind={hoveredHit.kind}
            data-hit-id={hoveredHit.id}
          >
            {hoverLabel}
          </span>
        )}
        {mode === "draw" && cursorWorldPt && (
          <span className="status-item mono muted">
            ({cursorWorldPt.x.toFixed(1)}, {cursorWorldPt.y.toFixed(1)}) pt
          </span>
        )}
        {(mode === "spectra" || mode === "assign") && cursorPpm !== null && (
          <span className="status-badge mono">δ {cursorPpm.toFixed(3)} ppm</span>
        )}
      </div>

      <div className="status-right">
        {showCliPrompt && (
          <form
            className="status-cli-form"
            onSubmit={(e) => void handleSubmitCli(e)}
            onClick={(e) => e.stopPropagation()}
            title="Spectroscopy CLI (press / or :): chain commands with ; e.g. efp; apk; abs; lb 0.3; sref; pp; int; xfb"
          >
            <span className="status-cli-prefix" aria-hidden="true">:</span>
            <input
              ref={cliInputRef}
              type="text"
              className="status-cli-input"
              aria-label="Spectroscopy CLI command prompt"
              value={cliText}
              disabled={cliBusy}
              onChange={(e) => {
                setCliText(e.target.value);
                setHistoryCursor(-1);
              }}
              onKeyDown={handleCliKeyDown}
              placeholder="efp; apk; abs; lb 0.3; sref; pp; int"
              spellCheck={false}
              autoComplete="off"
            />
          </form>
        )}
        {cliFeedback && (
          <span
            className={`status-cli-feedback ${cliFeedback.ok ? "is-ok" : "is-err"}`}
            role="status"
            aria-live="polite"
            title={cliFeedback.text}
          >
            {cliFeedback.ok ? "✓ " : "✕ "}
            {cliFeedback.text}
          </span>
        )}
        {mode === "draw" && (onToggleWarnings || onFocusStructureCheck) && (
          <button
            type="button"
            className={`status-lint-pill ${lintPillTone} ${!showWarnings ? "is-overlay-off" : ""}`}
            data-warning-count={warnings.length}
            onClick={(e) => {
              e.stopPropagation();
              if (hasIssues && !e.altKey) {
                onFocusStructureCheck?.();
              } else {
                onToggleWarnings?.();
              }
            }}
            title={lintPillTooltip}
          >
            {lintPillLabel}
          </button>
        )}
        {mode === "draw" && onToggleHoverKeys && (
          <button
            type="button"
            className={`status-toggle-btn ${hoverKeysEnabled ? "is-on" : ""}`}
            onClick={(e) => {
              e.stopPropagation();
              onToggleHoverKeys();
            }}
            title="Toggle single-key hover editing on atoms & bonds"
          >
            Hover keys: {hoverKeysEnabled ? "On" : "Off"}
          </button>
        )}
        {printPreviewLock && <span className="status-badge accent">Print Lock</span>}
        {showDevTelemetry && (
          <>
            <span className="status-item mono muted">
              Rust IPC: {rustIpcMs.toFixed(2)} ms
            </span>
            <span className="status-item muted">{promotionLabel}</span>
          </>
        )}
        <span
          className={`hz-telemetry mono ${telemetry.idle ? "is-idle" : "is-active"}`}
          title="Live demand-driven canvas redraw rate (strictly 0 Hz when idle; ⌥-click bar for IPC telemetry)"
        >
          <span className="hz-dot" />
          {telemetry.idle ? "0 Hz idle" : `${telemetry.hz} Hz`}
        </span>
      </div>
    </footer>
  );
});
