import React, { useCallback, useEffect, useRef } from "react";
import { appOpenGuideBook, GUIDE_BOOK_URL, isWasmRuntime } from "../ipc/client";
import type { ResolvedTheme } from "../theme";

export interface GuideBookModalProps {
  readonly open: boolean;
  readonly theme: ResolvedTheme;
  readonly onClose: () => void;
  readonly onToast?: (kind: "ok" | "info" | "error", text: string) => void;
}

const GUIDE_THEME_STORAGE_KEY = "bondsmith:guide-theme";

/** Offline BondSmith Guide Book viewer embedding the local guide bundle. */
export const GuideBookModal: React.FC<GuideBookModalProps> = ({ open, theme, onClose, onToast }) => {
  const guideSrc = isWasmRuntime() ? "../guide/index.html" : "./guide/index.html";
  const iframeRef = useRef<HTMLIFrameElement | null>(null);
  const iframeKeyCleanupRef = useRef<(() => void) | null>(null);
  const onCloseRef = useRef(onClose);
  onCloseRef.current = onClose;

  const syncIframeTheme = useCallback((nextTheme: ResolvedTheme) => {
    try {
      window.localStorage.setItem(GUIDE_THEME_STORAGE_KEY, nextTheme);
    } catch {
      // Ignore storage restrictions
    }
    const iframe = iframeRef.current;
    if (!iframe) return;
    try {
      const doc = iframe.contentDocument;
      if (!doc) return;
      doc.documentElement.setAttribute("data-theme", nextTheme);
      const btn = doc.getElementById("theme-toggle");
      if (btn) {
        btn.textContent = nextTheme === "dark" ? "Light Paper" : "Obsidian Dark";
        btn.setAttribute("aria-pressed", nextTheme === "dark" ? "true" : "false");
      }
    } catch {
      // Non-fatal if cross-origin
    }
  }, []);

  const attachIframeEscapeListener = useCallback(() => {
    iframeKeyCleanupRef.current?.();
    iframeKeyCleanupRef.current = null;
    const win = iframeRef.current?.contentWindow;
    if (!win) return;
    try {
      const onIframeKey = (e: KeyboardEvent): void => {
        if (e.key === "Escape") {
          e.preventDefault();
          e.stopPropagation();
          onCloseRef.current();
        }
      };
      win.addEventListener("keydown", onIframeKey, true);
      iframeKeyCleanupRef.current = () => {
        try {
          win.removeEventListener("keydown", onIframeKey, true);
        } catch {
          // Ignore detached iframe
        }
      };
    } catch {
      // Fallback handled by postMessage listener below
    }
  }, []);

  useEffect(() => {
    if (!open) {
      iframeKeyCleanupRef.current?.();
      iframeKeyCleanupRef.current = null;
      return;
    }
    syncIframeTheme(theme);
  }, [open, theme, syncIframeTheme]);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    const onMessage = (e: MessageEvent): void => {
      if (e.origin !== window.location.origin) return;
      if (e.data && typeof e.data === "object" && (e.data as { type?: string }).type === "bondsmith:guide-escape") {
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    window.addEventListener("message", onMessage);
    return () => {
      window.removeEventListener("keydown", onKey, true);
      window.removeEventListener("message", onMessage);
      iframeKeyCleanupRef.current?.();
      iframeKeyCleanupRef.current = null;
    };
  }, [open, onClose]);

  const handleOpenInBrowser = async (): Promise<void> => {
    const opened = await appOpenGuideBook();
    if (!opened) {
      onToast?.("info", `Online Guide Book link copied (${GUIDE_BOOK_URL}) · offline copy is ready here`);
    }
  };

  if (!open) return null;

  return (
    <div className="palette-backdrop guide-backdrop" onClick={onClose}>
      <div
        className="guide-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="BondSmith Guide Book"
        onClick={(e) => e.stopPropagation()}
      >
        <header className="guide-head">
          <div className="guide-head-left">
            <span className="brand-dot" />
            <strong>BondSmith Guide Book</strong>
            <span className="muted">Offline Reference · 0 network requests</span>
          </div>
          <div className="guide-head-actions">
            <button
              type="button"
              className="secondary-btn"
              title={GUIDE_BOOK_URL}
              onClick={() => void handleOpenInBrowser()}
            >
              Open in Browser
            </button>
            <button
              type="button"
              className="chrome-icon-btn"
              onClick={onClose}
              aria-label="Close Guide Book"
              title="Close (Esc)"
            >
              ×
            </button>
          </div>
        </header>
        <iframe
          ref={iframeRef}
          className="guide-iframe"
          style={{ background: theme === "dark" ? "#0d1017" : "#ffffff" }}
          src={guideSrc}
          title="BondSmith Offline Guide Book"
          onLoad={() => {
            syncIframeTheme(theme);
            attachIframeEscapeListener();
          }}
        />
      </div>
    </div>
  );
};
