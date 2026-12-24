import React from "react";
import ReactDOM from "react-dom/client";
import "./styles/tokens.css";
import "./styles/app.css";
import { App } from "./App";
import { applyThemeToDocument, readThemePreference, resolveTheme } from "./theme";

interface ErrorBoundaryState {
  readonly hasError: boolean;
  readonly message: string;
}

class AppErrorBoundary extends React.Component<
  { readonly children: React.ReactNode },
  ErrorBoundaryState
> {
  constructor(props: { readonly children: React.ReactNode }) {
    super(props);
    this.state = { hasError: false, message: "" };
  }

  static getDerivedStateFromError(error: unknown): ErrorBoundaryState {
    const message =
      error instanceof Error
        ? error.message || "An unexpected rendering error occurred."
        : String(error || "An unexpected rendering error occurred.");
    return { hasError: true, message };
  }

  componentDidCatch(error: unknown, info: React.ErrorInfo): void {
    console.error("[BondSmith ErrorBoundary]", error, info.componentStack);
  }

  render(): React.ReactNode {
    if (!this.state.hasError) {
      return this.props.children;
    }
    return (
      <div
        role="alert"
        style={{
          minHeight: "100vh",
          display: "flex",
          alignItems: "center",
          justifyContent: "center",
          padding: "24px",
          background: "var(--bg-canvas, #ffffff)",
          color: "var(--ink-primary, #111214)",
          fontFamily: "var(--font-ui, Inter, system-ui, sans-serif)",
        }}
      >
        <div
          style={{
            width: "min(440px, 100%)",
            padding: "22px 24px",
            borderRadius: "12px",
            background: "var(--bg-elevated, #ffffff)",
            border: "1px solid var(--border-strong, #cfccc3)",
            boxShadow: "0 14px 36px rgba(0, 0, 0, 0.14)",
            display: "flex",
            flexDirection: "column",
            gap: "12px",
          }}
        >
          <strong style={{ fontSize: "15px", fontWeight: 650 }}>
            BondSmith encountered an unexpected UI error
          </strong>
          <p
            style={{
              margin: 0,
              fontSize: "12.5px",
              lineHeight: 1.5,
              color: "var(--ink-secondary, #45474d)",
              wordBreak: "break-word",
            }}
          >
            {this.state.message}
          </p>
          <div style={{ display: "flex", justifyContent: "flex-end", marginTop: "4px" }}>
            <button
              type="button"
              onClick={() => window.location.reload()}
              style={{
                border: "1px solid var(--accent, #c81e32)",
                background: "var(--accent, #c81e32)",
                color: "var(--ink-on-accent, #ffffff)",
                borderRadius: "7px",
                padding: "7px 14px",
                fontSize: "12.5px",
                fontWeight: 600,
                cursor: "pointer",
              }}
            >
              Reload UI
            </button>
          </div>
        </div>
      </div>
    );
  }
}

// Paint the right appearance before the first React frame (no light flash in Dark Mode).
applyThemeToDocument(resolveTheme(readThemePreference()));

const rootEl = document.getElementById("root");
if (rootEl) {
  ReactDOM.createRoot(rootEl).render(
    <React.StrictMode>
      <AppErrorBoundary>
        <App />
      </AppErrorBoundary>
    </React.StrictMode>,
  );
}
