import React from "react";

export type ToastKind = "ok" | "error" | "info";

export interface ToastItem {
  readonly id: number;
  readonly kind: ToastKind;
  readonly text: string;
}

/** Transient, click-through notifications (auto-dismissed by the App timer; never block the canvas). */
export const Toasts: React.FC<{
  readonly toasts: readonly ToastItem[];
  readonly rightOffset?: number | string;
}> = ({ toasts, rightOffset }) => (
  <div
    className="toast-stack"
    role="status"
    aria-live="polite"
    style={rightOffset !== undefined ? { right: rightOffset } : undefined}
  >
    {toasts.map((t) => (
      <div key={t.id} className={`toast toast-${t.kind}`}>
        <span className="toast-dot" />
        <span className="toast-text">{t.text}</span>
      </div>
    ))}
  </div>
);
