import React from "react";

export type ToastKind = "ok" | "error" | "info";

export interface ToastItem {
  readonly id: number;
  readonly kind: ToastKind;
  readonly text: string;
}

/** Transient top-right notifications below TitleBar (auto-dismissed by the App timer). */
export const Toasts: React.FC<{
  readonly toasts: readonly ToastItem[];
  readonly rightOffset?: number | string;
  readonly topOffset?: number | string;
}> = ({ toasts, rightOffset, topOffset }) => {
  const style: React.CSSProperties = {};
  if (rightOffset !== undefined) style.right = rightOffset;
  if (topOffset !== undefined) style.top = topOffset;
  return (
    <div
      className="toast-stack"
      role="status"
      aria-live="polite"
      style={Object.keys(style).length > 0 ? style : undefined}
    >
      {toasts.map((t) => (
        <div key={t.id} className={`toast toast-${t.kind}`}>
          <span className="toast-dot" />
          <span className="toast-text">{t.text}</span>
        </div>
      ))}
    </div>
  );
};
