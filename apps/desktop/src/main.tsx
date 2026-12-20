import React from "react";
import ReactDOM from "react-dom/client";
import "./styles/tokens.css";
import "./styles/app.css";
import { App } from "./App";
import { applyThemeToDocument, readThemePreference, resolveTheme } from "./theme";

// Paint the right appearance before the first React frame (no light flash in Dark Mode).
applyThemeToDocument(resolveTheme(readThemePreference()));

const rootEl = document.getElementById("root");
if (rootEl) {
  ReactDOM.createRoot(rootEl).render(
    <React.StrictMode>
      <App />
    </React.StrictMode>,
  );
}
