/**
 * 120Hz macOS & Cross-Platform Trackpad Normalizer.
 *
 * Registers `{ passive: false }` wheel listeners to eliminate WebView rubber-band bounce
 * and browser page zoom while cleanly separating pinch magnification from 2-finger scrolling:
 * - Pinch (`e.ctrlKey`): cursor-anchored exponential zoom (`Draw` 2D zoom / `Spectra` ppm X-zoom).
 * - Two-finger scroll:
 *   - `Draw`: smooth 2D pan (`Alt + wheel` zooms for external mouse users).
 *   - `Spectra` (1D): horizontal scroll pans ppm window; vertical scroll applies damped
 *     logarithmic Y-scale (zero accidental ppm jumps!).
 */

export interface DrawWheelHandlers {
  readonly onPan: (dxPx: number, dyPx: number) => void;
  readonly onZoom: (factor: number, clientX: number, clientY: number) => void;
}

export interface SpectraWheelHandlers {
  readonly onPanPpmFraction: (deltaFraction: number) => void;
  readonly onZoomX: (factor: number, clientX: number) => void;
  readonly onScaleY: (factor: number) => void;
}

export function attachDrawTrackpadNormalizer(
  element: HTMLElement,
  handlers: DrawWheelHandlers,
): () => void {
  const onWheel = (e: WheelEvent): void => {
    e.preventDefault();
    const scaleUnit = e.deltaMode === 1 ? 18 : 1;
    const dx = e.deltaX * scaleUnit;
    const dy = e.deltaY * scaleUnit;

    if (e.ctrlKey || e.altKey) {
      const sensitivity = e.ctrlKey ? 0.01 : 0.0025;
      const factor = Math.exp(-dy * sensitivity);
      handlers.onZoom(factor, e.clientX, e.clientY);
      return;
    }

    handlers.onPan(-dx, -dy);
  };

  element.addEventListener("wheel", onWheel, { passive: false });
  return () => element.removeEventListener("wheel", onWheel);
}

export function attachSpectraTrackpadNormalizer(
  element: HTMLElement,
  handlers: SpectraWheelHandlers,
): () => void {
  const onWheel = (e: WheelEvent): void => {
    e.preventDefault();
    const scaleUnit = e.deltaMode === 1 ? 18 : 1;
    const dx = e.deltaX * scaleUnit;
    const dy = e.deltaY * scaleUnit;

    // Trackpad pinch (ctrlKey) or Alt+wheel -> cursor-anchored ppm X-axis zoom
    if (e.ctrlKey || e.altKey) {
      const sensitivity = e.ctrlKey ? 0.012 : 0.003;
      const factor = Math.exp(-dy * sensitivity);
      handlers.onZoomX(factor, e.clientX);
      return;
    }

    // Separate horizontal ppm pan from vertical logarithmic Y-scale cleanly
    const width = Math.max(200, element.clientWidth);
    if (Math.abs(dx) > 0.25) {
      handlers.onPanPpmFraction(dx / width);
    }
    if (Math.abs(dy) > 0.25 && Math.abs(dy) >= Math.abs(dx) * 0.45) {
      // Logarithmic vertical Y-scale damping (scroll up increases peak height)
      const yFactor = Math.exp(-dy * 0.0032);
      handlers.onScaleY(yFactor);
    }
  };

  element.addEventListener("wheel", onWheel, { passive: false });
  return () => element.removeEventListener("wheel", onWheel);
}
