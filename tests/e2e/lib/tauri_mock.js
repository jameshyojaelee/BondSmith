// Deterministic mock Tauri v2 IPC bridge for BondSmith desktop E2E.
// Injected with Page.addScriptToEvaluateOnNewDocument BEFORE the Vite bundle runs,
// so `isTauriRuntime()` is true and the REAL compiled React + Canvas2D + rbush +
// DemandScheduler frontend exercises its Tauri code paths.
//
// Binary commands return real ArrayBuffers in the BSDS / NMR1 wire formats
// (byte layout mirrors apps/desktop/src/ipc/wire.ts). Every invoke is logged to
// window.__ipcLog; commands this mock does not know are logged to
// window.__ipcUnmocked and resolve with a generic receipt.
(() => {
  'use strict';
  if (window.__TAURI_INTERNALS__) return;

  // ---- rAF accounting (0 Hz idle proof) -----------------------------------
  const nativeRaf = window.requestAnimationFrame.bind(window);
  const raf = { requested: 0, executed: 0 };
  window.__raf = raf;
  window.__rafReset = () => {
    raf.requested = 0;
    raf.executed = 0;
  };
  window.requestAnimationFrame = (cb) => {
    raf.requested++;
    return nativeRaf((ts) => {
      raf.executed++;
      cb(ts);
    });
  };

  // ---- Wire constants (mirror src/ipc/wire.ts) -----------------------------
  const BSDS_MAGIC = 0x42534453, BSDS_VERSION = 1, BSDS_HEADER_BYTES = 48;
  const NMR1_MAGIC = 0x4e4d5231, NMR1_VERSION = 1, NMR1_HEADER_BYTES = 32;
  const NMR1_FLAG_BASELINE_APPLIED = 1, NMR1_FLAG_AUTO_PHASED = 2, NMR1_FLAG_SOLVENT_REFERENCED = 4;

  function makeCompound(id, label, blank = false) {
    return {
      id,
      label,
      smiles: blank ? '' : 'CC(=O)Oc1ccccc1C(=O)O',
      formula: blank ? '' : 'C9H8O4',
      ciaaw_mw: blank ? 0 : 180.159,
      codata_exact_mass: blank ? 0 : 180.0422587,
      inchi_key: blank ? '' : 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N',
      cleared: blank,
      mutations: [],
      extraBonds: [], // { x1, y1, x2, y2, order, stereo }
      erasedAtoms: new Set(),
      erasedBonds: new Set(),
      labels: new Map(), // atomId or 'pt:...' -> { x, y, text }
      offsetX: 0,
      offsetY: 0,
      flipX: 1,
      flipY: 1,
      undoStack: [],
      redoStack: [],
    };
  }

  function snapshotCompound(c) {
    return {
      smiles: c.smiles,
      formula: c.formula,
      ciaaw_mw: c.ciaaw_mw,
      codata_exact_mass: c.codata_exact_mass,
      inchi_key: c.inchi_key,
      cleared: c.cleared,
      mutations: [...c.mutations],
      extraBonds: c.extraBonds.map((b) => ({ ...b })),
      erasedAtoms: new Set(c.erasedAtoms),
      erasedBonds: new Set(c.erasedBonds),
      labels: new Map(Array.from(c.labels.entries()).map(([k, v]) => [k, { ...v }])),
      offsetX: c.offsetX,
      offsetY: c.offsetY,
      flipX: c.flipX,
      flipY: c.flipY,
    };
  }

  function restoreCompound(c, snap) {
    Object.assign(c, {
      smiles: snap.smiles,
      formula: snap.formula,
      ciaaw_mw: snap.ciaaw_mw,
      codata_exact_mass: snap.codata_exact_mass,
      inchi_key: snap.inchi_key,
      cleared: snap.cleared,
      mutations: [...snap.mutations],
      extraBonds: snap.extraBonds.map((b) => ({ ...b })),
      erasedAtoms: new Set(snap.erasedAtoms),
      erasedBonds: new Set(snap.erasedBonds),
      labels: new Map(Array.from(snap.labels.entries()).map(([k, v]) => [k, { ...v }])),
      offsetX: snap.offsetX,
      offsetY: snap.offsetY,
      flipX: snap.flipX,
      flipY: snap.flipY,
    });
  }

  const mock = {
    styleId: 'acs_journal_14_4pt',
    documentName: 'Untitled.chemz',
    documentPath: null,
    compounds: [makeCompound('cmpd_001', 'Acetylsalicylic Acid (1a)', false)],
    activeId: 'cmpd_001',
    nextCompoundNum: 2,
    nextDialogCancel: false,
    spectra: null,
    listeners: new Map(), // eventId -> {event, handlerId}
    nextEventId: 1,
  };
  window.__mockState = mock;
  window.__ipcLog = [];
  window.__ipcUnmocked = [];

  function activeCompound() {
    return mock.compounds.find((c) => c.id === mock.activeId) || mock.compounds[0];
  }

  function styleScale(styleId) {
    return styleId === 'slide_16_9_hd'
      ? 1.66
      : styleId === 'rsc_journal_12_2pt' || styleId === 'nature_research'
        ? 0.84
        : styleId === 'wiley_angewandte'
          ? 0.92
          : 1.0;
  }

  function compoundAtomBondCounts(c) {
    if (c.cleared && c.extraBonds.length === 0) return { atoms: 0, bonds: 0 };
    const baseAtoms = c.cleared ? 0 : Math.max(0, 13 - c.erasedAtoms.size);
    const baseBonds = c.cleared ? 0 : Math.max(0, 13 - c.erasedBonds.size);
    return {
      atoms: baseAtoms + c.extraBonds.length + (c.cleared && c.extraBonds.length > 0 ? 1 : 0),
      bonds: baseBonds + c.extraBonds.length,
    };
  }

  function compoundProps(c) {
    const { atoms } = compoundAtomBondCounts(c);
    const empty = atoms === 0;
    const exact = empty ? 0 : c.codata_exact_mass;
    return {
      compound_id: c.id,
      label: c.label,
      smiles: empty ? '' : c.smiles,
      formula: empty ? '' : c.formula,
      ciaaw_mw: empty ? 0 : c.ciaaw_mw,
      codata_exact_mass: exact,
      esi_m_plus_h: empty ? 0 : exact + 1.0072764,
      esi_m_plus_na: empty ? 0 : exact + 22.989218,
      esi_m_minus_h: empty ? 0 : exact - 1.0072764,
      inchi_key: empty ? '' : c.inchi_key,
      cip_labels: [],
      active_style_id: mock.styleId,
      rdkit_ready: true,
    };
  }

  function buildStudyState(message = '') {
    const active = activeCompound();
    return {
      document_name: mock.documentName,
      document_path: mock.documentPath,
      active_id: active.id,
      compounds: mock.compounds.map((c) => {
        const { atoms } = compoundAtomBondCounts(c);
        return {
          id: c.id,
          label: c.label,
          formula: atoms === 0 ? '' : c.formula,
          atoms,
          active: c.id === active.id,
        };
      }),
      properties: compoundProps(active),
      message,
    };
  }

  // ---- Callback registry (transformCallback) -------------------------------
  const callbacks = new Map();
  let nextCb = 1;
  function transformCallback(cb, once) {
    const id = nextCb++;
    callbacks.set(id, (payload) => {
      if (once) callbacks.delete(id);
      return cb && cb(payload);
    });
    return id;
  }

  /** Emits a Tauri event to every listener registered via plugin:event|listen. */
  window.__mockEmit = (event, payload) => {
    let n = 0;
    for (const [eventId, l] of mock.listeners) {
      if (l.event !== event) continue;
      const fn = callbacks.get(l.handlerId);
      if (fn) {
        fn({ event, id: eventId, payload });
        n++;
      }
    }
    return n;
  };

  // ---- BSDS DisplayScene encoder (exact Rust/wire.ts parity) ----------------
  function buildBsds(styleId) {
    const c = activeCompound();
    const scale = styleScale(styleId);
    const r = 14.4 * scale, lw = 0.6 * scale, fpt = 10.0 * scale;
    const dx = r * Math.cos(Math.PI / 6), dy = r * 0.5;
    // Neutral black 0x000000ff so themeInk remaps cleanly in Dark Mode (#eceef2) & Print Lock (#000000).
    const ink = 0x000000ff, oxy = 0xc62828ff;
    const tx = (p) => [p[0] * c.flipX + c.offsetX, p[1] * c.flipY + c.offsetY];

    const lines = [];
    const glyphs = [];
    const atoms = [];
    const bonds = [];

    if (!c.cleared) {
      const baseAtoms = [
        ['a_1', [0, r], null],
        ['a_2', [dx, dy], null],
        ['a_3', [dx, -dy], null],
        ['a_4', [0, -r], null],
        ['a_5', [-dx, -dy], null],
        ['a_6', [-dx, dy], null],
        ['a_7', [2 * dx, -r], null],
        ['a_8', [2 * dx, -2 * r], 'O'],
        ['a_9', [3 * dx, -dy], 'OH'],
        ['a_10', [2 * dx, r], 'O'],
        ['a_11', [2 * dx, 2 * r], null],
        ['a_12', [dx, 2 * r + dy], 'O'],
        ['a_13', [3 * dx, 2 * r + dy], null],
      ];
      const byId = new Map();
      for (const [id, rawPos, defaultLabel] of baseAtoms) {
        if (c.erasedAtoms.has(id)) continue;
        const p = tx(rawPos);
        const override = c.labels.get(id);
        const lbl = override ? override.text : defaultLabel;
        atoms.push([id, p]);
        byId.set(id, { p, label: lbl });
        if (lbl) {
          glyphs.push({
            x: p[0] - fpt * 0.38,
            y: p[1] + fpt * 0.35,
            text: lbl,
            color: lbl.includes('O') ? oxy : ink,
          });
        }
      }

      const baseBonds = [
        ['b_1', 'a_1', 'a_2', 2, 'ring'],
        ['b_2', 'a_2', 'a_3', 1, 'ring'],
        ['b_3', 'a_3', 'a_4', 2, 'ring'],
        ['b_4', 'a_4', 'a_5', 1, 'ring'],
        ['b_5', 'a_5', 'a_6', 2, 'ring'],
        ['b_6', 'a_6', 'a_1', 1, 'ring'],
        ['b_7', 'a_3', 'a_7', 1, 'sym'],
        ['b_8', 'a_7', 'a_8', 2, 'sym'],
        ['b_9', 'a_7', 'a_9', 1, 'sym'],
        ['b_10', 'a_2', 'a_10', 1, 'sym'],
        ['b_11', 'a_10', 'a_11', 1, 'sym'],
        ['b_12', 'a_11', 'a_12', 2, 'sym'],
        ['b_13', 'a_11', 'a_13', 1, 'sym'],
      ];
      const trim = fpt * 0.48;
      for (const [bid, aId, bId, order, kind] of baseBonds) {
        if (c.erasedBonds.has(bid)) continue;
        const a = byId.get(aId), b = byId.get(bId);
        if (!a || !b) continue;
        bonds.push([bid, a.p, b.p]);
        const vx = b.p[0] - a.p[0], vy = b.p[1] - a.p[1];
        const len = Math.max(1e-4, Math.hypot(vx, vy));
        const ux = vx / len, uy = vy / len;
        const ta = a.label ? trim : 0, tb = b.label ? trim : 0;
        const x1 = a.p[0] + ux * ta, y1 = a.p[1] + uy * ta;
        const x2 = b.p[0] - ux * tb, y2 = b.p[1] - uy * tb;
        if (order === 1) {
          lines.push([x1, y1, x2, y2, lw, ink, 0]);
        } else if (kind === 'ring') {
          const cx = c.offsetX, cy = c.offsetY;
          lines.push([x1, y1, x2, y2, lw, ink, 0]);
          lines.push([cx + (x1 - cx) * 0.8, cy + (y1 - cy) * 0.8, cx + (x2 - cx) * 0.8, cy + (y2 - cy) * 0.8, lw, ink, 0]);
        } else {
          const off = r * 0.09;
          lines.push([x1 - uy * off, y1 + ux * off, x2 - uy * off, y2 + ux * off, lw, ink, 0]);
          lines.push([x1 + uy * off, y1 - ux * off, x2 + uy * off, y2 - ux * off, lw, ink, 0]);
        }
      }
    }

    // Extra bonds/rings/chains added via structured DrawOp or legacy draw_apply_action
    let nextAtomId = 20;
    let nextBondId = 20;
    for (const eb of c.extraBonds) {
      const p1 = [eb.x1 + c.offsetX, eb.y1 + c.offsetY];
      const p2 = [eb.x2 + c.offsetX, eb.y2 + c.offsetY];
      lines.push([p1[0], p1[1], p2[0], p2[1], lw * (eb.stereo === 1 ? 2.2 : 1), ink, 0]);
      if (eb.order >= 2) {
        const vx = p2[0] - p1[0], vy = p2[1] - p1[1];
        const len = Math.max(1e-4, Math.hypot(vx, vy));
        const nx = (-vy / len) * r * 0.14, ny = (vx / len) * r * 0.14;
        lines.push([p1[0] + nx, p1[1] + ny, p2[0] + nx, p2[1] + ny, lw, ink, 0]);
      }
      atoms.push([`a_${nextAtomId++}`, p2]);
      bonds.push([`b_${nextBondId++}`, p1, p2]);
    }

    // Free-standing text labels placed via set_label(atom_id=null)
    for (const [k, lbl] of c.labels.entries()) {
      if (!k.startsWith('pt:')) continue;
      glyphs.push({ x: lbl.x, y: lbl.y, text: lbl.text, color: ink });
    }

    mock.lastGeom = {
      styleId,
      atoms: Object.fromEntries(atoms),
      bonds: Object.fromEntries(bonds.map(([id, p1, p2]) => [id, [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2]])),
    };

    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (const [, p] of atoms) {
      if (p[0] < minX) minX = p[0];
      if (p[1] < minY) minY = p[1];
      if (p[0] > maxX) maxX = p[0];
      if (p[1] > maxY) maxY = p[1];
    }
    if (!Number.isFinite(minX)) {
      minX = -20; minY = -20; maxX = 20; maxY = 20;
    } else {
      minX -= fpt * 1.4; minY -= fpt * 1.4; maxX += fpt * 1.8; maxY += fpt * 1.4;
    }

    const enc = new TextEncoder();
    const chunks = [];
    let strLen = 0;
    const intern = (s) => {
      const b = enc.encode(s);
      const off = strLen;
      chunks.push(b);
      strLen += b.length;
      return [off, b.length];
    };
    const glyphSpans = glyphs.map((g) => intern(g.text));
    const hits = [];
    for (const [id, p] of atoms) {
      const pad = Math.max(3.6, r * 0.28);
      hits.push({ kind: 0, span: intern(id), minX: p[0] - pad, minY: p[1] - pad, maxX: p[0] + pad, maxY: p[1] + pad, ax: p[0], ay: p[1], auxX: 0, auxY: 0 });
    }
    for (const [id, p1, p2] of bonds) {
      // Exact Rust compile_scene convention: anchor = midpoint, aux = absolute END point.
      hits.push({
        kind: 1, span: intern(id),
        minX: Math.min(p1[0], p2[0]) - 2.6, minY: Math.min(p1[1], p2[1]) - 2.6,
        maxX: Math.max(p1[0], p2[0]) + 2.6, maxY: Math.max(p1[1], p2[1]) + 2.6,
        ax: 0.5 * (p1[0] + p2[0]), ay: 0.5 * (p1[1] + p2[1]), auxX: p2[0], auxY: p2[1],
      });
    }
    const pad4 = (n) => (n + 3) & ~3;
    const total = BSDS_HEADER_BYTES + lines.length * 28 + glyphs.length * 32 + hits.length * 44 + pad4(strLen);
    const buf = new ArrayBuffer(total);
    const v = new DataView(buf);
    v.setUint32(0, BSDS_MAGIC, true);
    v.setUint32(4, BSDS_VERSION, true);
    v.setUint32(8, lines.length, true);
    v.setUint32(12, 0, true);
    v.setUint32(16, glyphs.length, true);
    v.setUint32(20, hits.length, true);
    v.setUint32(24, strLen, true);
    v.setUint32(28, 0, true);
    v.setFloat32(32, minX, true);
    v.setFloat32(36, minY, true);
    v.setFloat32(40, maxX, true);
    v.setFloat32(44, maxY, true);
    let off = BSDS_HEADER_BYTES;
    for (const l of lines) {
      for (let k = 0; k < 5; k++) v.setFloat32(off + k * 4, l[k], true);
      v.setUint32(off + 20, l[5], true);
      v.setUint32(off + 24, l[6], true);
      off += 28;
    }
    glyphs.forEach((g, i) => {
      v.setFloat32(off, g.x, true);
      v.setFloat32(off + 4, g.y, true);
      v.setFloat32(off + 8, fpt, true);
      v.setUint32(off + 12, g.color, true);
      v.setUint32(off + 16, styleId === 'slide_16_9_hd' ? 3 | (1 << 4) : 0, true);
      v.setUint32(off + 20, glyphSpans[i][0], true);
      v.setUint32(off + 24, glyphSpans[i][1], true);
      v.setFloat32(off + 28, g.text.length * fpt * 0.74, true);
      off += 32;
    });
    for (const h of hits) {
      v.setUint32(off, h.kind, true);
      v.setUint32(off + 4, h.span[0], true);
      v.setUint32(off + 8, h.span[1], true);
      [h.minX, h.minY, h.maxX, h.maxY, h.ax, h.ay, h.auxX, h.auxY].forEach((x, k) => v.setFloat32(off + 12 + k * 4, x, true));
      off += 44;
    }
    const out = new Uint8Array(buf, off, strLen);
    let pos = 0;
    for (const ch of chunks) {
      out.set(ch, pos);
      pos += ch.length;
    }
    return buf;
  }

  function ringBonds(cx, cy, ring, r) {
    const n = ring === 'cyclopropane' ? 3 : ring === 'cyclobutane' ? 4 : ring === 'cyclopentane' || ring === 'cyclopentadiene' ? 5 : ring === 'cycloheptane' ? 7 : ring === 'cyclooctane' ? 8 : 6;
    const rad = r / (2 * Math.sin(Math.PI / n));
    const pts = [];
    for (let i = 0; i < n; i++) {
      const a = -Math.PI / 2 + (i * 2 * Math.PI) / n;
      pts.push([cx + rad * Math.cos(a), cy + rad * Math.sin(a)]);
    }
    const out = [];
    for (let i = 0; i < n; i++) {
      const p1 = pts[i], p2 = pts[(i + 1) % n];
      const order = ring === 'benzene' && i % 2 === 0 ? 2 : ring === 'cyclopentadiene' && (i === 0 || i === 2) ? 2 : 1;
      out.push({ x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], order, stereo: 0 });
    }
    return out;
  }

  function applyStructuredEdit(c, op, mutate) {
    const r = 14.4 * styleScale(mock.styleId);
    const kind = op?.op || 'unknown';
    const atomPos = (id) => (mock.lastGeom && mock.lastGeom.atoms && mock.lastGeom.atoms[id]) || [0, 0];
    const bondPos = (id) => (mock.lastGeom && mock.lastGeom.bonds && mock.lastGeom.bonds[id]) || [0, 0];

    const added = [];
    const removed = [];
    const newAtoms = [];
    const removedAtoms = [];
    let message = `Applied ${kind}`;

    if (mutate) {
      c.undoStack.push(snapshotCompound(c));
      c.redoStack = [];
    }

    if (kind === 'clear_canvas') {
      message = 'Cleared canvas';
      if (mutate) {
        c.cleared = true;
        c.extraBonds = [];
        c.erasedAtoms.clear();
        c.erasedBonds.clear();
        c.labels.clear();
        c.smiles = '';
        c.formula = '';
      }
    } else if (kind === 'stamp_ring') {
      const segs = ringBonds(op.x ?? 0, op.y ?? 0, op.ring || 'benzene', r);
      added.push(...segs);
      for (const s of segs) newAtoms.push([s.x2, s.y2]);
      message = `Stamped ${op.ring || 'benzene'}`;
      if (mutate) {
        c.extraBonds.push(...segs);
        if (!c.formula) { c.formula = 'C6H6'; c.smiles = 'c1ccccc1'; c.ciaaw_mw = 78.114; c.codata_exact_mass = 78.04695; c.inchi_key = 'UHOVQNZJYSORNB-UHFFFAOYSA-N'; }
      }
    } else if (kind === 'ring_on_atom' || kind === 'fuse_ring') {
      const base = kind === 'ring_on_atom' ? atomPos(op.atom_id) : bondPos(op.bond_id);
      const segs = ringBonds(base[0] + r * 1.2, base[1], op.ring || 'benzene', r);
      added.push(...segs);
      for (const s of segs) newAtoms.push([s.x2, s.y2]);
      message = `${kind === 'fuse_ring' ? 'Fused' : 'Attached'} ${op.ring || 'benzene'}`;
      if (mutate) c.extraBonds.push(...segs);
    } else if (kind === 'bond_from_atom' || kind === 'bond_at_point') {
      const p1 = kind === 'bond_from_atom' ? atomPos(op.atom_id) : [op.x ?? 0, op.y ?? 0];
      const deg = typeof op.angle_deg === 'number' ? op.angle_deg : -30;
      const rad = (deg * Math.PI) / 180;
      const p2 = op.to_atom_id ? atomPos(op.to_atom_id) : [p1[0] + r * Math.cos(rad), p1[1] + r * Math.sin(rad)];
      const order = op.preset === 'double' ? 2 : op.preset === 'triple' ? 3 : 1;
      const stereo = op.preset === 'solid_wedge' ? 1 : op.preset === 'hashed_wedge' ? 2 : 0;
      const seg = { x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], order, stereo };
      added.push(seg);
      newAtoms.push(p2);
      message = `Added ${op.preset || 'single'} bond`;
      if (mutate) {
        c.extraBonds.push(seg);
        if (!c.formula) { c.formula = 'C2H6'; c.smiles = 'CC'; c.ciaaw_mw = 30.07; c.codata_exact_mass = 30.04695; c.inchi_key = 'OTMSDBZUPAUEDD-UHFFFAOYSA-N'; }
      }
    } else if (kind === 'bond_click') {
      const mid = bondPos(op.bond_id);
      added.push({ x1: mid[0] - r * 0.4, y1: mid[1], x2: mid[0] + r * 0.4, y2: mid[1], order: 2, stereo: op.preset === 'solid_wedge' ? 1 : op.preset === 'hashed_wedge' ? 2 : 0 });
      message = `Updated ${op.bond_id} (${op.preset || 'single'})`;
      if (mutate) {
        c.extraBonds.push({ x1: mid[0] - r * 0.3, y1: mid[1] - 1.5, x2: mid[0] + r * 0.3, y2: mid[1] - 1.5, order: 1, stereo: op.preset === 'solid_wedge' ? 1 : 0 });
      }
    } else if (kind === 'chain') {
      let cur = op.from_atom_id ? atomPos(op.from_atom_id) : [op.x ?? 0, op.y ?? 0];
      const baseDeg = typeof op.angle_deg === 'number' ? op.angle_deg : 0;
      const count = Math.max(1, Math.min(24, op.bonds || 3));
      for (let i = 0; i < count; i++) {
        const deg = baseDeg + (i % 2 === 0 ? -30 : 30);
        const rad = (deg * Math.PI) / 180;
        const next = [cur[0] + r * Math.cos(rad), cur[1] + r * Math.sin(rad)];
        added.push({ x1: cur[0], y1: cur[1], x2: next[0], y2: next[1], order: 1, stereo: 0 });
        newAtoms.push(next);
        cur = next;
      }
      message = `Added ${count}-bond chain`;
      if (mutate) {
        c.extraBonds.push(...added);
        if (!c.formula) { c.formula = `C${count + 1}H${2 * (count + 1) + 2}`; c.smiles = 'C'.repeat(count + 1); }
      }
    } else if (kind === 'erase_atom') {
      const p = atomPos(op.atom_id);
      removedAtoms.push(p);
      message = `Erased ${op.atom_id}`;
      if (mutate && op.atom_id) c.erasedAtoms.add(op.atom_id);
    } else if (kind === 'erase_bond') {
      const p = bondPos(op.bond_id);
      removed.push({ x1: p[0] - 4, y1: p[1], x2: p[0] + 4, y2: p[1], order: 1, stereo: 0 });
      message = `Erased ${op.bond_id}`;
      if (mutate && op.bond_id) c.erasedBonds.add(op.bond_id);
    } else if (kind === 'delete_selection') {
      message = `Deleted ${(op.atom_ids || []).length} atoms`;
      if (mutate) {
        for (const id of op.atom_ids || []) c.erasedAtoms.add(id);
        for (const id of op.bond_ids || []) c.erasedBonds.add(id);
      }
    } else if (kind === 'move_atoms') {
      message = `Moved ${(op.atom_ids || []).length} atoms`;
      if (mutate) {
        c.offsetX += op.dx || 0;
        c.offsetY += op.dy || 0;
      }
    } else if (kind === 'set_label') {
      const key = op.atom_id || `pt:${Math.round(op.x ?? 0)}:${Math.round(op.y ?? 0)}`;
      const pos = op.atom_id ? atomPos(op.atom_id) : [op.x ?? 0, op.y ?? 0];
      message = `Set label "${op.text}"`;
      if (mutate) c.labels.set(key, { x: pos[0], y: pos[1], text: String(op.text || 'R') });
    } else if (kind === 'flip') {
      message = op.horizontal ? 'Flipped horizontally' : 'Flipped vertically';
      if (mutate) {
        if (op.horizontal) c.flipX *= -1;
        else c.flipY *= -1;
      }
    }

    if (mutate) {
      c.mutations.push(kind);
    }
    return { added, removed, new_atoms: newAtoms, removed_atoms: removedAtoms, message };
  }

  // ---- NMR1 min-max envelope encoder (port of buildPreviewNmr1Buffer) ------
  function buildNmr1(req) {
    const numBins = Math.max(128, Math.min(4096, Math.round(req.num_bins)));
    const buf = new ArrayBuffer(NMR1_HEADER_BYTES + numBins * 8);
    const v = new DataView(buf);
    const out = new Float32Array(buf, NMR1_HEADER_BYTES, numBins * 2);
    const refShift = req.solvent_ref_ppm - 7.26;
    const peaks = [[11.35, 0.22, 0.065], [8.11, 0.42, 0.008], [8.09, 0.42, 0.008], [7.63, 0.24, 0.008], [7.61, 0.46, 0.008],
      [7.59, 0.24, 0.008], [7.36, 0.25, 0.008], [7.34, 0.48, 0.008], [7.32, 0.25, 0.008], [7.26, 0.58, 0.004],
      [7.14, 0.41, 0.008], [7.12, 0.41, 0.008], [2.35, 1.0, 0.006], [1.56, 0.16, 0.015]];
    const span = Math.max(1e-4, req.ppm_left - req.ppm_right);
    const ph0 = (req.ph0_deg * Math.PI) / 180, ph1 = (req.ph1_deg * Math.PI) / 180;
    const baseScale = req.arpls_enabled ? 0.008 * Math.min(1, Math.abs(req.arpls_log10_lambda - 6.0) * 0.25) : 1.0;
    let yMin = Infinity, yMax = -Infinity;
    for (let b = 0; b < numBins; b++) {
      let bMin = Infinity, bMax = -Infinity;
      for (let s = 0; s < 4; s++) {
        const ppm = req.ppm_left - ((b + (s + 0.5) / 4) / numBins) * span;
        const th = ph0 + ph1 * ((ppm - req.pivot_ppm) / 12.5);
        const ct = Math.cos(th), st = Math.sin(th);
        let re = 0, im = 0;
        for (const [p0, amp, g] of peaks) {
          const d = ppm - (p0 + refShift), g2 = g * g, den = d * d + g2;
          re += amp * (g2 / den);
          im += amp * ((g * d) / den);
        }
        const hump = 0.065 * Math.exp(-(((ppm - 4.2) / 3.4) ** 2)) + 0.025 * Math.sin(ppm * 0.45);
        const val = re * ct - im * st + hump * baseScale;
        if (val < bMin) bMin = val;
        if (val > bMax) bMax = val;
      }
      out[b * 2] = bMin;
      out[b * 2 + 1] = bMax;
      if (bMin < yMin) yMin = bMin;
      if (bMax > yMax) yMax = bMax;
    }
    let flags = NMR1_FLAG_SOLVENT_REFERENCED;
    if (req.arpls_enabled) flags |= NMR1_FLAG_BASELINE_APPLIED;
    if (Math.abs(req.ph0_deg) < 1e-3 && Math.abs(req.ph1_deg) < 1e-3) flags |= NMR1_FLAG_AUTO_PHASED;
    v.setUint32(0, NMR1_MAGIC, true);
    v.setUint32(4, NMR1_VERSION, true);
    v.setUint32(8, numBins, true);
    v.setUint32(12, flags, true);
    v.setFloat32(16, req.ppm_left, true);
    v.setFloat32(20, req.ppm_right, true);
    v.setFloat32(24, Math.min(-0.08, yMin), true);
    v.setFloat32(28, Math.max(0.2, yMax), true);
    return buf;
  }

  const receipt = (message) => ({ ok: true, message, elapsed_ms: 0.25 });
  const editReceipt = (c, message) => {
    const counts = compoundAtomBondCounts(c);
    return { ok: true, message, elapsed_ms: 0.35, atoms: counts.atoms, bonds: counts.bonds, properties: compoundProps(c) };
  };

  const spectraDto = (folderPath) => ({
    loaded_path: folderPath,
    name: String(folderPath).split('/').pop() || 'Bruker 1D',
    nucleus: String(folderPath).includes('13C') ? '13C' : '1H',
    spectrometer_mhz: 499.84,
    pulprog: String(folderPath).includes('DEPT135') ? 'deptsp135' : 'zg30',
    solvent: 'D2O',
    raw_sha256: 'e2e-mock-sha256',
    digmod: String(folderPath).includes('baseopt') ? 3 : 1,
    effective_grpdly: 67.98,
    baseopt_already_shifted: String(folderPath).includes('baseopt'),
    auto_phase_method: String(folderPath).includes('DEPT135') ? 'wing_symmetry' : 'high_pass_acme',
    ph0_deg: 0,
    ph1_deg: 0,
    pivot_ppm: 7.26,
    arpls_enabled: true,
    arpls_log10_lambda: 6.0,
    solvent_ref_ppm: 7.26,
    solvent_ref_matched: true,
    offset_ppm: 12.2,
    sw_ppm: 12.6,
    ppm_left: 12.2,
    ppm_right: -0.4,
    num_points: 65536,
    elapsed_ms: 1.2,
  });

  const GEOMETRY = /^(bond\.(sprout|merge|fuse_ring|delete)|atom\.(sprout|delete|set_element|set_superatom)|structure\.(cleanup_2d|clear|flip)|tool\.|draw\.(place|add|erase|text|chain|ring))/;

  const handlers = {
    get_runtime_status: () => ({
      app_name: 'BondSmith', version: '0.1.0-e2e', promotion_status: 'native_mac_os26_plus', low_power_mode: false, rdkit_ready: true,
      linux_guard: { platform: 'macos', effective_mode: 'auto', crash_sentinel_stepped_down: false, notice: null },
    }),
    list_dev_bmrb_fixtures: () => [
      { id: 'bmse000427_1H', label: 'bmse000427 · ¹H (CC0 BMRB)', path: 'tests/oracle/fixtures/bmrb/bmse000427_1H' },
      { id: 'bmse000001_13C', label: 'bmse000001 · ¹³C (CC0 BMRB)', path: 'tests/oracle/fixtures/bmrb/bmse000001_13C' },
      { id: 'bmse012583_1H_baseopt', label: 'bmse012583 · ¹H baseopt DIGMOD=3', path: 'tests/oracle/fixtures/bmrb/bmse012583_1H_baseopt' },
      { id: 'bmse000427_DEPT135', label: 'bmse000427 · DEPT-135 (WingSymmetry)', path: 'tests/oracle/fixtures/bmrb/bmse000427_DEPT135' },
    ],
    draw_get_scene_binary: (a) => buildBsds(a.styleId || mock.styleId),
    draw_set_style: (a) => {
      mock.styleId = a.styleId;
      return receipt(`Style switched to ${a.styleId}`);
    },
    draw_load_smiles: (a) => {
      const c = activeCompound();
      const s = String(a.smiles || '').trim();
      c.cleared = false;
      c.erasedAtoms.clear();
      c.erasedBonds.clear();
      c.smiles = s || 'CC(=O)Oc1ccccc1C(=O)O';
      if (s.includes('[C@H]')) {
        c.formula = 'C13H18O2'; c.ciaaw_mw = 206.285; c.codata_exact_mass = 206.13068; c.inchi_key = 'HEFNNWSXXWATRW-JTQLQIEISA-N';
      } else if (s.includes('n1cnc')) {
        c.formula = 'C8H10N4O2'; c.ciaaw_mw = 194.194; c.codata_exact_mass = 194.08038; c.inchi_key = 'RYYVLZVUVIJVGH-UHFFFAOYSA-N';
      } else {
        c.formula = 'C9H8O4'; c.ciaaw_mw = 180.159; c.codata_exact_mass = 180.0422587; c.inchi_key = 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N';
      }
      return compoundProps(c);
    },
    draw_apply_action: (a) => {
      const c = activeCompound();
      const act = String(a.action || '');
      if (act === 'history.undo') {
        if (c.undoStack.length) {
          c.redoStack.push(snapshotCompound(c));
          restoreCompound(c, c.undoStack.pop());
          return editReceipt(c, 'Undid last structure edit');
        }
        return { ...editReceipt(c, 'Undo stack empty'), ok: false };
      }
      if (act === 'history.redo') {
        if (c.redoStack.length) {
          c.undoStack.push(snapshotCompound(c));
          restoreCompound(c, c.redoStack.pop());
          return editReceipt(c, 'Redid structure edit');
        }
        return { ...editReceipt(c, 'Redo stack empty'), ok: false };
      }
      if (act === 'structure.clear') {
        const res = applyStructuredEdit(c, { op: 'clear_canvas' }, true);
        return editReceipt(c, res.message);
      }
      if (act === 'structure.flip_horizontal') {
        const res = applyStructuredEdit(c, { op: 'flip', horizontal: true }, true);
        return editReceipt(c, res.message);
      }
      if (act === 'structure.flip_vertical') {
        const res = applyStructuredEdit(c, { op: 'flip', horizontal: false }, true);
        return editReceipt(c, res.message);
      }
      if (act.startsWith('atom.set_element.') && a.targetId) {
        const el = act.slice('atom.set_element.'.length);
        const res = applyStructuredEdit(c, { op: 'set_label', atom_id: a.targetId, x: 0, y: 0, text: el }, true);
        return editReceipt(c, res.message);
      }
      if (act === 'atom.delete' && a.targetId) {
        const res = applyStructuredEdit(c, { op: 'erase_atom', atom_id: a.targetId }, true);
        return editReceipt(c, res.message);
      }
      if (act === 'bond.delete' && a.targetId) {
        const res = applyStructuredEdit(c, { op: 'erase_bond', bond_id: a.targetId }, true);
        return editReceipt(c, res.message);
      }
      if (act.startsWith('bond.fuse_ring.') && a.targetId) {
        const ring = act.slice('bond.fuse_ring.'.length);
        const res = applyStructuredEdit(c, { op: 'fuse_ring', ring, bond_id: a.targetId }, true);
        return editReceipt(c, res.message);
      }
      if (GEOMETRY.test(act)) {
        const r = 14.4 * styleScale(mock.styleId);
        const base = (a.targetId && mock.lastGeom?.atoms?.[a.targetId]) || [40, 20];
        const ang = (c.extraBonds.length % 2 === 0 ? -30 : 30) * (Math.PI / 180);
        c.undoStack.push(snapshotCompound(c));
        c.extraBonds.push({ x1: base[0], y1: base[1], x2: base[0] + r * Math.cos(ang), y2: base[1] + r * Math.sin(ang), order: 1, stereo: 0 });
        c.mutations.push(act);
      }
      return editReceipt(c, `Applied ${act} on ${a.targetId ?? 'canvas'}`);
    },
    draw_apply_edit: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, a.op, true);
      return editReceipt(c, res.message);
    },
    draw_preview_edit: (a) => {
      const c = activeCompound();
      return applyStructuredEdit(c, a.op, false);
    },
    draw_refresh_properties: () => compoundProps(activeCompound()),
    clipboard_copy: (a) => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) {
        throw new Error('Canvas is empty: nothing to copy');
      }
      return receipt(`Clipboard profile ${a.profile} written`);
    },

    // ---- Multi-compound study management -----------------------------------
    study_state: () => buildStudyState('Study loaded'),
    compound_new: () => {
      const num = mock.nextCompoundNum++;
      const id = `cmpd_${String(num).padStart(3, '0')}`;
      mock.compounds.push(makeCompound(id, `Compound ${num}`, true));
      mock.activeId = id;
      return buildStudyState(`Created Compound ${num}`);
    },
    compound_select: (a) => {
      const target = mock.compounds.find((c) => c.id === a.id);
      if (!target) throw new Error(`compound ${a.id} not found`);
      mock.activeId = target.id;
      return buildStudyState(`Selected ${target.label}`);
    },
    compound_rename: (a) => {
      const target = mock.compounds.find((c) => c.id === a.id);
      if (!target) throw new Error(`compound ${a.id} not found`);
      target.label = String(a.label || '').trim() || target.label;
      return buildStudyState(`Renamed to ${target.label}`);
    },
    compound_duplicate: (a) => {
      const src = mock.compounds.find((c) => c.id === a.id) || activeCompound();
      const num = mock.nextCompoundNum++;
      const id = `cmpd_${String(num).padStart(3, '0')}`;
      const copy = makeCompound(id, `${src.label} Copy`, src.cleared);
      restoreCompound(copy, snapshotCompound(src));
      mock.compounds.push(copy);
      mock.activeId = id;
      return buildStudyState(`Duplicated ${src.label}`);
    },
    compound_delete: (a) => {
      if (mock.compounds.length <= 1) throw new Error('Cannot delete the last compound in a study');
      const idx = mock.compounds.findIndex((c) => c.id === a.id);
      if (idx < 0) throw new Error(`compound ${a.id} not found`);
      const [removed] = mock.compounds.splice(idx, 1);
      if (mock.activeId === removed.id) {
        mock.activeId = mock.compounds[Math.max(0, idx - 1)].id;
      }
      return buildStudyState(`Deleted ${removed.label}`);
    },

    // ---- Native dialogs (dialogs.rs) ---------------------------------------
    study_save_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { cancelled: true, result: null, message: 'Save cancelled' };
      }
      mock.documentName = a.saveAs ? 'Study-As.chemz' : (mock.documentName || 'Study.chemz');
      mock.documentPath = `/tmp/mock-studies/${mock.documentName}`;
      const msg = `Saved ${mock.documentName}`;
      return { cancelled: false, result: buildStudyState(msg), message: msg };
    },
    study_open_dialog: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { cancelled: true, result: null, message: 'Open cancelled' };
      }
      mock.documentName = 'Opened.chemz';
      mock.documentPath = '/tmp/mock-studies/Opened.chemz';
      const msg = `Opened Opened.chemz (${mock.compounds.length} compound${mock.compounds.length === 1 ? '' : 's'})`;
      return { cancelled: false, result: buildStudyState(msg), message: msg };
    },
    export_structure_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { cancelled: true, result: null, message: 'Export cancelled' };
      }
      const fmt = String(a.format || 'pdf');
      const msg = `Exported structure as ${fmt.toUpperCase()}`;
      return { cancelled: false, result: receipt(msg), message: msg };
    },
    spectra_pick_bruker_folder: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { cancelled: true, result: null, message: 'Open Bruker folder cancelled' };
      }
      mock.spectra = spectraDto('tests/oracle/fixtures/bmrb/bmse000427_1H');
      return { cancelled: false, result: { ...mock.spectra }, message: 'Loaded bmse000427_1H' };
    },

    // ---- Spectra -----------------------------------------------------------
    open_bruker_1d: (a) => {
      mock.spectra = spectraDto(a.folderPath);
      return { ...mock.spectra };
    },
    spectra_update_recipe: (a) => {
      if (!mock.spectra) throw new Error('No spectrum loaded');
      const r = a.req || {};
      for (const k of ['ph0_deg', 'ph1_deg', 'pivot_ppm', 'arpls_enabled', 'arpls_log10_lambda']) {
        if (k in r && r[k] !== undefined && r[k] !== null) mock.spectra[k] = r[k];
      }
      if (r.auto_reference) {
        mock.spectra.solvent = 'D2O';
        mock.spectra.solvent_ref_ppm = 4.79;
        mock.spectra.solvent_ref_matched = true;
      }
      if (typeof r.manual_shift_delta_ppm === 'number') {
        mock.spectra.offset_ppm += r.manual_shift_delta_ppm;
        mock.spectra.ppm_left += r.manual_shift_delta_ppm;
        mock.spectra.ppm_right += r.manual_shift_delta_ppm;
      }
      return { ...mock.spectra };
    },
    drag_phase_frame: (a) => buildNmr1(a.req),
    spectra_auto_phase: () => {
      if (mock.spectra) {
        mock.spectra.ph0_deg = 23.5;
        mock.spectra.ph1_deg = -8.25;
      }
      return { ph0_deg: 23.5, ph1_deg: -8.25, pivot_ppm: 7.26, method: 'high_pass_acme', elapsed_ms: 0.9 };
    },
    document_save: (a) => receipt(`Saved ${a.path}`),
    document_open: () => compoundProps(activeCompound()),
    'plugin:event|listen': (a) => {
      const id = mock.nextEventId++;
      mock.listeners.set(id, { event: a.event, handlerId: a.handler });
      return id;
    },
    'plugin:event|unlisten': (a) => {
      mock.listeners.delete(a.eventId);
      return null;
    },
    'plugin:event|emit': () => null,
    'plugin:event|emit_to': () => null,
  };

  function invoke(cmd, args = {}, _options) {
    const entry = { cmd, args: sanitize(args), t: performance.now() };
    window.__ipcLog.push(entry);
    const h = handlers[cmd];
    if (!h) {
      window.__ipcUnmocked.push(cmd);
      return Promise.resolve(receipt(`unmocked ${cmd}`));
    }
    return new Promise((resolve, reject) => {
      // Async boundary like real IPC
      setTimeout(() => {
        try {
          resolve(h(args || {}));
        } catch (e) {
          entry.error = String(e);
          reject(String(e));
        }
      }, 0);
    });
  }
  function sanitize(a) {
    try {
      return JSON.parse(JSON.stringify(a ?? {}));
    } catch {
      return {};
    }
  }

  window.__TAURI_INTERNALS__ = {
    invoke,
    transformCallback,
    unregisterCallback: (id) => callbacks.delete(id),
    convertFileSrc: (p) => p,
    metadata: {
      currentWindow: { label: 'main' },
      currentWebview: { windowLabel: 'main', label: 'main' },
    },
    plugins: {},
  };
  window.__TAURI_EVENT_PLUGIN_INTERNALS__ = {
    unregisterListener: (event, eventId) => {
      mock.listeners.delete(eventId);
    },
  };
})();
