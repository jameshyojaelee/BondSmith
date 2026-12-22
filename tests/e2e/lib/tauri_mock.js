// Deterministic mock Tauri v2 IPC bridge for BondSmith desktop E2E.
// Injected with Page.addScriptToEvaluateOnNewDocument BEFORE the Vite bundle runs,
// so `isTauriRuntime()` is true and the REAL compiled React + Canvas2D + rbush +
// DemandScheduler frontend exercises its Tauri code paths.
//
// Binary commands return real ArrayBuffers in the BSDS v2 / NMR1 wire formats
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
  const BSDS_MAGIC = 0x42534453, BSDS_VERSION = 2, BSDS_HEADER_BYTES = 48;
  const NMR1_MAGIC = 0x4e4d5231, NMR1_VERSION = 1, NMR1_HEADER_BYTES = 32;
  const NMR1_FLAG_BASELINE_APPLIED = 1, NMR1_FLAG_AUTO_PHASED = 2, NMR1_FLAG_SOLVENT_REFERENCED = 4;

  function hexToRgba(hex, alpha = 255) {
    if (!hex || typeof hex !== 'string') return 0x000000ff;
    const h = hex.trim().replace(/^#/, '');
    if (h.length === 6) {
      const rgb = parseInt(h, 16);
      return (((rgb << 8) | (alpha & 0xff)) >>> 0);
    }
    if (h.length === 8) return (parseInt(h, 16) >>> 0);
    if (h.length === 3) {
      const r = parseInt(h[0] + h[0], 16);
      const g = parseInt(h[1] + h[1], 16);
      const b = parseInt(h[2] + h[2], 16);
      return (((r << 24) | (g << 16) | (b << 8) | (alpha & 0xff)) >>> 0);
    }
    return 0x000000ff;
  }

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
      extraBonds: [], // { x1, y1, x2, y2, order, stereo, color }
      erasedAtoms: new Set(),
      erasedBonds: new Set(),
      labels: new Map(), // atomId or 'pt:...' -> { x, y, text }
      atomStyles: new Map(), // atomId -> { color, badge, radical_electrons, radical_lobe }
      bondStyles: new Map(), // bondId -> { color, bold, dashed_highlight }
      bondOrders: new Map(), // bondId -> 1 | 2 | 3 | 4
      bondStereos: new Map(), // bondId -> 'none' | 'solid_wedge' | 'hashed_wedge' | 'reversed_wedge'
      arrows: [], // { id, kind, x1, y1, x2, y2, color, above, below }
      textBoxes: [], // { id, x, y, markup, font_size_pt, color, bg_fill_hex }
      shapes: [], // { id, shape, x1, y1, x2, y2, title, stroke_hex, fill_hex }
      stamps: [], // { id, kind, x, y, label, color, fill_hex }
      ringFills: [], // { id, atom_ids, fill_hex, opacity }
      nextArrId: 1,
      nextTxtId: 1,
      nextShpId: 1,
      nextStmId: 1,
      nextRfId: 1,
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
      atomStyles: new Map(Array.from(c.atomStyles.entries()).map(([k, v]) => [k, JSON.parse(JSON.stringify(v))])),
      bondStyles: new Map(Array.from(c.bondStyles.entries()).map(([k, v]) => [k, { ...v }])),
      bondOrders: new Map(c.bondOrders ? Array.from(c.bondOrders.entries()) : []),
      bondStereos: new Map(c.bondStereos ? Array.from(c.bondStereos.entries()) : []),
      arrows: c.arrows.map((x) => ({ ...x })),
      textBoxes: c.textBoxes.map((x) => ({ ...x })),
      shapes: c.shapes.map((x) => ({ ...x })),
      stamps: c.stamps.map((x) => ({ ...x })),
      ringFills: c.ringFills.map((x) => ({ ...x, atom_ids: [...x.atom_ids] })),
      nextArrId: c.nextArrId,
      nextTxtId: c.nextTxtId,
      nextShpId: c.nextShpId,
      nextStmId: c.nextStmId,
      nextRfId: c.nextRfId,
      offsetX: c.offsetX,
      offsetY: c.offsetY,
      flipX: c.flipX,
      flipY: c.flipY,
    };
  }

  function restoreCompound(c, snap) {
    Object.assign(c, snapshotCompound(snap));
  }

  const SCHEME_TEMPLATES = [
    {
      id: 'photoredox_ch',
      label: 'Photoredox C–H',
      citation: 'Li et al. (Ritter), Nat. Chem. 12, 56–62 (2020)',
      doi: '10.1038/s41557-019-0353-3',
      license_note: 'Original schematic',
    },
    {
      id: 'skeletal_edit',
      label: 'Skeletal Edit',
      citation: 'Cheng et al. (Studer), Nat. Chem. 16, 741–748 (2024)',
      doi: '10.1038/s41557-023-01428-2',
      license_note: 'CC BY 4.0 · Original schematic',
    },
    {
      id: 'radical_mech',
      label: 'Radical Mech',
      citation: 'Flügge et al. (Wagenknecht), JACS Au 6, 965–972 (2026)',
      doi: '10.1021/jacsau.5c01407',
      license_note: 'CC BY-NC-ND 4.0 · Original schematic',
    },
  ];

  const mock = {
    styleId: 'acs_journal_14_4pt',
    documentName: 'Untitled.chemz',
    documentPath: null,
    dirty: false,
    compounds: [makeCompound('cmpd_001', 'Acetylsalicylic Acid (1a)', false)],
    activeId: 'cmpd_001',
    nextCompoundNum: 2,
    nextDialogCancel: false,
    copiedFragment: null,
    aiSettings: {
      active_provider: 'claude_cli',
      anthropic_key_redacted: null,
      anthropic_model: 'claude-sonnet-4-6',
      openai_key_redacted: null,
      openai_base_url: 'https://api.openai.com/v1',
      openai_model: 'gpt-4o',
      gemini_key_redacted: null,
      gemini_model: 'gemini-2.5-pro',
      ollama_base_url: 'http://127.0.0.1:11434',
      ollama_model: 'llama3.2',
      claude_cli_model: null,
      max_tool_rounds: 6,
    },
    aiSelection: [],
    cancelledAiRequests: new Set(),
    liveBridgeEnabled: false,
    liveBridgePort: null,
    spectra: null,
    multiplets: [],
    nextMultipletNum: 1,
    assignLinks: [],
    nextAssignNum: 1,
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

  const BASE_ASPIRIN_BONDS = [
    ['b_1', 'a_1', 'a_2', 2], ['b_2', 'a_2', 'a_3', 1], ['b_3', 'a_3', 'a_4', 2],
    ['b_4', 'a_4', 'a_5', 1], ['b_5', 'a_5', 'a_6', 2], ['b_6', 'a_6', 'a_1', 1],
    ['b_7', 'a_3', 'a_7', 1], ['b_8', 'a_7', 'a_8', 2], ['b_9', 'a_7', 'a_9', 1],
    ['b_10', 'a_2', 'a_10', 1], ['b_11', 'a_10', 'a_11', 1], ['b_12', 'a_11', 'a_12', 2],
    ['b_13', 'a_11', 'a_13', 1],
  ];

  function computeCompoundWarnings(c) {
    if (c.cleared && c.extraBonds.length === 0) return [];
    const warnings = [];
    const g = mock.lastGeom || { atoms: {}, bonds: {} };
    const aPos = (id) => (g.atoms && g.atoms[id]) || [0, 0];
    const bPos = (id, aId, bId) => {
      if (g.bonds && g.bonds[id]) return g.bonds[id];
      const p1 = aPos(aId), p2 = aPos(bId);
      return [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2];
    };

    const atomValence = new Map();
    const atomBonds = new Map();
    const addVal = (aid, ord, bid) => {
      atomValence.set(aid, (atomValence.get(aid) || 0) + ord);
      if (!atomBonds.has(aid)) atomBonds.set(aid, []);
      atomBonds.get(aid).push(bid);
    };

    if (!c.cleared) {
      for (const [bid, aId, bId, defOrd] of BASE_ASPIRIN_BONDS) {
        if (c.erasedBonds.has(bid) || c.erasedAtoms.has(aId) || c.erasedAtoms.has(bId)) continue;
        const ord = c.bondOrders?.get(bid) ?? defOrd;
        const stereo = c.bondStereos?.get(bid) ?? 'none';
        addVal(aId, ord, bid);
        addVal(bId, ord, bid);

        if ((stereo === 'solid_wedge' || stereo === 'hashed_wedge') && ord >= 2) {
          const mid = bPos(bid, aId, bId);
          warnings.push({
            id: `stereo:${bid}`,
            code: 'WEDGE_ON_SP2',
            severity: 'warning',
            category: 'stereochemistry',
            title: 'Wedge on double/sp² bond',
            message: `Bond ${bid} has order ${ord} with a stereo wedge; wedges are only valid on single bonds at sp³ centers.`,
            atom_ids: [aId, bId],
            bond_ids: [bid],
            x_pt: mid[0],
            y_pt: mid[1],
            can_auto_fix: true,
            fix_hint: 'Clear stereo wedge on multiple bond',
          });
        } else if (stereo === 'reversed_wedge') {
          const mid = bPos(bid, aId, bId);
          warnings.push({
            id: `stereo:rev:${bid}`,
            code: 'REVERSED_WEDGE',
            severity: 'warning',
            category: 'stereochemistry',
            title: 'Reversed stereo wedge',
            message: `Wedge on ${bid} points away from the stereocenter; invert wedge direction for IUPAC clarity.`,
            atom_ids: [aId, bId],
            bond_ids: [bid],
            x_pt: mid[0],
            y_pt: mid[1],
            can_auto_fix: true,
            fix_hint: 'Invert wedge direction',
          });
        }
      }
    }

    // Account for extraBonds attached to base atoms + detect overlapping endpoints
    const extraEndpoints = [];
    c.extraBonds.forEach((eb, idx) => {
      const bid = `b_${20 + idx}`;
      if (eb.fromAtomId && !c.erasedAtoms.has(eb.fromAtomId)) {
        addVal(eb.fromAtomId, eb.order || 1, bid);
      }
      if ((eb.stereo === 1 || eb.stereo === 2) && (eb.order || 1) >= 2) {
        warnings.push({
          id: `stereo:${bid}`,
          code: 'WEDGE_ON_SP2',
          severity: 'warning',
          category: 'stereochemistry',
          title: 'Wedge on double/sp² bond',
          message: `Multiple bond ${bid} carries a stereo wedge; clear wedge on sp²/sp bonds.`,
          atom_ids: eb.fromAtomId ? [eb.fromAtomId] : [],
          bond_ids: [bid],
          x_pt: (eb.x1 + eb.x2) / 2 + c.offsetX,
          y_pt: (eb.y1 + eb.y2) / 2 + c.offsetY,
          can_auto_fix: true,
          fix_hint: 'Clear stereo wedge',
        });
      }
      const px = eb.x2 + c.offsetX;
      const py = eb.y2 + c.offsetY;
      for (const prev of extraEndpoints) {
        if (Math.hypot(px - prev.x, py - prev.y) < 3.0) {
          warnings.push({
            id: `geom:overlap:${bid}`,
            code: 'OVERLAPPING_ATOMS',
            severity: 'warning',
            category: 'geometry',
            title: 'Overlapping atoms',
            message: `Atoms at ${bid} and ${prev.bid} overlap within 3 pt; separate or merge vertices.`,
            atom_ids: [`a_${20 + idx}`],
            bond_ids: [bid],
            x_pt: px,
            y_pt: py,
            can_auto_fix: true,
            fix_hint: 'Clean up overlapping atoms',
          });
          break;
        }
      }
      extraEndpoints.push({ x: px, y: py, bid });
    });

    // Check neutral valence on carbon / oxygen / nitrogen base atoms
    const maxValence = (aid) => {
      const lbl = c.labels.get(aid)?.text;
      const el = lbl || (aid === 'a_8' || aid === 'a_9' || aid === 'a_10' || aid === 'a_12' ? 'O' : 'C');
      if (el === 'C') return { el: 'C', max: 4 };
      if (el === 'O') return { el: 'O', max: 2 };
      if (el === 'F' || el === 'Cl' || el === 'Br' || el === 'I' || el === 'H') return { el, max: 1 };
      return null;
    };

    for (const [aid, val] of atomValence.entries()) {
      const spec = maxValence(aid);
      if (!spec || val <= spec.max) continue;
      const pos = aPos(aid);
      const isCarbon = spec.el === 'C';
      warnings.push({
        id: `valence:${aid}`,
        code: 'VALENCE_EXCEEDED',
        severity: 'error',
        category: 'valence',
        title: isCarbon && val === 5 ? 'Pentavalent carbon (5 bonds)' : `Valence exceeded on ${spec.el} (${val} > ${spec.max})`,
        message: `Atom ${aid} (${spec.el}) has total bond order ${val}, exceeding neutral valence ${spec.max}.`,
        atom_ids: [aid],
        bond_ids: atomBonds.get(aid) || [],
        x_pt: pos[0],
        y_pt: pos[1],
        can_auto_fix: true,
        fix_hint: 'Reduce excess bond order',
      });
    }

    const sevRank = { error: 0, warning: 1, info: 2 };
    warnings.sort((a, b) => (sevRank[a.severity] ?? 2) - (sevRank[b.severity] ?? 2) || a.id.localeCompare(b.id));
    return warnings;
  }

  function buildLintReport(c) {
    const warnings = computeCompoundWarnings(c);
    let error_count = 0, warning_count = 0, info_count = 0;
    for (const w of warnings) {
      if (w.severity === 'error') error_count++;
      else if (w.severity === 'warning') warning_count++;
      else info_count++;
    }
    return { warnings, error_count, warning_count, info_count };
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
      warnings: computeCompoundWarnings(c),
    };
  }

  function buildStudyState(message = '') {
    const active = activeCompound();
    return {
      document_name: mock.documentName,
      document_path: mock.documentPath,
      active_id: active.id,
      dirty: mock.dirty,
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
      spectra: mock.spectra ? { ...mock.spectra } : null,
      message,
    };
  }

  function buildSceneJson(c) {
    const g = mock.lastGeom || { atoms: {}, bonds: {} };
    const atoms = Object.entries(g.atoms || {}).map(([id, p]) => {
      const st = c.atomStyles.get(id) || {};
      const lbl = c.labels.get(id);
      return {
        id,
        position: { x: p[0], y: -p[1] },
        element: lbl ? lbl.text : id === 'a_8' || id === 'a_9' || id === 'a_10' || id === 'a_12' ? 'O' : 'C',
        color: st.color ?? null,
        radical_electrons: st.radical_electrons ?? 0,
        radical_lobe: st.radical_lobe ?? null,
        badge: st.badge ?? null,
        label_override: lbl ? lbl.text : null,
      };
    });
    const basePairs = [
      ['b_1', 'a_1', 'a_2', 'double'], ['b_2', 'a_2', 'a_3', 'single'], ['b_3', 'a_3', 'a_4', 'double'],
      ['b_4', 'a_4', 'a_5', 'single'], ['b_5', 'a_5', 'a_6', 'double'], ['b_6', 'a_6', 'a_1', 'single'],
      ['b_7', 'a_3', 'a_7', 'single'], ['b_8', 'a_7', 'a_8', 'double'], ['b_9', 'a_7', 'a_9', 'single'],
      ['b_10', 'a_2', 'a_10', 'single'], ['b_11', 'a_10', 'a_11', 'single'], ['b_12', 'a_11', 'a_12', 'double'],
      ['b_13', 'a_11', 'a_13', 'single'],
    ];
    const bonds = c.cleared ? [] : basePairs
      .filter(([id]) => !c.erasedBonds.has(id))
      .map(([id, begin, end, order]) => {
        const st = c.bondStyles.get(id) || {};
        return {
          id,
          begin,
          end,
          order,
          stereo: 'none',
          color: st.color ?? null,
          bold: Boolean(st.bold),
          dashed_highlight: Boolean(st.dashed_highlight),
        };
      });
    return {
      atoms,
      bonds,
      arrows: c.arrows.map((a) => ({
        id: a.id,
        kind: a.kind,
        start: { x: a.x1, y: -a.y1 },
        end: { x: a.x2, y: -a.y2 },
        control: a.cx != null && a.cy != null ? { x: a.cx, y: -a.cy } : null,
        color: a.color ?? null,
        fill_hex: a.fill_hex ?? null,
        above_label: a.above ? { runs: [{ text: a.above }] } : null,
        below_label: a.below ? { runs: [{ text: a.below }] } : null,
      })),
      text_boxes: c.textBoxes.map((t) => ({
        id: t.id,
        pos: { x: t.x, y: -t.y },
        content: { runs: [{ text: t.markup }] },
        font_size_pt: t.font_size_pt || 10,
        bg_fill_hex: t.bg_fill_hex ?? null,
      })),
      shapes: c.shapes.map((s) => ({
        id: s.id,
        kind: s.shape === 'header_bar'
          ? { kind: 'header_bar', min: { x: Math.min(s.x1, s.x2), y: -Math.max(s.y1, s.y2) }, max: { x: Math.max(s.x1, s.x2), y: -Math.min(s.y1, s.y2) }, fill_hex: s.fill_hex || '#0f1116', text: { runs: [{ text: s.title || 'Header' }] } }
          : s.shape === 'arc_bracket'
            ? { kind: 'arc_bracket', center: { x: (s.x1 + s.x2) / 2, y: -(s.y1 + s.y2) / 2 }, radius_pt: Math.max(12, Math.abs(s.x2 - s.x1) / 2), start_deg: -45, end_deg: 45, stroke_hex: s.stroke_hex || '#2563eb' }
            : { kind: 'callout_box', min: { x: Math.min(s.x1, s.x2), y: -Math.max(s.y1, s.y2) }, max: { x: Math.max(s.x1, s.x2), y: -Math.min(s.y1, s.y2) }, stroke_hex: s.stroke_hex || '#c81e32', fill_hex: s.fill_hex ?? '#eff6ff', top_badge: s.title ? { runs: [{ text: s.title }] } : null },
      })),
      stamps: c.stamps.map((s) => ({
        id: s.id,
        kind: s.kind,
        pos: { x: s.x, y: -s.y },
        scale: s.scale ?? 1,
        color: s.color ?? '#c81e32',
        fill_hex: s.fill_hex ?? null,
        label: s.label ?? null,
      })),
      ring_fills: c.ringFills.map((rf) => ({ ...rf })),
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

  function circlePoly(cx, cy, rad, n = 12) {
    const pts = [];
    for (let i = 0; i < n; i++) {
      const a = (i * 2 * Math.PI) / n;
      pts.push(cx + rad * Math.cos(a), cy + rad * Math.sin(a));
    }
    return pts;
  }

  // ---- BSDS v2 DisplayScene encoder (exact Rust/wire.ts parity) ------------
  function buildBsds(styleId) {
    const c = activeCompound();
    const scale = styleScale(styleId);
    const r = 14.4 * scale, lw = 0.6 * scale, fpt = 10.0 * scale;
    const dx = r * Math.cos(Math.PI / 6), dy = r * 0.5;
    // Neutral black 0x000000ff so themeInk remaps cleanly in Dark Mode (#eceef2) & Print Lock (#000000).
    const ink = 0x000000ff, oxy = 0xc62828ff;
    const tx = (p) => [p[0] * c.flipX + c.offsetX, p[1] * c.flipY + c.offsetY];

    const backdropPolys = []; // { colorRgba, pts: number[] }
    const backdropLines = []; // [x1, y1, x2, y2, width, rgba, flags]
    const lines = [];
    const polygons = [];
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
        const st = c.atomStyles.get(id) || {};
        const lbl = override ? override.text : defaultLabel;
        atoms.push([id, p]);
        byId.set(id, { p, label: lbl });
        if (st.badge) {
          backdropPolys.push({
            colorRgba: hexToRgba(st.badge.fill_hex || '#10b981', 235),
            pts: circlePoly(p[0], p[1], st.badge.radius_pt || 5.5, 14),
          });
          if (st.badge.label) {
            glyphs.push({
              x: p[0] - fpt * 0.4,
              y: p[1] + fpt * 0.3,
              text: st.badge.label,
              color: hexToRgba(st.badge.label_color_hex || '#ffffff', 255),
            });
          }
        }
        if (lbl) {
          const gColor = st.color ? hexToRgba(st.color, 255) : lbl.includes('O') ? oxy : ink;
          glyphs.push({
            x: p[0] - fpt * 0.38,
            y: p[1] + fpt * 0.35,
            text: lbl,
            color: gColor,
          });
        }
      }

      // Translucent ring fills in backdropPolys
      for (const rf of c.ringFills) {
        const pts = [];
        for (const aid of rf.atom_ids) {
          const entry = byId.get(aid);
          if (entry) pts.push(entry.p[0], entry.p[1]);
        }
        if (pts.length >= 6) {
          backdropPolys.push({
            colorRgba: hexToRgba(rf.fill_hex, Math.round((rf.opacity ?? 0.32) * 255)),
            pts,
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
        const st = c.bondStyles.get(bid) || {};
        const bCol = st.color ? hexToRgba(st.color, 255) : ink;
        const bW = st.bold ? lw * 2.4 : lw;
        const bFlags = st.dashed_highlight ? (1 << 8) : 0;
        const vx = b.p[0] - a.p[0], vy = b.p[1] - a.p[1];
        const len = Math.max(1e-4, Math.hypot(vx, vy));
        const ux = vx / len, uy = vy / len;
        const ta = a.label ? trim : 0, tb = b.label ? trim : 0;
        const x1 = a.p[0] + ux * ta, y1 = a.p[1] + uy * ta;
        const x2 = b.p[0] - ux * tb, y2 = b.p[1] - uy * tb;
        if (order === 1) {
          lines.push([x1, y1, x2, y2, bW, bCol, bFlags]);
        } else if (kind === 'ring') {
          const cx = c.offsetX, cy = c.offsetY;
          lines.push([x1, y1, x2, y2, bW, bCol, bFlags]);
          lines.push([cx + (x1 - cx) * 0.8, cy + (y1 - cy) * 0.8, cx + (x2 - cx) * 0.8, cy + (y2 - cy) * 0.8, bW, bCol, bFlags]);
        } else {
          const off = r * 0.09;
          lines.push([x1 - uy * off, y1 + ux * off, x2 - uy * off, y2 + ux * off, bW, bCol, bFlags]);
          lines.push([x1 + uy * off, y1 - ux * off, x2 + uy * off, y2 - ux * off, bW, bCol, bFlags]);
        }
      }
    }

    // Extra bonds/rings/chains
    let nextAtomId = 20;
    let nextBondId = 20;
    for (const eb of c.extraBonds) {
      const p1 = [eb.x1 + c.offsetX, eb.y1 + c.offsetY];
      const p2 = [eb.x2 + c.offsetX, eb.y2 + c.offsetY];
      const eCol = eb.color ? hexToRgba(eb.color, 255) : ink;
      lines.push([p1[0], p1[1], p2[0], p2[1], lw * (eb.stereo === 1 ? 2.2 : 1), eCol, 0]);
      if (eb.order >= 2) {
        const vx = p2[0] - p1[0], vy = p2[1] - p1[1];
        const len = Math.max(1e-4, Math.hypot(vx, vy));
        const nx = (-vy / len) * r * 0.14, ny = (vx / len) * r * 0.14;
        lines.push([p1[0] + nx, p1[1] + ny, p2[0] + nx, p2[1] + ny, lw, eCol, 0]);
      }
      atoms.push([`a_${nextAtomId++}`, p2]);
      bonds.push([`b_${nextBondId++}`, p1, p2]);
    }

    // Free-standing text labels placed via set_label(atom_id=null)
    for (const [k, lbl] of c.labels.entries()) {
      if (!k.startsWith('pt:')) continue;
      glyphs.push({ x: lbl.x, y: lbl.y, text: lbl.text, color: ink });
    }

    // v0.2 Scheme Shapes (backdrops painted behind bonds)
    for (const s of c.shapes) {
      const x1 = Math.min(s.x1, s.x2), x2 = Math.max(s.x1, s.x2);
      const y1 = Math.min(s.y1, s.y2), y2 = Math.max(s.y1, s.y2);
      const fillHex = s.fill_hex || (s.shape === 'header_bar' ? '#2563eb' : '#dbeafe');
      const strokeHex = s.stroke_hex || '#c81e32';
      backdropPolys.push({
        colorRgba: hexToRgba(fillHex, s.shape === 'header_bar' ? 235 : 95),
        pts: [x1, y1, x2, y1, x2, y2, x1, y2],
      });
      const stCol = hexToRgba(strokeHex, 255);
      backdropLines.push([x1, y1, x2, y1, lw * 1.4, stCol, 0]);
      backdropLines.push([x2, y1, x2, y2, lw * 1.4, stCol, 0]);
      backdropLines.push([x2, y2, x1, y2, lw * 1.4, stCol, 0]);
      backdropLines.push([x1, y2, x1, y1, lw * 1.4, stCol, 0]);
      if (s.title) {
        glyphs.push({ x: x1 + 6, y: y1 + fpt, text: s.title, color: s.shape === 'header_bar' ? 0xffffffff : stCol });
      }
    }

    // v0.2 Scheme Arrows
    for (const a of c.arrows) {
      const col = a.color ? hexToRgba(a.color, 255) : ink;
      lines.push([a.x1, a.y1, a.x2, a.y2, lw * 1.5, col, 0]);
      const vx = a.x2 - a.x1, vy = a.y2 - a.y1;
      const len = Math.max(1e-4, Math.hypot(vx, vy));
      const ux = vx / len, uy = vy / len;
      const hx = a.x2 - ux * 5.5, hy = a.y2 - uy * 5.5;
      polygons.push({
        colorRgba: col,
        pts: [a.x2, a.y2, hx - uy * 2.4, hy + ux * 2.4, hx + uy * 2.4, hy - ux * 2.4],
      });
      if (a.above) glyphs.push({ x: (a.x1 + a.x2) / 2 - fpt * 1.4, y: (a.y1 + a.y2) / 2 - 7, text: a.above, color: col });
      if (a.below) glyphs.push({ x: (a.x1 + a.x2) / 2 - fpt * 2.1, y: (a.y1 + a.y2) / 2 + 12, text: a.below, color: col });
    }

    // v0.2 Scheme TextBoxes
    for (const t of c.textBoxes) {
      if (t.bg_fill_hex) {
        backdropPolys.push({
          colorRgba: hexToRgba(t.bg_fill_hex, 200),
          pts: [t.x - 16, t.y - 8, t.x + 16, t.y - 8, t.x + 16, t.y + 6, t.x - 16, t.y + 6],
        });
      }
      glyphs.push({ x: t.x, y: t.y, text: t.markup, color: t.color ? hexToRgba(t.color, 255) : ink });
    }

    // v0.2 Scheme Stamps
    for (const st of c.stamps) {
      const col = hexToRgba(st.color || '#d97706', 255);
      backdropPolys.push({
        colorRgba: hexToRgba(st.fill_hex || '#fef3c7', 210),
        pts: circlePoly(st.x, st.y, 6.5, 12),
      });
      glyphs.push({ x: st.x - 4, y: st.y + 3, text: st.label || (st.kind === 'lightbulb_hv' ? 'hν' : '[PC]'), color: col });
    }

    mock.lastGeom = {
      styleId,
      atoms: Object.fromEntries(atoms),
      bonds: Object.fromEntries(bonds.map(([id, p1, p2]) => [id, [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2]])),
      arrows: Object.fromEntries(c.arrows.map((a) => [a.id, [(a.x1 + a.x2) / 2, (a.y1 + a.y2) / 2]])),
      shapes: Object.fromEntries(c.shapes.map((s) => [s.id, [(s.x1 + s.x2) / 2, (s.y1 + s.y2) / 2]])),
      stamps: Object.fromEntries(c.stamps.map((s) => [s.id, [s.x, s.y]])),
      textBoxes: Object.fromEntries(c.textBoxes.map((t) => [t.id, [t.x, t.y]])),
    };

    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    const extend = (x, y) => {
      if (x < minX) minX = x;
      if (y < minY) minY = y;
      if (x > maxX) maxX = x;
      if (y > maxY) maxY = y;
    };
    for (const [, p] of atoms) extend(p[0], p[1]);
    for (const a of c.arrows) { extend(a.x1, a.y1); extend(a.x2, a.y2); }
    for (const s of c.shapes) { extend(s.x1, s.y1); extend(s.x2, s.y2); }
    for (const st of c.stamps) extend(st.x, st.y);
    for (const t of c.textBoxes) extend(t.x, t.y);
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
      hits.push({
        kind: 1, span: intern(id),
        minX: Math.min(p1[0], p2[0]) - 2.6, minY: Math.min(p1[1], p2[1]) - 2.6,
        maxX: Math.max(p1[0], p2[0]) + 2.6, maxY: Math.max(p1[1], p2[1]) + 2.6,
        ax: 0.5 * (p1[0] + p2[0]), ay: 0.5 * (p1[1] + p2[1]), auxX: p2[0], auxY: p2[1],
      });
    }
    for (const a of c.arrows) {
      hits.push({
        kind: 4, span: intern(a.id),
        minX: Math.min(a.x1, a.x2) - 4, minY: Math.min(a.y1, a.y2) - 4,
        maxX: Math.max(a.x1, a.x2) + 4, maxY: Math.max(a.y1, a.y2) + 4,
        ax: 0.5 * (a.x1 + a.x2), ay: 0.5 * (a.y1 + a.y2), auxX: a.x2, auxY: a.y2,
      });
    }
    for (const t of c.textBoxes) {
      hits.push({
        kind: 5, span: intern(t.id),
        minX: t.x - 16, minY: t.y - 8, maxX: t.x + 16, maxY: t.y + 8,
        ax: t.x, ay: t.y, auxX: 0, auxY: 0,
      });
    }
    for (const s of c.shapes) {
      hits.push({
        kind: 6, span: intern(s.id),
        minX: Math.min(s.x1, s.x2), minY: Math.min(s.y1, s.y2),
        maxX: Math.max(s.x1, s.x2), maxY: Math.max(s.y1, s.y2),
        ax: 0.5 * (s.x1 + s.x2), ay: 0.5 * (s.y1 + s.y2), auxX: 0, auxY: 0,
      });
    }
    for (const st of c.stamps) {
      hits.push({
        kind: 7, span: intern(st.id),
        minX: st.x - 8, minY: st.y - 8, maxX: st.x + 8, maxY: st.y + 8,
        ax: st.x, ay: st.y, auxX: 0, auxY: 0,
      });
    }

    const polyBytes = (list) => list.reduce((acc, p) => acc + 8 + p.pts.length * 4, 0);
    const total =
      BSDS_HEADER_BYTES +
      lines.length * 28 +
      polyBytes(polygons) +
      glyphs.length * 32 +
      hits.length * 44 +
      strLen +
      4 + polyBytes(backdropPolys) +
      4 + backdropLines.length * 28;

    const buf = new ArrayBuffer(total);
    const v = new DataView(buf);
    v.setUint32(0, BSDS_MAGIC, true);
    v.setUint32(4, BSDS_VERSION, true);
    v.setUint32(8, lines.length, true);
    v.setUint32(12, polygons.length, true);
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
    for (const poly of polygons) {
      v.setUint32(off, poly.pts.length / 2, true);
      v.setUint32(off + 4, poly.colorRgba, true);
      off += 8;
      for (const coord of poly.pts) {
        v.setFloat32(off, coord, true);
        off += 4;
      }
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
    off += strLen;

    // v2 trailer: backdrop polygons + backdrop lines
    v.setUint32(off, backdropPolys.length, true);
    off += 4;
    for (const poly of backdropPolys) {
      v.setUint32(off, poly.pts.length / 2, true);
      v.setUint32(off + 4, poly.colorRgba, true);
      off += 8;
      for (const coord of poly.pts) {
        v.setFloat32(off, coord, true);
        off += 4;
      }
    }
    v.setUint32(off, backdropLines.length, true);
    off += 4;
    for (const l of backdropLines) {
      for (let k = 0; k < 5; k++) v.setFloat32(off + k * 4, l[k], true);
      v.setUint32(off + 20, l[5], true);
      v.setUint32(off + 24, l[6], true);
      off += 28;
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
    let created = null;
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
        c.bondOrders?.clear();
        c.bondStereos?.clear();
        c.labels.clear();
        c.arrows = [];
        c.textBoxes = [];
        c.shapes = [];
        c.stamps = [];
        c.ringFills = [];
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
      const seg = { x1: p1[0], y1: p1[1], x2: p2[0], y2: p2[1], order, stereo, fromAtomId: kind === 'bond_from_atom' ? op.atom_id : null };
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
        if (op.bond_id && (op.preset === 'solid_wedge' || op.preset === 'hashed_wedge')) {
          c.bondStereos.set(op.bond_id, op.preset);
        } else if (op.bond_id && op.preset === 'double') {
          c.bondOrders.set(op.bond_id, 2);
        } else if (op.bond_id && op.preset === 'triple') {
          c.bondOrders.set(op.bond_id, 3);
        } else if (op.bond_id && op.preset === 'single') {
          const cur = c.bondOrders.get(op.bond_id) ?? BASE_ASPIRIN_BONDS.find((b) => b[0] === op.bond_id)?.[3] ?? 1;
          c.bondOrders.set(op.bond_id, cur === 1 ? 2 : cur === 2 ? 3 : 1);
        }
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
      message = `Deleted selection`;
      if (mutate) {
        for (const id of op.atom_ids || []) c.erasedAtoms.add(id);
        for (const id of op.bond_ids || []) c.erasedBonds.add(id);
        if (op.arrow_ids?.length) c.arrows = c.arrows.filter((a) => !op.arrow_ids.includes(a.id));
        if (op.text_ids?.length) c.textBoxes = c.textBoxes.filter((t) => !op.text_ids.includes(t.id));
        if (op.shape_ids?.length) c.shapes = c.shapes.filter((s) => !op.shape_ids.includes(s.id));
        if (op.stamp_ids?.length) c.stamps = c.stamps.filter((s) => !op.stamp_ids.includes(s.id));
      }
    } else if (kind === 'move_atoms' || kind === 'move_selection') {
      message = `Moved selection`;
      if (mutate) {
        c.offsetX += op.dx || 0;
        c.offsetY += op.dy || 0;
        for (const a of c.arrows) { a.x1 += op.dx || 0; a.y1 += op.dy || 0; a.x2 += op.dx || 0; a.y2 += op.dy || 0; }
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
    } else if (kind === 'add_arrow') {
      const id = `arr_${c.nextArrId}`;
      added.push({ x1: op.x1 ?? 0, y1: op.y1 ?? 0, x2: op.x2 ?? 42, y2: op.y2 ?? 0, order: 1, stereo: 0 });
      message = `Added ${op.kind || 'straight'} arrow`;
      if (mutate) {
        c.nextArrId++;
        c.arrows.push({ id, kind: op.kind || 'straight', x1: op.x1 ?? 0, y1: op.y1 ?? 0, x2: op.x2 ?? 42, y2: op.y2 ?? 0, color: '#0f1116', above: op.above ?? null, below: op.below ?? null });
        created = { arrow_ids: [id] };
      }
    } else if (kind === 'add_text_box') {
      const id = `txt_${c.nextTxtId}`;
      message = `Added text box`;
      if (mutate) {
        c.nextTxtId++;
        c.textBoxes.push({ id, x: op.x ?? 0, y: op.y ?? 0, markup: op.markup || 'Label', font_size_pt: op.font_size_pt || 10, color: null, bg_fill_hex: null });
        created = { text_ids: [id] };
      }
    } else if (kind === 'add_shape') {
      const id = `shp_${c.nextShpId}`;
      message = `Added ${op.shape || 'callout_box'}`;
      if (mutate) {
        c.nextShpId++;
        c.shapes.push({ id, shape: op.shape || 'callout_box', x1: op.x1 ?? -20, y1: op.y1 ?? -20, x2: op.x2 ?? 60, y2: op.y2 ?? 40, title: op.title ?? null, stroke_hex: '#c81e32', fill_hex: op.shape === 'header_bar' ? '#2563eb' : '#dbeafe' });
        created = { shape_ids: [id] };
      }
    } else if (kind === 'add_stamp') {
      const id = `stm_${c.nextStmId}`;
      message = `Added ${op.kind || 'photo_cat_cycle'} stamp`;
      if (mutate) {
        c.nextStmId++;
        c.stamps.push({ id, kind: op.kind || 'photo_cat_cycle', x: op.x ?? 0, y: op.y ?? 0, label: null, color: '#d97706', fill_hex: '#fef3c7' });
        created = { stamp_ids: [id] };
      }
    } else if (kind === 'set_style') {
      const sel = op.selection || {};
      const patch = op.patch || {};
      message = 'Updated style';
      if (mutate) {
        for (const aid of sel.atom_ids || []) {
          const cur = c.atomStyles.get(aid) || {};
          if (patch.color !== undefined) cur.color = patch.color || null;
          if (patch.radical !== undefined) cur.radical_electrons = patch.radical ? 1 : 0;
          if (patch.radical_lobe) cur.radical_lobe = patch.radical_lobe;
          if (patch.clear_radical_lobe) cur.radical_lobe = null;
          if (patch.badge) cur.badge = patch.badge;
          if (patch.clear_badge) cur.badge = null;
          c.atomStyles.set(aid, cur);
        }
        for (const bid of sel.bond_ids || []) {
          const cur = c.bondStyles.get(bid) || {};
          if (patch.color !== undefined) cur.color = patch.color || null;
          if (patch.bold !== undefined) cur.bold = Boolean(patch.bold);
          if (patch.dashed !== undefined) cur.dashed_highlight = Boolean(patch.dashed);
          c.bondStyles.set(bid, cur);
        }
        for (const id of sel.arrow_ids || []) {
          const a = c.arrows.find((x) => x.id === id);
          if (a) {
            if (patch.color !== undefined) a.color = patch.color || null;
            if (patch.arrow_kind) a.kind = patch.arrow_kind;
            if (patch.above !== undefined) a.above = patch.above || null;
            if (patch.below !== undefined) a.below = patch.below || null;
          }
        }
      }
    } else if (kind === 'shade_ring') {
      const id = `rf_${c.nextRfId}`;
      message = `Shaded ring ${op.fill_hex}`;
      if (mutate) {
        const existingIdx = c.ringFills.findIndex((x) => x.fill_hex === op.fill_hex);
        if (existingIdx >= 0) {
          c.ringFills.splice(existingIdx, 1);
        } else {
          c.nextRfId++;
          c.ringFills.push({ id, atom_ids: ['a_1', 'a_2', 'a_3', 'a_4', 'a_5', 'a_6'], fill_hex: op.fill_hex || '#ede9fe', opacity: 0.45 });
        }
      }
    } else if (kind === 'duplicate_selection' || kind === 'paste_fragment') {
      message = kind === 'duplicate_selection' ? 'Duplicated selection' : 'Pasted fragment';
      if (mutate) {
        const dx = op.dx || 18, dy = op.dy || 12;
        c.extraBonds.push({ x1: dx, y1: dy, x2: dx + r, y2: dy, order: 1, stereo: 0 });
      }
    } else if (kind === 'align_selection') {
      message = `Aligned (${op.mode || 'center_y'})`;
      if (mutate) {
        for (const a of c.arrows) { a.y1 = 0; a.y2 = 0; }
      }
    } else if (kind === 'rotate_selection') {
      message = `Rotated selection ${op.angle_deg ?? 0}°`;
      if (mutate) {
        c.offsetX += 1;
      }
    } else if (kind === 'flip_selection') {
      message = `Flipped selection (${op.axis || 'horizontal'})`;
      if (mutate) {
        if (op.axis === 'vertical') c.flipY *= -1;
        else c.flipX *= -1;
      }
    } else if (kind === 'set_arrow_geometry') {
      message = `Updated arrow ${op.id}`;
      if (mutate) {
        const a = c.arrows.find((x) => x.id === op.id);
        if (a) {
          a.x1 = op.start_x; a.y1 = op.start_y;
          a.x2 = op.end_x; a.y2 = op.end_y;
          if (op.control_x != null && op.control_y != null) {
            a.cx = op.control_x; a.cy = op.control_y;
          }
        }
      }
    } else if (kind === 'flip_arrow_bow') {
      message = `Flipped bow on ${op.id}`;
      if (mutate) {
        const a = c.arrows.find((x) => x.id === op.id);
        if (a) {
          const mx = (a.x1 + a.x2) / 2, my = (a.y1 + a.y2) / 2;
          const cx = a.cx ?? mx, cy = a.cy ?? (my - 12);
          a.cx = 2 * mx - cx;
          a.cy = 2 * my - cy;
        }
      }
    } else if (kind === 'set_shape_geometry') {
      message = `Resized shape ${op.id}`;
      if (mutate) {
        const s = c.shapes.find((x) => x.id === op.id);
        if (s) {
          s.x1 = op.x; s.y1 = op.y; s.x2 = op.x + op.width; s.y2 = op.y + op.height;
        }
      }
    } else if (kind === 'set_stamp_scale') {
      message = `Scaled stamp ${op.id}`;
      if (mutate) {
        const s = c.stamps.find((x) => x.id === op.id);
        if (s) s.scale = op.scale ?? 1;
      }
    } else if (kind === 'clean_up_selection') {
      message = 'Cleaned up selection 2D';
      if (mutate) {
        c.offsetX += 0.5;
      }
    }

    if (mutate) {
      c.mutations.push(kind);
      mock.dirty = true;
    }
    return { added, removed, new_atoms: newAtoms, removed_atoms: removedAtoms, message, created };
  }

  // ---- NMR1 min-max envelope encoder (port of buildPreviewNmr1Buffer) ------
  function buildNmr1(req) {
    const numBins = Math.max(128, Math.min(4096, Math.round(req.num_bins)));
    const buf = new ArrayBuffer(NMR1_HEADER_BYTES + numBins * 8);
    const v = new DataView(buf);
    const out = new Float32Array(buf, NMR1_HEADER_BYTES, numBins * 2);
    const refShift = (req.solvent_ref_ppm ?? 7.26) - 7.26;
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
    let flags = req.solvent_ref_ppm != null ? NMR1_FLAG_SOLVENT_REFERENCED : 0;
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
  const editReceipt = (c, message, created = null) => {
    const counts = compoundAtomBondCounts(c);
    const out = { ok: true, message, elapsed_ms: 0.35, atoms: counts.atoms, bonds: counts.bonds, properties: compoundProps(c) };
    if (created) out.created = created;
    return out;
  };

  const spectraDto = (folderPath) => ({
    loaded_path: folderPath,
    name: String(folderPath).split('/').pop() || 'Bruker 1D',
    nucleus: /13C|DEPT/i.test(String(folderPath)) ? '13C' : '1H',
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
    manual_shift_delta_ppm: 0,
    lb_hz: 0.35,
    zf_factor: 2,
  });

  const GEOMETRY = /^(bond\.(sprout|merge|fuse_ring|delete)|atom\.(sprout|delete|set_element|set_superatom)|structure\.(cleanup_2d|clear|flip)|tool\.|draw\.(place|add|erase|text|chain|ring))/;

  const handlers = {
    get_runtime_status: () => ({
      app_name: 'BondSmith', version: '0.4.0-e2e', promotion_status: 'native_mac_os26_plus', low_power_mode: false, rdkit_ready: true,
      linux_guard: { platform: 'macos', effective_mode: 'auto', crash_sentinel_stepped_down: false, notice: null },
    }),
    list_dev_bmrb_fixtures: () => [
      { id: 'bmse000427_1H', label: 'bmse000427 · ¹H (CC0 BMRB)', path: 'tests/oracle/fixtures/bmrb/bmse000427_1H' },
      { id: 'bmse000001_13C', label: 'bmse000001 · ¹³C (CC0 BMRB)', path: 'tests/oracle/fixtures/bmrb/bmse000001_13C' },
      { id: 'bmse012583_1H_baseopt', label: 'bmse012583 · ¹H baseopt DIGMOD=3', path: 'tests/oracle/fixtures/bmrb/bmse012583_1H_baseopt' },
      { id: 'bmse000427_DEPT135', label: 'bmse000427 · DEPT-135 (WingSymmetry)', path: 'tests/oracle/fixtures/bmrb/bmse000427_DEPT135' },
    ],
    draw_get_scene_binary: (a) => buildBsds(a.styleId || mock.styleId),
    draw_get_scene_json: () => buildSceneJson(activeCompound()),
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
      if (act.startsWith('bond.set_order.') && a.targetId) {
        const ordName = act.slice('bond.set_order.'.length);
        const ordVal = ordName === 'double' ? 2 : ordName === 'triple' ? 3 : ordName === 'quadruple' ? 4 : 1;
        c.undoStack.push(snapshotCompound(c));
        c.redoStack = [];
        c.bondOrders.set(a.targetId, ordVal);
        c.mutations.push(act);
        mock.dirty = true;
        return editReceipt(c, `Set ${a.targetId} to ${ordName} bond`);
      }
      if ((act === 'bond.set_style.solid_wedge' || act === 'bond.set_style.hashed_wedge') && a.targetId) {
        const st = act.endsWith('solid_wedge') ? 'solid_wedge' : 'hashed_wedge';
        c.undoStack.push(snapshotCompound(c));
        c.redoStack = [];
        c.bondStereos.set(a.targetId, st);
        c.mutations.push(act);
        mock.dirty = true;
        return editReceipt(c, `Set ${a.targetId} to ${st.replace('_', ' ')}`);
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
      return editReceipt(c, res.message, res.created);
    },
    draw_preview_edit: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, a.op, false);
      return { added: res.added, removed: res.removed, new_atoms: res.new_atoms, removed_atoms: res.removed_atoms, message: res.message };
    },
    draw_refresh_properties: () => compoundProps(activeCompound()),
    draw_validate_structure: () => buildLintReport(activeCompound()),
    draw_apply_lint_fix: (a) => {
      const c = activeCompound();
      c.undoStack.push(snapshotCompound(c));
      c.redoStack = [];
      const code = String(a.code || '');
      const warningId = String(a.warningId || '');
      const atomIds = Array.isArray(a.atomIds) ? a.atomIds : [];
      const bondIds = Array.isArray(a.bondIds) ? a.bondIds : [];

      if (code === 'WEDGE_ON_SP2' || code === 'REVERSED_WEDGE' || warningId.startsWith('stereo:')) {
        for (const bid of bondIds) {
          c.bondStereos.delete(bid);
          const m = /^b_(\d+)$/.exec(bid);
          if (m) {
            const idx = Number(m[1]) - 20;
            if (idx >= 0 && c.extraBonds[idx]) c.extraBonds[idx].stereo = 0;
          }
        }
        mock.dirty = true;
        return editReceipt(c, 'Cleared invalid stereo wedge · ⌘Z to undo');
      }
      if (code === 'VALENCE_EXCEEDED' || warningId.startsWith('valence:')) {
        const aid = atomIds[0];
        if (aid) {
          c.extraBonds = c.extraBonds.filter((eb) => eb.fromAtomId !== aid);
          for (const [bid, aId, bId] of BASE_ASPIRIN_BONDS) {
            if ((aId === aid || bId === aid) && (c.bondOrders.get(bid) ?? 0) > 1) {
              c.bondOrders.set(bid, 1);
            }
          }
        }
        mock.dirty = true;
        return editReceipt(c, 'Fixed excess valence · ⌘Z to undo');
      }
      if (code === 'OVERLAPPING_ATOMS' || warningId.startsWith('geom:')) {
        for (const bid of bondIds) {
          const m = /^b_(\d+)$/.exec(bid);
          if (m) {
            const idx = Number(m[1]) - 20;
            if (idx >= 0 && c.extraBonds[idx]) {
              c.extraBonds[idx].x2 += 14.4;
              c.extraBonds[idx].y2 += 8.0;
            }
          }
        }
        mock.dirty = true;
        return editReceipt(c, 'Separated overlapping atoms · ⌘Z to undo');
      }
      mock.dirty = true;
      return editReceipt(c, `Applied fix for ${code || warningId} · ⌘Z to undo`);
    },
    clipboard_copy: (a) => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) {
        throw new Error('Canvas is empty: nothing to copy');
      }
      return receipt(`Clipboard profile ${a.profile} written`);
    },

    // ---- Scheme commands ---------------------------------------------------
    scheme_list_templates: () => SCHEME_TEMPLATES,
    scheme_insert_template: (a) => {
      const tmpl = SCHEME_TEMPLATES.find((t) => t.id === a.templateId) || SCHEME_TEMPLATES[0];
      const num = mock.nextCompoundNum++;
      const id = `cmpd_${String(num).padStart(3, '0')}`;
      const c = makeCompound(id, `${tmpl.label} Scheme`, false);
      c.shapes.push({ id: 'shp_1', shape: 'callout_box', x1: -28, y1: -50, x2: 158, y2: 52, title: tmpl.label, stroke_hex: '#c81e32', fill_hex: '#dbeafe' });
      c.arrows.push({ id: 'arr_1', kind: 'straight', x1: 54, y1: 2, x2: 112, y2: 2, color: '#2563eb', above: 'Ir(ppy)3', below: 'MeCN, 450 nm' });
      c.stamps.push({ id: 'stm_1', kind: 'lightbulb_hv', x: 83, y: -27, label: 'hν', color: '#d97706', fill_hex: '#fef3c7' });
      c.ringFills.push({ id: 'rf_1', atom_ids: ['a_1', 'a_2', 'a_3', 'a_4', 'a_5', 'a_6'], fill_hex: '#ede9fe', opacity: 0.45 });
      c.atomStyles.set('a_1', { color: '#7c3aed', badge: { radius_pt: 5.5, fill_hex: '#10b981', label: 'PG', label_color_hex: '#ffffff' } });
      c.textBoxes.push({ id: 'txt_1', x: 118, y: 6, markup: '94%', font_size_pt: 10, color: '#0f766e', bg_fill_hex: null });
      c.nextArrId = 2; c.nextShpId = 2; c.nextStmId = 2; c.nextRfId = 2; c.nextTxtId = 2;
      mock.compounds.push(c);
      mock.activeId = id;
      return buildStudyState(`Inserted ${tmpl.label} template`);
    },
    scheme_align: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, { op: 'align_selection', selection: a.selection, mode: a.mode }, true);
      return editReceipt(c, res.message);
    },
    scheme_copy_selection: (a) => {
      mock.copiedFragment = a.selection || {};
      return receipt('Copied selection fragment');
    },

    // ---- BYO AI, MCP Hub & Auto-Update commands ----------------------------
    ai_detect_providers: () => ({
      settings: { ...mock.aiSettings },
      providers: [
        { kind: 'claude_cli', name: 'Claude Subscription CLI', available: true, mode: 'subscription_cli', detail: 'Local claude CLI detected', models: [] },
        { kind: 'codex_cli', name: 'ChatGPT / Codex CLI', available: false, mode: 'subscription_cli', detail: 'codex CLI not found', models: [] },
        { kind: 'gemini_cli', name: 'Gemini CLI', available: false, mode: 'subscription_cli', detail: 'gemini CLI not found', models: [] },
        { kind: 'ollama_local', name: 'Ollama (Local Offline)', available: true, mode: 'local_server', detail: '127.0.0.1:11434 (2 models)', models: ['llama3.2', 'qwen2.5'] },
        { kind: 'anthropic_api', name: 'Anthropic API', available: Boolean(mock.aiSettings.anthropic_key_redacted), mode: 'api_key', detail: 'Your own API key, direct HTTPS', models: ['claude-sonnet-4-6'] },
        { kind: 'open_ai_compatible_api', name: 'OpenAI / OpenRouter / Custom', available: Boolean(mock.aiSettings.openai_key_redacted), mode: 'api_key', detail: 'Any OpenAI-compatible endpoint', models: ['gpt-4o'] },
        { kind: 'gemini_api', name: 'Google Gemini API', available: Boolean(mock.aiSettings.gemini_key_redacted), mode: 'api_key', detail: 'Your own API key, direct HTTPS', models: ['gemini-2.5-pro'] },
      ],
      settings_note: null,
    }),
    ai_save_settings: (a) => {
      const r = a.req || a || {};
      const p = r.provider || mock.aiSettings.active_provider;
      mock.aiSettings.active_provider = p;
      const redact = (k) => (k ? `****${String(k).slice(-4)}` : null);
      if (p === 'anthropic_api') {
        if (r.model) mock.aiSettings.anthropic_model = r.model;
        if (r.api_key) mock.aiSettings.anthropic_key_redacted = redact(r.api_key);
        else if (r.clear_api_key) mock.aiSettings.anthropic_key_redacted = null;
      } else if (p === 'open_ai_compatible_api') {
        if (r.model) mock.aiSettings.openai_model = r.model;
        if (r.base_url) mock.aiSettings.openai_base_url = r.base_url;
        if (r.api_key) mock.aiSettings.openai_key_redacted = redact(r.api_key);
        else if (r.clear_api_key) mock.aiSettings.openai_key_redacted = null;
      } else if (p === 'gemini_api') {
        if (r.model) mock.aiSettings.gemini_model = r.model;
        if (r.api_key) mock.aiSettings.gemini_key_redacted = redact(r.api_key);
        else if (r.clear_api_key) mock.aiSettings.gemini_key_redacted = null;
      } else if (p === 'ollama_local') {
        if (r.model) mock.aiSettings.ollama_model = r.model;
        if (r.base_url) mock.aiSettings.ollama_base_url = r.base_url;
      } else if (p === 'claude_cli') {
        mock.aiSettings.claude_cli_model = r.model || null;
      }
      return { ...mock.aiSettings };
    },
    ai_chat: (a) => {
      const r = a.req || a || {};
      void r.prompt;
      const c = activeCompound();
      applyStructuredEdit(c, { op: 'stamp_ring', ring: 'benzene', x: 136, y: 2 }, true);
      applyStructuredEdit(c, { op: 'add_stamp', kind: 'radical_dot', x: 136, y: -24 }, true);
      return {
        assistant_text: 'Built the requested photoredox reaction scheme on the canvas.',
        tool_calls: [{ name: 'build_reaction_scheme', summary: 'Added product ring, catalytic arrow, and callout frame', ok: true }],
        scene_changed: true,
        provider_label: 'Claude Subscription CLI',
        model: 'default',
        scene_note: null,
      };
    },
    mcp_get_hub_info: () => ({
      binary_path: '/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp',
      binary_found: true,
      live_bridge_enabled: mock.liveBridgeEnabled,
      live_bridge_port: mock.liveBridgePort,
      snippets: [
        { client: 'claude_desktop', display_name: 'Claude Desktop', format: 'json', config_path_hint: '~/Library/Application Support/Claude/claude_desktop_config.json', snippet: '{ "mcpServers": { "bondsmith": { "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp" } } }' },
        { client: 'claude_code', display_name: 'Claude Code', format: 'shell', config_path_hint: 'Run in terminal', snippet: 'claude mcp add bondsmith -- /Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp' },
        { client: 'cursor', display_name: 'Cursor', format: 'json', config_path_hint: '~/.cursor/mcp.json', snippet: '{ "mcpServers": { "bondsmith": { "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp" } } }' },
        { client: 'open_ai_codex', display_name: 'OpenAI Codex', format: 'toml', config_path_hint: '~/.codex/config.toml', snippet: '[mcp_servers.bondsmith]\ncommand = "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp"' },
        { client: 'gemini_cli', display_name: 'Gemini CLI', format: 'json', config_path_hint: '~/.gemini/settings.json', snippet: '{ "mcpServers": { "bondsmith": { "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp" } } }' },
        { client: 'vs_code_windsurf', display_name: 'VS Code', format: 'json', config_path_hint: '.vscode/mcp.json', snippet: '{ "servers": { "bondsmith": { "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp" } } }' },
        { client: 'windsurf', display_name: 'Windsurf', format: 'json', config_path_hint: '~/.codeium/windsurf/mcp_config.json', snippet: '{ "mcpServers": { "bondsmith": { "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp" } } }' },
      ],
    }),
    mcp_install_client_config: (a) => {
      const cid = a.req?.client_id || a.client_id || 'claude_desktop';
      const path = cid === 'cursor'
        ? '~/.cursor/mcp.json'
        : '~/Library/Application Support/Claude/claude_desktop_config.json';
      return { path, backup_path: `${path}.bak`, installed: true };
    },
    mcp_toggle_live_bridge: (a) => {
      const enabled = Boolean(a.req !== undefined ? a.req.enabled : a.enabled);
      mock.liveBridgeEnabled = enabled;
      mock.liveBridgePort = mock.liveBridgeEnabled ? 48291 : null;
      return { enabled: mock.liveBridgeEnabled, port: mock.liveBridgePort };
    },
    app_check_update: () => ({
      current_version: '0.4.0',
      latest_version: '0.4.0',
      update_available: false,
      release_url: 'https://github.com/jameshyojaelee/BondSmith/releases',
      download_url: null,
      sha256sums_url: null,
      asset_name: null,
      release_notes: '',
      status: 'up_to_date',
    }),
    app_open_releases_page: () => null,
    app_open_guide_book: () => null,
    app_download_and_open_update: (a) => {
      const r = a.req || a || {};
      return {
        path: `/tmp/${r.asset_name || 'BondSmith.dmg'}`,
        sha256: 'a'.repeat(64),
        verified: true,
        opened: true,
      };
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
      mock.dirty = false;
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
      mock.dirty = false;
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
    spectra_import_path: (a) => {
      const folderPath = String(a.path || 'tests/oracle/fixtures/bmrb/bmse000427_1H');
      mock.spectra = spectraDto(folderPath);
      return {
        ...mock.spectra,
        experiments: [
          {
            id: '1',
            label: `1 · ${mock.spectra.nucleus} ${mock.spectra.name}`,
            path: folderPath,
            nucleus: mock.spectra.nucleus,
          },
        ],
      };
    },
    spectra_update_recipe: (a) => {
      if (!mock.spectra) throw new Error('No spectrum loaded');
      const r = a.req || {};
      for (const k of ['ph0_deg', 'ph1_deg', 'pivot_ppm', 'arpls_enabled', 'arpls_log10_lambda', 'lb_hz', 'zf_factor']) {
        if (k in r && r[k] !== undefined && r[k] !== null) mock.spectra[k] = r[k];
      }
      if (r.auto_reference) {
        mock.spectra.solvent = 'D2O';
        mock.spectra.solvent_ref_ppm = 4.79;
        mock.spectra.solvent_ref_matched = true;
      }
      if (typeof r.manual_shift_delta_ppm === 'number') {
        const prevDelta = mock.spectra.manual_shift_delta_ppm || 0;
        const diff = r.manual_shift_delta_ppm - prevDelta;
        mock.spectra.manual_shift_delta_ppm = r.manual_shift_delta_ppm;
        mock.spectra.offset_ppm += diff;
        mock.spectra.ppm_left += diff;
        mock.spectra.ppm_right += diff;
        for (const m of mock.multiplets) {
          m.ppm_center += diff;
          m.ppm_high += diff;
          m.ppm_low += diff;
        }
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
    document_save: (a) => { mock.dirty = false; return receipt(`Saved ${a.path}`); },
    document_open: () => { mock.dirty = false; return compoundProps(activeCompound()); },
    document_is_dirty: () => mock.dirty,
    document_mark_clean: () => { mock.dirty = false; return null; },
    app_consume_pending_open_paths: () => [],
    draw_insert_smiles: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, { op: 'stamp_ring', ring: 'benzene', x: a.xPt ?? 60, y: a.yPt ?? 0 }, true);
      return editReceipt(c, `Inserted SMILES ${a.smiles || ''}`, res.created);
    },
    draw_smart_paste: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, { op: 'paste_fragment', dx: a.xPt ?? 18, dy: a.yPt ?? 14 }, true);
      return editReceipt(c, 'Smart pasted fragment', res.created);
    },
    draw_import_file: (a) => {
      const c = activeCompound();
      const res = applyStructuredEdit(c, { op: 'stamp_ring', ring: 'benzene', x: 50, y: 0 }, true);
      return editReceipt(c, `Imported ${a.path || 'file'}`, res.created);
    },
    export_structure_with_options: (a) =>
      receipt(`Exported ${String(a.format || 'svg').toUpperCase()} (${a.transparentBg ? 'transparent' : 'white'}, ${a.outlineText ? 'outlined' : 'editable'}, ${a.dpi || 600} dpi)`),
    export_open_in_figsmith: () => receipt('Sent editable SVG to FigSmith'),

    // ---- v0.3 Spectra Multiplets & Experimental ----------------------------
    spectra_analyze_multiplets: (a) => {
      const scale = a.expectedTotalH ? Number(a.expectedTotalH) / 8.0 : 1.0;
      mock.multiplets = [
        { id: 'M1', label: 'M1', k_start: 100, k_end: 140, ppm_center: 11.35, ppm_high: 11.55, ppm_low: 11.15, raw_area: 1.0, normalized_h: 1.0 * scale, lines_hz: [5673.2], multiplicity: 's', j_hz: [] },
        { id: 'M2', label: 'M2', k_start: 300, k_end: 340, ppm_center: 8.10, ppm_high: 8.18, ppm_low: 8.02, raw_area: 1.0, normalized_h: 1.0 * scale, lines_hz: [4052.1, 4044.3], multiplicity: 'dd', j_hz: [7.8, 1.6] },
        { id: 'M3', label: 'M3', k_start: 400, k_end: 440, ppm_center: 7.61, ppm_high: 7.69, ppm_low: 7.53, raw_area: 1.0, normalized_h: 1.0 * scale, lines_hz: [3809.0, 3801.2, 3793.4], multiplicity: 'td', j_hz: [7.8, 1.6] },
        { id: 'M4', label: 'M4', k_start: 500, k_end: 540, ppm_center: 7.13, ppm_high: 7.21, ppm_low: 7.05, raw_area: 2.0, normalized_h: 2.0 * scale, lines_hz: [3568.5, 3560.5], multiplicity: 'dd', j_hz: [8.0, 1.2] },
        { id: 'M5', label: 'M5', k_start: 800, k_end: 840, ppm_center: 2.35, ppm_high: 2.43, ppm_low: 2.27, raw_area: 3.0, normalized_h: 3.0 * scale, lines_hz: [1174.6], multiplicity: 's', j_hz: [] },
      ];
      mock.nextMultipletNum = 6;
      return mock.multiplets.map((m) => ({ ...m }));
    },
    spectra_get_multiplets: () => mock.multiplets.map((m) => ({ ...m })),
    spectra_add_integral_region: (a) => {
      const hi = Number(a.ppmHigh ?? 4.0);
      const lo = Number(a.ppmLow ?? 3.5);
      const id = `M${mock.nextMultipletNum++}`;
      mock.multiplets.push({
        id,
        label: id,
        k_start: 600,
        k_end: 640,
        ppm_center: (hi + lo) / 2,
        ppm_high: Math.max(hi, lo),
        ppm_low: Math.min(hi, lo),
        raw_area: 1.0,
        normalized_h: 1.0,
        lines_hz: [((hi + lo) / 2) * 500],
        multiplicity: 'm',
        j_hz: [],
      });
      return mock.multiplets.map((m) => ({ ...m }));
    },
    spectra_delete_multiplet: (a) => {
      mock.multiplets = mock.multiplets.filter((m) => m.id !== a.id);
      return mock.multiplets.map((m) => ({ ...m }));
    },
    spectra_calibrate_integral: (a) => {
      const target = mock.multiplets.find((m) => m.id === a.id);
      const refH = Number(a.referenceH ?? 1.0);
      if (target && target.raw_area > 0) {
        const factor = refH / target.raw_area;
        for (const m of mock.multiplets) m.normalized_h = Number((m.raw_area * factor).toFixed(2));
      }
      return mock.multiplets.map((m) => ({ ...m }));
    },
    spectra_draft_experimental: (a) => {
      const st = String(a.style || 'acs');
      const text =
        st === 'rsc'
          ? 'δH (500 MHz, D2O) 8.10 (1H, dd, J 7.8, 1.6 Hz), 7.61 (1H, td, J 7.8, 1.6 Hz), 2.35 (3H, s).'
          : st === 'nature'
            ? '1H NMR (500 MHz, D2O): δ 8.10 (dd, J = 7.8, 1.6 Hz, 1H), 7.61 (td, J = 7.8, 1.6 Hz, 1H), 2.35 (s, 3H).'
            : '1H NMR (500 MHz, D2O) δ 8.10 (dd, J = 7.8, 1.6 Hz, 1H), 7.61 (td, J = 7.8, 1.6 Hz, 1H), 2.35 (s, 3H).';
      if (a.copyToClipboard) {
        mock.lastCopiedExperimental = text;
      }
      return text;
    },
    spectra_export_figure: (a) =>
      receipt(`Exported spectrum ${String(a.format || 'svg').toUpperCase()}`),

    // ---- v0.3 Assignment Links --------------------------------------------
    assign_list_links: () => mock.assignLinks.map((l) => ({ ...l })),
    assign_create_link: (a) => {
      const id = `lnk_${mock.nextAssignNum++}`;
      mock.assignLinks = mock.assignLinks.filter((l) => !(l.atom_id === a.atomId && l.multiplet_id === a.multipletId));
      mock.assignLinks.push({
        id,
        atom_id: a.atomId,
        multiplet_id: a.multipletId,
        h_slot: a.hSlot || 'All',
        compound_id: mock.activeId,
        spectrum_id: 'spec_1',
        provenance: 'manual',
        confidence: 1.0,
      });
      mock.dirty = true;
      return mock.assignLinks.map((l) => ({ ...l }));
    },
    assign_delete_link: (a) => {
      mock.assignLinks = mock.assignLinks.filter((l) => l.id !== a.id);
      return mock.assignLinks.map((l) => ({ ...l }));
    },

    // ---- v0.3 Streaming AI, Model Picker, Connection Test & Selection -----
    ai_chat_stream: (a) => {
      const reqId = a.requestId || 'req_mock';
      const msgs = Array.isArray(a.messages) ? a.messages : [];
      const lastUser = msgs.length > 0 ? String(msgs[msgs.length - 1]?.content || '') : '';
      const isLintReview = /Structure Check|validate_structure|WEDGE_ON_SP2|VALENCE_EXCEEDED/i.test(lastUser);
      return new Promise((resolve) => {
        setTimeout(() => {
          if (mock.cancelledAiRequests.has(reqId)) {
            resolve({
              assistant_text: 'Stopped by user.',
              tool_calls: [],
              scene_changed: false,
              provider_label: 'Claude Subscription CLI',
              model: 'default',
              scene_note: null,
              cancelled: true,
            });
            return;
          }
          const toolName = isLintReview ? 'validate_structure' : 'build_reaction_scheme';
          const toolSummary = isLintReview
            ? 'Validated active structure and reviewed stereochemistry/valence warnings'
            : 'Added product ring, catalytic arrow, and callout frame';
          window.__mockEmit('bondsmith://ai-stream', { request_id: reqId, kind: 'tool_start', name: toolName });
          setTimeout(() => {
            if (mock.cancelledAiRequests.has(reqId)) {
              resolve({
                assistant_text: 'Stopped by user.',
                tool_calls: [],
                scene_changed: false,
                provider_label: 'Claude Subscription CLI',
                model: 'default',
                scene_note: null,
                cancelled: true,
              });
              return;
            }
            window.__mockEmit('bondsmith://ai-stream', { request_id: reqId, kind: 'tool_finish', name: toolName, summary: toolSummary });
            const part1 = isLintReview ? 'Reviewed structure warnings: ' : 'Built the requested ';
            const part2 = isLintReview
              ? 'stereo wedges should only be placed on single bonds at sp3 stereocenters; click Fix to clear.'
              : 'photoredox reaction scheme on the canvas.';
            window.__mockEmit('bondsmith://ai-stream', { request_id: reqId, kind: 'delta', text: part1 });
            setTimeout(() => {
              if (mock.cancelledAiRequests.has(reqId)) {
                resolve({
                  assistant_text: `${part1}(stopped)`,
                  tool_calls: [],
                  scene_changed: false,
                  provider_label: 'Claude Subscription CLI',
                  model: 'default',
                  scene_note: null,
                  cancelled: true,
                });
                return;
              }
              window.__mockEmit('bondsmith://ai-stream', { request_id: reqId, kind: 'delta', text: part2 });
              window.__mockEmit('bondsmith://ai-stream', { request_id: reqId, kind: 'done' });
              if (!isLintReview) {
                const c = activeCompound();
                applyStructuredEdit(c, { op: 'stamp_ring', ring: 'benzene', x: 136, y: 2 }, true);
                applyStructuredEdit(c, { op: 'add_stamp', kind: 'radical_dot', x: 136, y: -24 }, true);
              }
              resolve({
                assistant_text: part1 + part2,
                tool_calls: [{ name: toolName, summary: toolSummary, ok: true }],
                scene_changed: !isLintReview,
                provider_label: 'Claude Subscription CLI',
                model: 'default',
                scene_note: null,
                cancelled: false,
              });
            }, 35);
          }, 35);
        }, 25);
      });
    },
    ai_chat_cancel: (a) => {
      if (a.requestId) mock.cancelledAiRequests.add(a.requestId);
      return true;
    },
    ai_list_models: () => [
      { id: 'claude-sonnet-4-6', label: 'Claude Sonnet 4.6', supports_vision: true, local: false },
      { id: 'gemini-2.5-pro', label: 'Gemini 2.5 Pro', supports_vision: true, local: false },
      { id: 'llama3.2', label: 'Llama 3.2 (Ollama)', supports_vision: false, local: true },
    ],
    ai_test_connection: () => ({
      ok: true,
      latency_ms: 42.5,
      summary: 'Connected to local provider',
      detected_version: '1.2.0',
      models: [
        { id: 'claude-sonnet-4-6', label: 'Claude Sonnet 4.6', supports_vision: true, local: false },
        { id: 'llama3.2', label: 'Llama 3.2 (Ollama)', supports_vision: false, local: true },
      ],
    }),
    ai_update_selection: (a) => {
      mock.aiSelection = Array.isArray(a.selectionIds) ? a.selectionIds : [];
      return null;
    },

    // ---- v0.4 Name/CAS Search, Templates, Quick Insert ---------------------
    chem_search_names: (a) => {
      const q = String(a.query || '').trim().toLowerCase();
      const lim = Math.max(1, Number(a.limit || 20));
      const catalog = [
        {
          id: 'chem-aspirin',
          name: 'Aspirin',
          smiles: 'CC(=O)Oc1ccccc1C(=O)O',
          cas: '50-78-2',
          category: 'Drug',
          formula: 'C9H8O4',
          mw: 180.159,
          aliases: ['acetylsalicylic acid', '2-acetoxybenzoic acid', 'asa'],
        },
        {
          id: 'chem-ibuprofen',
          name: '(S)-Ibuprofen',
          smiles: 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O',
          cas: '51146-56-6',
          category: 'Drug',
          formula: 'C13H18O2',
          mw: 206.285,
          aliases: ['ibuprofen', 'dexibuprofen', '15687-27-1', 'advil'],
        },
        {
          id: 'chem-caffeine',
          name: 'Caffeine',
          smiles: 'Cn1cnc2c1c(=O)n(C)c(=O)n2C',
          cas: '58-08-2',
          category: 'Drug',
          formula: 'C8H10N4O2',
          mw: 194.194,
          aliases: ['1,3,7-trimethylxanthine', 'theine'],
        },
        {
          id: 'chem-4-bromoanisole',
          name: '4-Bromoanisole',
          smiles: 'COc1ccc(Br)cc1',
          cas: '104-92-7',
          category: 'Reagent',
          formula: 'C7H7BrO',
          mw: 187.034,
          aliases: ['1-bromo-4-methoxybenzene', 'p-bromoanisole'],
        },
        {
          id: 'chem-phenylboronic-acid',
          name: 'Phenylboronic acid',
          smiles: 'OB(O)c1ccccc1',
          cas: '98-80-6',
          category: 'Reagent',
          formula: 'C6H7BO2',
          mw: 121.93,
          aliases: ['benzeneboronic acid', 'phb(oh)2'],
        },
        {
          id: 'chem-4-methoxybiphenyl',
          name: '4-Methoxybiphenyl',
          smiles: 'COc1ccc(-c2ccccc2)cc1',
          cas: '613-37-6',
          category: 'IUPAC',
          formula: 'C13H12O',
          mw: 184.238,
          aliases: ['p-methoxybiphenyl'],
        },
        {
          id: 'chem-acetaminophen',
          name: 'Acetaminophen',
          smiles: 'CC(=O)Nc1ccc(O)cc1',
          cas: '103-90-2',
          category: 'Drug',
          formula: 'C8H9NO2',
          mw: 151.163,
          aliases: ['paracetamol', 'tylenol'],
        },
        {
          id: 'chem-phenylacetaldehyde',
          name: 'Phenylacetaldehyde',
          smiles: 'O=CCc1ccccc1',
          cas: '122-78-1',
          category: 'Reagent',
          formula: 'C8H8O',
          mw: 120.151,
          aliases: ['2-phenylacetaldehyde'],
        },
        {
          id: 'chem-paclitaxel',
          name: 'Paclitaxel',
          smiles: 'CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C',
          cas: '33069-62-4',
          category: 'Drug',
          formula: 'C47H51NO14',
          mw: 853.918,
          aliases: ['taxol'],
        },
        {
          id: 'chem-l-alanine',
          name: 'L-Alanine',
          smiles: 'C[C@H](N)C(=O)O',
          cas: '56-41-7',
          category: 'Amino Acid',
          formula: 'C3H7NO2',
          mw: 89.094,
          aliases: ['alanine', 'ala'],
        },
        {
          id: 'chem-thf',
          name: 'Tetrahydrofuran',
          smiles: 'C1CCOC1',
          cas: '109-99-9',
          category: 'Solvent',
          formula: 'C4H8O',
          mw: 72.107,
          aliases: ['thf', 'oxolane'],
        },
      ];
      if (!q) return catalog.slice(0, lim);
      return catalog
        .filter(
          (item) =>
            item.name.toLowerCase().includes(q) ||
            (item.cas && item.cas.toLowerCase().includes(q)) ||
            (item.formula && item.formula.toLowerCase().includes(q)) ||
            item.smiles.toLowerCase().includes(q) ||
            item.aliases.some((al) => al.toLowerCase().includes(q)),
        )
        .slice(0, lim);
    },
    chem_resolve_name: (a) => {
      const q = String(a.query || '').trim();
      if (!q) return null;
      const ql = q.toLowerCase();
      const hits = handlers.chem_search_names({ query: q, limit: 5 });
      const exact = hits.find(
        (h) =>
          h.name.toLowerCase() === ql ||
          (h.cas && h.cas.toLowerCase() === ql) ||
          (h.aliases && h.aliases.some((al) => al.toLowerCase() === ql)),
      ) || hits[0];
      if (exact) {
        return {
          name: exact.name,
          smiles: exact.smiles,
          cas: exact.cas ?? null,
          category: exact.category,
          formula: exact.formula ?? null,
          mw: exact.mw ?? null,
          source: 'offline_curated',
        };
      }
      if (/^[A-Za-z0-9@+\-\[\]()=#$%\\\/.]+$/.test(q) && /[cCnNoOsSpPbBfFiI]/.test(q)) {
        return {
          name: q,
          smiles: q,
          cas: null,
          category: 'IUPAC',
          formula: null,
          mw: null,
          source: 'direct_smiles',
        };
      }
      return null;
    },
    chem_structure_to_name: () => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) return null;
      const s = String(c.smiles || '');
      if (s.includes('COc1ccc(Br)cc1')) return '1-bromo-4-methoxybenzene';
      if (s.includes('O=CCc1ccccc1')) return '2-phenylacetaldehyde';
      if (s.includes('CC(C)Cc1ccc') || s.includes('[C@H](C)C(=O)O')) return '(2S)-2-[4-(2-methylpropyl)phenyl]propanoic acid';
      if (s.includes('Cn1cnc2')) return '1,3,7-trimethylpurine-2,6-dione';
      if (c.formula === 'C47H51NO14') return 'paclitaxel';
      if (s.includes('CC(=O)Nc1ccc(O)cc1')) return 'N-(4-hydroxyphenyl)acetamide';
      return '2-acetoxybenzoic acid';
    },
    chem_list_templates: (a) => {
      const templates = [
        { id: 'pg-boc', abbr: 'Boc', name: 'tert-Butoxycarbonyl', category: 'Protecting Groups', smiles: 'CC(C)(C)OC(=O)O', formula: 'C5H9O2', description: 'Acid-labile amine protecting group' },
        { id: 'pg-fmoc', abbr: 'Fmoc', name: '9-Fluorenylmethyloxycarbonyl', category: 'Protecting Groups', smiles: 'O=C(OCC1c2ccccc2-c2ccccc12)O', formula: 'C15H11O2', description: 'Base-labile peptide protecting group' },
        { id: 'pg-cbz', abbr: 'Cbz', name: 'Benzyloxycarbonyl', category: 'Protecting Groups', smiles: 'O=C(OCc1ccccc1)O', formula: 'C8H7O2', description: 'Hydrogenolysis-labile carbamate' },
        { id: 'pg-tbs', abbr: 'TBS', name: 'tert-Butyldimethylsilyl', category: 'Protecting Groups', smiles: 'CC(C)(C)[Si](C)(C)O', formula: 'C6H15Si', description: 'Fluoride-labile alcohol silyl ether' },
        { id: 'pg-ts', abbr: 'Ts', name: 'p-Toluenesulfonyl (Tosyl)', category: 'Protecting Groups', smiles: 'Cc1ccc(S(=O)(=O)O)cc1', formula: 'C7H7O2S', description: 'Sulfonate leaving / protecting group' },
        { id: 'lig-binap', abbr: 'BINAP', name: "2,2'-Bis(diphenylphosphino)-1,1'-binaphthyl", category: 'Ligands', smiles: 'c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1', formula: 'C44H32P2', description: 'Axially chiral atropisomeric diphosphine' },
        { id: 'lig-xphos', abbr: 'XPhos', name: "2-Dicyclohexylphosphino-2',4',6'-triisopropylbiphenyl", category: 'Ligands', smiles: 'CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1', formula: 'C33H49P', description: 'Buchwald dialkylbiaryl cross-coupling ligand' },
        { id: 'lig-pph3', abbr: 'PPh3', name: 'Triphenylphosphine', category: 'Ligands', smiles: 'c1ccc(P(c2ccccc2)c2ccccc2)cc1', formula: 'C18H15P', description: 'Classic triarylphosphine ligand' },
        { id: 'ring-adamantane', abbr: 'Adamantane', name: 'Tricyclo[3.3.1.1(3,7)]decane', category: 'Bicyclics & Rings', smiles: 'C1C2CC3CC1CC(C2)C3', formula: 'C10H16', description: 'Diamondoid cage hydrocarbon' },
        { id: 'ring-bcp', abbr: 'BCP', name: 'Bicyclo[1.1.1]pentane', category: 'Bicyclics & Rings', smiles: 'C1C2CC1C2', formula: 'C5H8', description: 'Para-phenylene 3D bioisostere' },
        { id: 'aa-ala', abbr: 'L-Ala', name: 'L-Alanine', category: 'Amino Acids', smiles: 'C[C@H](N)C(=O)O', formula: 'C3H7NO2', description: 'Aliphatic proteinogenic amino acid' },
        { id: 'aa-trp', abbr: 'L-Trp', name: 'L-Tryptophan', category: 'Amino Acids', smiles: 'N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O', formula: 'C11H12N2O2', description: 'Indole-bearing aromatic amino acid' },
        { id: 'nuc-ade', abbr: 'Adenine', name: '6-Aminopurine', category: 'Nucleobases', smiles: 'Nc1ncnc2[nH]cnc12', formula: 'C5H5N5', description: 'Purine nucleobase (A)' },
        { id: 'sug-glc', abbr: 'D-Glc', name: 'β-D-Glucopyranose', category: 'Sugars', smiles: 'OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O', formula: 'C6H12O6', description: 'Hexose pyranose monosaccharide' },
        { id: 'het-indole', abbr: 'Indole', name: '1H-Indole', category: 'Heterocycles', smiles: 'c1ccc2[nH]ccc2c1', formula: 'C8H7N', description: 'Benzo-fused pyrrole scaffold' },
        { id: 'het-pyridine', abbr: 'Pyridine', name: 'Pyridine', category: 'Heterocycles', smiles: 'c1ccncc1', formula: 'C5H5N', description: '6-membered nitrogen heteroaromatic' },
      ];
      const cat = a.category ? String(a.category).trim().toLowerCase() : '';
      if (!cat || cat === 'all') return templates;
      return templates.filter((t) => t.category.toLowerCase() === cat);
    },
    chem_insert_quick: (a) => {
      const p = a.payload || a || {};
      const mode = p.mode === 'replace' ? 'replace' : 'insert';
      const c = activeCompound();
      c.undoStack.push(snapshotCompound(c));
      c.redoStack = [];
      let resolvedName = p.name || '';
      let resolvedSmiles = p.smiles || '';
      let resolvedFormula = '';
      let resolvedMw = 0;

      if (p.template_id) {
        const tpl = handlers.chem_list_templates({}).find((t) => t.id === p.template_id);
        if (tpl) {
          resolvedName = resolvedName || tpl.name;
          resolvedSmiles = resolvedSmiles || tpl.smiles;
          resolvedFormula = tpl.formula || '';
        }
      } else if (!resolvedSmiles && resolvedName) {
        const res = handlers.chem_resolve_name({ query: resolvedName });
        if (res) {
          resolvedName = res.name;
          resolvedSmiles = res.smiles;
          resolvedFormula = res.formula || '';
          resolvedMw = res.mw || 0;
        }
      } else if (resolvedSmiles) {
        const hit = handlers.chem_search_names({ query: resolvedSmiles, limit: 1 })[0];
        if (hit && hit.smiles === resolvedSmiles) {
          resolvedName = resolvedName || hit.name;
          resolvedFormula = hit.formula || '';
          resolvedMw = hit.mw || 0;
        }
      }

      if (mode === 'replace') {
        c.cleared = false;
        c.erasedAtoms.clear();
        c.erasedBonds.clear();
        c.extraBonds = [];
        c.smiles = resolvedSmiles || c.smiles || 'CC(=O)Oc1ccccc1C(=O)O';
        c.label = resolvedName || c.label;
        if (resolvedFormula) c.formula = resolvedFormula;
        if (resolvedMw > 0) {
          c.ciaaw_mw = resolvedMw;
          c.codata_exact_mass = Number((resolvedMw - 0.11).toFixed(5));
        } else if (c.smiles.includes('COc1ccc(Br)cc1')) {
          c.formula = 'C7H7BrO'; c.ciaaw_mw = 187.034; c.codata_exact_mass = 185.96803; c.inchi_key = 'XKMJYVAZNQXFBR-UHFFFAOYSA-N';
        } else if (c.smiles.includes('[C@H](C)C(=O)O')) {
          c.formula = 'C13H18O2'; c.ciaaw_mw = 206.285; c.codata_exact_mass = 206.13068; c.inchi_key = 'HEFNNWSXXWATRW-JTQLQIEISA-N';
        } else if (c.smiles.includes('Cn1cnc2')) {
          c.formula = 'C8H10N4O2'; c.ciaaw_mw = 194.194; c.codata_exact_mass = 194.08038; c.inchi_key = 'RYYVLZVUVIJVGH-UHFFFAOYSA-N';
        } else if (!c.formula) {
          c.formula = 'C9H8O4'; c.ciaaw_mw = 180.159; c.codata_exact_mass = 180.0422587;
        }
      } else {
        const r = 14.4 * styleScale(mock.styleId);
        c.extraBonds.push(...ringBonds(68, 0, 'benzene', r));
        if (c.cleared && !c.formula) {
          c.formula = resolvedFormula || 'C6H6';
          c.smiles = resolvedSmiles || 'c1ccccc1';
          c.ciaaw_mw = resolvedMw || 78.114;
          c.codata_exact_mass = resolvedMw ? Number((resolvedMw - 0.08).toFixed(5)) : 78.04695;
        }
      }
      c.mutations.push(`quick_insert:${mode}`);
      mock.dirty = true;
      const counts = compoundAtomBondCounts(c);
      const label = resolvedName || p.template_id || c.label;
      return {
        ok: true,
        message: `${mode === 'replace' ? 'Replaced with' : 'Inserted'} ${label}`,
        atoms: counts.atoms,
        bonds: counts.bonds,
        properties: compoundProps(c),
        label,
        smiles: resolvedSmiles || c.smiles,
        elapsed_ms: 0.45,
      };
    },

    // ---- v0.4 Med-Chem Descriptors & High-Res Isotope Pattern --------------
    chem_compute_descriptors: () => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) return null;
      const s = String(c.smiles || '');
      if (s.includes('[C@H](C)C(=O)O') || c.formula === 'C13H18O2') {
        return {
          clogp: 3.5,
          tpsa: 37.3,
          hbd: 1,
          hba: 2,
          rot_bonds: 4,
          fsp3: 0.54,
          qed: 0.82,
          mw: 206.285,
          lipinski_violations: 0,
          lipinski_pass: true,
          veber_pass: true,
          pka_estimates: [{ kind: 'acidic', value: 4.91, group: 'Carboxylic acid', atom_id: 'a_9' }],
          structural_alerts: [],
          iupac_name: '(2S)-2-[4-(2-methylpropyl)phenyl]propanoic acid',
        };
      }
      if (c.formula === 'C47H51NO14') {
        return {
          clogp: 3.74,
          tpsa: 221.3,
          hbd: 4,
          hba: 14,
          rot_bonds: 14,
          fsp3: 0.55,
          qed: 0.16,
          mw: 853.918,
          lipinski_violations: 2,
          lipinski_pass: false,
          veber_pass: false,
          pka_estimates: [{ kind: 'acidic', value: 11.9, group: 'Secondary alcohol', atom_id: 'a_9' }],
          structural_alerts: [
            { id: 'brenk_oxetane', family: 'Brenk', name: 'Strained oxetane ring', description: '4-membered cyclic ether motif', severity: 'info', atom_ids: ['a_10'] },
          ],
          iupac_name: 'paclitaxel',
        };
      }
      if (s.includes('Cn1cnc2') || c.formula === 'C8H10N4O2') {
        return {
          clogp: -0.07,
          tpsa: 58.4,
          hbd: 0,
          hba: 6,
          rot_bonds: 0,
          fsp3: 0.38,
          qed: 0.54,
          mw: 194.194,
          lipinski_violations: 0,
          lipinski_pass: true,
          veber_pass: true,
          pka_estimates: [{ kind: 'basic', value: 0.6, group: 'Imidazole N', atom_id: 'a_3' }],
          structural_alerts: [],
          iupac_name: '1,3,7-trimethylpurine-2,6-dione',
        };
      }
      return {
        clogp: 1.31,
        tpsa: 63.6,
        hbd: 1,
        hba: 4,
        rot_bonds: 3,
        fsp3: 0.11,
        qed: 0.55,
        mw: c.ciaaw_mw || 180.159,
        lipinski_violations: 0,
        lipinski_pass: true,
        veber_pass: true,
        pka_estimates: [{ kind: 'acidic', value: 3.49, group: 'Carboxylic acid', atom_id: 'a_9' }],
        structural_alerts: [],
        iupac_name: handlers.chem_structure_to_name(),
      };
    },
    chem_simulate_isotope: (a) => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) return null;
      const adduct = a.adduct || 'M+H';
      const exact = c.codata_exact_mass || 180.0422587;
      const offset =
        adduct === 'M+H' ? 1.0072764
          : adduct === 'M+Na' ? 22.989218
            : adduct === 'M-H' ? -1.0072764
              : 34.969402;
      const mono = exact + offset;
      const hasBr = String(c.formula || '').includes('Br');
      const isCl = adduct === 'M+Cl';
      const m2Rel = hasBr ? 97.3 : isCl ? 33.2 : 1.25;
      const m3Rel = hasBr ? 7.6 : isCl ? 3.24 : 0.11;
      const res = Number(a.resolution || 0);
      return {
        adduct,
        formula: `${c.formula || 'C9H8O4'}[${adduct}]`,
        charge: adduct === 'M-H' || adduct === 'M+Cl' ? -1 : 1,
        monoisotopic_mz: Number(mono.toFixed(4)),
        base_peak_mz: Number(mono.toFixed(4)),
        fwhm_da: res > 0 ? mono / res : 0.018,
        peaks: [
          { mz: Number(mono.toFixed(4)), rel_intensity: 100.0, probability: hasBr ? 0.468 : 0.892, nominal_offset: 0, label: 'M' },
          { mz: Number((mono + 1.0034).toFixed(4)), rel_intensity: hasBr ? 7.75 : 9.85, probability: hasBr ? 0.036 : 0.088, nominal_offset: 1, label: 'M+1' },
          { mz: Number((mono + 1.998).toFixed(4)), rel_intensity: m2Rel, probability: hasBr ? 0.455 : isCl ? 0.296 : 0.011, nominal_offset: 2, label: 'M+2' },
          { mz: Number((mono + 3.0014).toFixed(4)), rel_intensity: m3Rel, probability: hasBr ? 0.035 : isCl ? 0.029 : 0.001, nominal_offset: 3, label: 'M+3' },
        ],
      };
    },

    // ---- v0.4 Reaction Stoichiometry ---------------------------------------
    chem_compute_stoichiometry: (a) => {
      const c = activeCompound();
      const scale = typeof a.scaleMmol === 'number' && Number.isFinite(a.scaleMmol) ? a.scaleMmol : 1.0;
      const isolated = typeof a.isolatedMg === 'number' && Number.isFinite(a.isolatedMg) ? a.isolatedMg : null;
      const overrides = Array.isArray(a.overrides) && a.overrides.length > 0 ? a.overrides : null;
      const defaultRows = [
        { id: 'stoich_1', role: 'reactant', name: '4-Bromoanisole', formula: 'C7H7BrO', mw: 187.034, equivalents: 1.0, density_g_ml: 1.494, molarity_m: null, concentration_unit: 'g_ml', is_limiting: true, purity_pct: 99, smiles: 'COc1ccc(Br)cc1', source_component_id: 'comp_1' },
        { id: 'stoich_2', role: 'reagent', name: 'Phenylboronic acid', formula: 'C6H7BO2', mw: 121.93, equivalents: 1.2, density_g_ml: null, molarity_m: null, concentration_unit: 'g_ml', is_limiting: false, purity_pct: 98, smiles: 'OB(O)c1ccccc1', source_component_id: 'comp_2' },
        { id: 'stoich_3', role: 'catalyst', name: 'Pd(PPh3)4', formula: 'C72H60P4Pd', mw: 1155.56, equivalents: 0.05, density_g_ml: null, molarity_m: null, concentration_unit: 'g_ml', is_limiting: false, purity_pct: 99, smiles: null, source_component_id: 'comp_3' },
        { id: 'stoich_4', role: 'product', name: '4-Methoxybiphenyl', formula: 'C13H12O', mw: 184.238, equivalents: 1.0, density_g_ml: null, molarity_m: null, concentration_unit: 'g_ml', is_limiting: false, purity_pct: 100, smiles: 'COc1ccc(-c2ccccc2)cc1', source_component_id: 'comp_4' },
      ];
      const baseRows = overrides || defaultRows;
      const limiting = baseRows.find((r) => r.is_limiting && r.role !== 'product');
      const refEq = limiting && limiting.equivalents > 0 ? limiting.equivalents : 1.0;
      const rows = baseRows.map((r) => {
        const eq = Number(r.equivalents) || 0;
        const mw = Number(r.mw) || 0;
        const purity = Number(r.purity_pct) > 0 ? Math.min(100, Number(r.purity_pct)) : 100;
        const mmol = scale * (eq / refEq);
        const pureMass = mmol * mw;
        const mass_mg = r.role === 'product' ? pureMass : pureMass / (purity / 100);
        const unit = r.concentration_unit || (r.molarity_m ? 'molar' : 'g_ml');
        const vol_ul =
          unit === 'molar' && r.molarity_m > 0
            ? (mmol * 1000) / r.molarity_m
            : r.density_g_ml > 0
              ? mass_mg / r.density_g_ml
              : null;
        return { ...r, concentration_unit: unit, mmol, mass_mg, vol_ul };
      });
      const product = rows.find((r) => r.role === 'product' && r.mass_mg > 0);
      const theoretical = product ? product.mass_mg : null;
      const yield_pct = isolated !== null && theoretical && theoretical > 0 ? (isolated / theoretical) * 100 : null;
      const mdLines = [
        '| Role | Name | Formula | MW | Equiv | mmol | Mass (mg) |',
        '| :--- | :--- | :--- | ---: | ---: | ---: | ---: |',
        ...rows.map((r) => `| ${r.role} | ${r.name} | ${r.formula} | ${r.mw.toFixed(2)} | ${r.equivalents.toFixed(2)} | ${r.mmol.toFixed(3)} | ${r.mass_mg.toFixed(1)} |`),
      ];
      return {
        scale_mmol: scale,
        isolated_mg: isolated,
        theoretical_yield_mg: theoretical,
        yield_pct,
        has_reaction_arrow: c.arrows.length > 0 || !overrides,
        rows,
        markdown: mdLines.join('\n'),
        csv: rows.map((r) => `${r.role},${r.name},${r.formula},${r.mw.toFixed(2)},${r.equivalents.toFixed(2)},${r.mmol.toFixed(3)},${r.mass_mg.toFixed(2)}`).join('\n'),
        tsv: rows.map((r) => `${r.role}\t${r.name}\t${r.formula}\t${r.mw.toFixed(2)}\t${r.equivalents.toFixed(2)}\t${r.mmol.toFixed(3)}\t${r.mass_mg.toFixed(2)}`).join('\n'),
      };
    },

    // ---- v0.4 3D Conformer & .xyz Export -----------------------------------
    chem_generate_conformer_3d: (a) => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) return null;
      const includeH = Boolean(a.includeHydrogens);
      const isIbu = String(c.smiles || '').includes('[C@H](C)C(=O)O') || c.formula === 'C13H18O2';
      const heavyAtoms = [
        { id: 'a_1', element: 'C', atomic_number: 6, x: 0.0, y: 1.39, z: 0.02, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_2', element: 'C', atomic_number: 6, x: 1.21, y: 0.69, z: -0.04, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_3', element: 'C', atomic_number: 6, x: 1.21, y: -0.7, z: -0.02, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_4', element: 'C', atomic_number: 6, x: 0.0, y: -1.39, z: 0.03, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_5', element: 'C', atomic_number: 6, x: -1.21, y: -0.69, z: 0.06, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_6', element: 'C', atomic_number: 6, x: -1.21, y: 0.7, z: 0.05, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_7', element: 'C', atomic_number: 6, x: 2.5, y: -1.43, z: -0.18, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: isIbu, cip_label: isIbu ? 'S' : null, is_implicit_h: false },
        { id: 'a_8', element: 'O', atomic_number: 8, x: 2.58, y: -2.61, z: -0.46, cpk_color_hex: '#e03131', covalent_radius_ang: 0.66, vdw_radius_ang: 1.52, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_9', element: 'O', atomic_number: 8, x: 3.61, y: -0.68, z: -0.02, cpk_color_hex: '#e03131', covalent_radius_ang: 0.66, vdw_radius_ang: 1.52, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_10', element: 'O', atomic_number: 8, x: 2.38, y: 1.42, z: -0.12, cpk_color_hex: '#e03131', covalent_radius_ang: 0.66, vdw_radius_ang: 1.52, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_11', element: 'C', atomic_number: 6, x: 2.66, y: 2.15, z: 0.99, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_12', element: 'O', atomic_number: 8, x: 2.02, y: 2.05, z: 2.02, cpk_color_hex: '#e03131', covalent_radius_ang: 0.66, vdw_radius_ang: 1.52, is_chiral_center: false, cip_label: null, is_implicit_h: false },
        { id: 'a_13', element: 'C', atomic_number: 6, x: 3.85, y: 3.05, z: 0.84, cpk_color_hex: '#3b3f48', covalent_radius_ang: 0.76, vdw_radius_ang: 1.7, is_chiral_center: false, cip_label: null, is_implicit_h: false },
      ];
      const hAtoms = includeH
        ? [
            { id: 'h_1', element: 'H', atomic_number: 1, x: 0.0, y: 2.47, z: 0.05, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_2', element: 'H', atomic_number: 1, x: 0.0, y: -2.47, z: 0.05, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_3', element: 'H', atomic_number: 1, x: -2.15, y: -1.23, z: 0.1, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_4', element: 'H', atomic_number: 1, x: -2.15, y: 1.24, z: 0.08, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_5', element: 'H', atomic_number: 1, x: 4.35, y: -1.24, z: -0.14, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_6', element: 'H', atomic_number: 1, x: 4.02, y: 3.61, z: 1.75, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_7', element: 'H', atomic_number: 1, x: 4.72, y: 2.45, z: 0.59, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
            { id: 'h_8', element: 'H', atomic_number: 1, x: 3.66, y: 3.74, z: 0.03, cpk_color_hex: '#f5f5f4', covalent_radius_ang: 0.31, vdw_radius_ang: 1.2, is_chiral_center: false, cip_label: null, is_implicit_h: true },
          ]
        : [];
      const atoms = [...heavyAtoms, ...hAtoms];
      const bonds = [
        { from_index: 0, to_index: 1, order: 1.5, is_aromatic: true },
        { from_index: 1, to_index: 2, order: 1.5, is_aromatic: true },
        { from_index: 2, to_index: 3, order: 1.5, is_aromatic: true },
        { from_index: 3, to_index: 4, order: 1.5, is_aromatic: true },
        { from_index: 4, to_index: 5, order: 1.5, is_aromatic: true },
        { from_index: 5, to_index: 0, order: 1.5, is_aromatic: true },
        { from_index: 2, to_index: 6, order: 1, is_aromatic: false },
        { from_index: 6, to_index: 7, order: 2, is_aromatic: false },
        { from_index: 6, to_index: 8, order: 1, is_aromatic: false },
        { from_index: 1, to_index: 9, order: 1, is_aromatic: false },
        { from_index: 9, to_index: 10, order: 1, is_aromatic: false },
        { from_index: 10, to_index: 11, order: 2, is_aromatic: false },
        { from_index: 10, to_index: 12, order: 1, is_aromatic: false },
        ...(includeH
          ? [
              { from_index: 0, to_index: 13, order: 1, is_aromatic: false },
              { from_index: 3, to_index: 14, order: 1, is_aromatic: false },
              { from_index: 4, to_index: 15, order: 1, is_aromatic: false },
              { from_index: 5, to_index: 16, order: 1, is_aromatic: false },
              { from_index: 8, to_index: 17, order: 1, is_aromatic: false },
              { from_index: 12, to_index: 18, order: 1, is_aromatic: false },
              { from_index: 12, to_index: 19, order: 1, is_aromatic: false },
              { from_index: 12, to_index: 20, order: 1, is_aromatic: false },
            ]
          : []),
      ];
      const xyz_text = [
        String(atoms.length),
        `${c.label} (BondSmith 3D UFF-lite)`,
        ...atoms.map((at) => `${at.element} ${at.x.toFixed(4)} ${at.y.toFixed(4)} ${at.z.toFixed(4)}`),
      ].join('\n');
      return {
        atoms,
        bonds,
        heavy_atom_count: heavyAtoms.length,
        total_atom_count: atoms.length,
        energy_kcal_mol: 18.42,
        method: 'BondSmith UFF-lite',
        xyz_text,
      };
    },
    chem_export_xyz_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { ok: false, cancelled: true };
      }
      const suffix = a.includeHydrogens ? '_withH' : '';
      return { ok: true, path: `/tmp/mock-exports/conformer${suffix}.xyz` };
    },

    // ---- v0.4 Chemical Interchange Export & Clipboard Copy -----------------
    chem_export_format_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return { ok: false, cancelled: true };
      }
      const fmt = String(a.format || 'mol_v2000');
      const extMap = {
        cdx: 'cdx',
        cdxml: 'cdxml',
        mol_v2000: 'mol',
        mol_v3000: 'mol',
        sdf: 'sdf',
        xyz: 'xyz',
      };
      const ext = extMap[fmt] || 'mol';
      return { ok: true, path: `/tmp/mock-exports/structure.${ext}` };
    },
    chem_copy_format_text: (a) => {
      const c = activeCompound();
      const fmt = String(a.format || 'smiles');
      let text = c.smiles || 'CC(=O)Oc1ccccc1C(=O)O';
      if (fmt === 'mol_v2000') {
        text = `${c.label}\n  BondSmith 0.4.0\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.1000    1.2124    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  2  3  2  0  0  0  0\nM  END\n`;
      } else if (fmt === 'cdxml') {
        text = `<?xml version="1.0" encoding="UTF-8"?>\n<CDXML CreationProgram="BondSmith"><page><fragment id="1"><n id="2" p="0 0" Element="6"/></fragment></page></CDXML>`;
      }
      mock.lastCopiedChemical = { format: fmt, text };
      return { ok: true, text };
    },

    // ---- v0.4 NMR Shift Prediction, Hungarian Auto-Assign & Multi-Vendor ---
    nmr_predict_shifts: () => {
      const c = activeCompound();
      if (compoundAtomBondCounts(c).atoms === 0) return null;
      const isPaa = String(c.smiles || '').includes('O=CCc1ccccc1');
      const proton_shifts = isPaa
        ? [
            { atom_id: 'a_7', atom_label: 'CHO (a_7)', nucleus: '1H', shift_ppm: 9.74, uncertainty_ppm: 0.18, h_count: 1, multiplicity: 't', environment: 'Aldehyde CHO', confidence: 0.97, equivalent_group: 1 },
            { atom_id: 'a_4', atom_label: 'Ar-H m (a_4)', nucleus: '1H', shift_ppm: 7.34, uncertainty_ppm: 0.14, h_count: 2, multiplicity: 'm', environment: 'Aromatic meta CH', confidence: 0.93, equivalent_group: 2 },
            { atom_id: 'a_5', atom_label: 'Ar-H p (a_5)', nucleus: '1H', shift_ppm: 7.26, uncertainty_ppm: 0.15, h_count: 1, multiplicity: 'm', environment: 'Aromatic para CH', confidence: 0.91, equivalent_group: 3 },
            { atom_id: 'a_1', atom_label: 'Ar-H o (a_1)', nucleus: '1H', shift_ppm: 7.21, uncertainty_ppm: 0.14, h_count: 2, multiplicity: 'd', environment: 'Aromatic ortho CH', confidence: 0.94, equivalent_group: 4 },
            { atom_id: 'a_11', atom_label: 'CH2 (a_11)', nucleus: '1H', shift_ppm: 3.69, uncertainty_ppm: 0.12, h_count: 2, multiplicity: 'd', environment: 'Benzylic alpha-CH2', confidence: 0.96, equivalent_group: 5 },
          ]
        : [
            { atom_id: 'a_9', atom_label: 'OH (a_9)', nucleus: '1H', shift_ppm: 11.42, uncertainty_ppm: 0.45, h_count: 1, multiplicity: 'br s', environment: 'Carboxylic acid OH', confidence: 0.86, equivalent_group: 1 },
            { atom_id: 'a_4', atom_label: 'H-6 (a_4)', nucleus: '1H', shift_ppm: 8.08, uncertainty_ppm: 0.14, h_count: 1, multiplicity: 'dd', environment: 'Aromatic CH ortho to COOH', confidence: 0.95, equivalent_group: 2 },
            { atom_id: 'a_5', atom_label: 'H-4 (a_5)', nucleus: '1H', shift_ppm: 7.58, uncertainty_ppm: 0.15, h_count: 1, multiplicity: 'td', environment: 'Aromatic CH para to COOH', confidence: 0.93, equivalent_group: 3 },
            { atom_id: 'a_6', atom_label: 'H-5 (a_6)', nucleus: '1H', shift_ppm: 7.32, uncertainty_ppm: 0.15, h_count: 1, multiplicity: 'td', environment: 'Aromatic CH meta to COOH', confidence: 0.92, equivalent_group: 4 },
            { atom_id: 'a_1', atom_label: 'H-3 (a_1)', nucleus: '1H', shift_ppm: 7.11, uncertainty_ppm: 0.14, h_count: 1, multiplicity: 'dd', environment: 'Aromatic CH ortho to OAc', confidence: 0.94, equivalent_group: 5 },
            { atom_id: 'a_13', atom_label: 'CH3 (a_13)', nucleus: '1H', shift_ppm: 2.34, uncertainty_ppm: 0.12, h_count: 3, multiplicity: 's', environment: 'Acetate methyl', confidence: 0.97, equivalent_group: 6 },
          ];
      const carbon_shifts = isPaa
        ? [
            { atom_id: 'a_7', atom_label: 'CHO (a_7)', nucleus: '13C', shift_ppm: 199.4, uncertainty_ppm: 1.5, h_count: 1, multiplicity: 'CH', environment: 'Aldehyde carbonyl', confidence: 0.97, equivalent_group: 10 },
            { atom_id: 'a_2', atom_label: 'Ar-C ipso (a_2)', nucleus: '13C', shift_ppm: 131.8, uncertainty_ppm: 2.0, h_count: 0, multiplicity: 'C', environment: 'Aromatic ipso carbon', confidence: 0.92, equivalent_group: 11 },
            { atom_id: 'a_11', atom_label: 'CH2 (a_11)', nucleus: '13C', shift_ppm: 50.6, uncertainty_ppm: 1.3, h_count: 2, multiplicity: 'CH2', environment: 'Benzylic CH2', confidence: 0.95, equivalent_group: 12 },
          ]
        : [
            { atom_id: 'a_7', atom_label: 'C=O (a_7)', nucleus: '13C', shift_ppm: 169.8, uncertainty_ppm: 1.8, h_count: 0, multiplicity: 'C', environment: 'Carboxylic acid C=O', confidence: 0.94, equivalent_group: 10 },
            { atom_id: 'a_11', atom_label: 'C=O (a_11)', nucleus: '13C', shift_ppm: 169.3, uncertainty_ppm: 1.8, h_count: 0, multiplicity: 'C', environment: 'Acetate ester C=O', confidence: 0.93, equivalent_group: 11 },
            { atom_id: 'a_2', atom_label: 'Ar-C (a_2)', nucleus: '13C', shift_ppm: 151.1, uncertainty_ppm: 2.1, h_count: 0, multiplicity: 'C', environment: 'Aromatic C-OAc', confidence: 0.91, equivalent_group: 12 },
            { atom_id: 'a_13', atom_label: 'CH3 (a_13)', nucleus: '13C', shift_ppm: 21.1, uncertainty_ppm: 1.2, h_count: 3, multiplicity: 'CH3', environment: 'Acetate methyl', confidence: 0.96, equivalent_group: 13 },
          ];
      const items = [...proton_shifts, ...carbon_shifts].map((s) => ({
        atomId: s.atom_id,
        atomLabel: s.atom_label,
        shiftPpm: s.shift_ppm,
        nucleus: s.nucleus,
        multiplicity: s.multiplicity,
        confidence: s.confidence,
      }));
      return {
        proton_shifts,
        carbon_shifts,
        items,
        method: 'additive_pretsch_hoese_v1',
        elapsed_ms: 0.6,
      };
    },
    nmr_auto_assign: () => {
      const pred = handlers.nmr_predict_shifts();
      if (!pred || !pred.proton_shifts.length) return [];
      const mults = mock.multiplets.length > 0 ? mock.multiplets : handlers.spectra_analyze_multiplets({});
      const remaining = [...mults];
      const suggestions = [];
      for (const sh of pred.proton_shifts) {
        if (remaining.length === 0) break;
        let bestIdx = 0;
        let bestDist = Infinity;
        for (let i = 0; i < remaining.length; i++) {
          const d = Math.abs(remaining[i].ppm_center - sh.shift_ppm);
          if (d < bestDist) {
            bestDist = d;
            bestIdx = i;
          }
        }
        const m = remaining.splice(bestIdx, 1)[0];
        const delta = Number((m.ppm_center - sh.shift_ppm).toFixed(3));
        const score = Number(Math.max(0.55, Math.min(0.99, 1 - Math.abs(delta) * 0.45)).toFixed(2));
        suggestions.push({
          atomId: sh.atom_id,
          atomLabel: sh.atom_label,
          multipletId: m.id,
          predictedPpm: sh.shift_ppm,
          experimentalPpm: Number(m.ppm_center.toFixed(2)),
          deltaPpm: delta,
          score,
        });
      }
      return suggestions;
    },
    spectra_open_multi_vendor_dialog: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      mock.spectra = spectraDto('tests/oracle/fixtures/jcamp/sample_1H.jdx');
      return {
        ...mock.spectra,
        vendor: 'jcamp_dx',
        vendor_label: 'JCAMP-DX',
        message: 'Loaded JCAMP-DX 1H NMR spectrum',
      };
    },
    spectra_load_overlay_dialog: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      const num = (mock.nextOverlayNum = (mock.nextOverlayNum || 0) + 1);
      const colors = ['#2563eb', '#157347', '#b45309', '#7c3aed'];
      const n = 256;
      const ppmPoints = [];
      const intensities = [];
      for (let i = 0; i < n; i++) {
        const ppm = 12.2 - (i / (n - 1)) * 12.6;
        ppmPoints.push(Number(ppm.toFixed(4)));
        const p1 = 0.72 / (1 + ((ppm - 7.82) / 0.08) ** 2);
        const p2 = 0.54 / (1 + ((ppm - 6.95) / 0.08) ** 2);
        const p3 = 1.0 / (1 + ((ppm - 3.81) / 0.06) ** 2);
        intensities.push(Number((p1 + p2 + p3).toFixed(5)));
      }
      return {
        id: `overlay_${num}`,
        label: `Overlay Spectrum #${num} (1H)`,
        color: colors[(num - 1) % colors.length],
        visible: true,
        ppmPoints,
        intensities,
        offsetY: 0,
      };
    },

    // ---- v0.4 Curated Lab Examples Gallery ---------------------------------
    study_open_lab_example: (a) => {
      const exampleId = String(a.exampleId || 'suzuki_scheme');
      const num = mock.nextCompoundNum++;
      const id = `cmpd_${String(num).padStart(3, '0')}`;
      let title = 'Suzuki–Miyaura Reaction + Stoichiometry';
      let mode = 'draw';
      let open_stoichiometry = false;
      let loadedSpectra = null;
      const c = makeCompound(id, title, false);

      if (exampleId === 'suzuki_scheme') {
        title = 'Suzuki–Miyaura Reaction + Stoichiometry';
        c.label = 'Suzuki–Miyaura Scheme';
        c.smiles = 'COc1ccc(Br)cc1';
        c.formula = 'C7H7BrO';
        c.ciaaw_mw = 187.034;
        c.codata_exact_mass = 185.96803;
        c.inchi_key = 'XKMJYVAZNQXFBR-UHFFFAOYSA-N';
        c.arrows.push({ id: 'arr_1', kind: 'straight', x1: 58, y1: 0, x2: 122, y2: 0, color: '#0f1116', above: 'Pd(PPh3)4 (5 mol%)', below: 'K2CO3, THF/H2O, 80 °C' });
        c.stamps.push({ id: 'stm_1', kind: 'plus_sign', x: 38, y: 0, label: '+', color: '#0f1116', fill_hex: null });
        c.nextArrId = 2;
        c.nextStmId = 2;
        open_stoichiometry = true;
      } else if (exampleId === 'paclitaxel_plate') {
        title = 'Paclitaxel ACS 14.4 pt Publication Plate';
        c.label = 'Paclitaxel (ACS 14.4 pt)';
        c.smiles = 'CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C';
        c.formula = 'C47H51NO14';
        c.ciaaw_mw = 853.918;
        c.codata_exact_mass = 853.33095;
        c.inchi_key = 'RCINICONIXBYQM-MZXODVADSA-N';
        c.bondStereos.set('b_7', 'solid_wedge');
      } else if (exampleId === 'phenylacetaldehyde_nmr') {
        title = 'Phenylacetaldehyde ¹H + DEPT-135 Bruker NMR';
        mode = 'assign';
        c.label = 'Phenylacetaldehyde (bmse000427)';
        c.smiles = 'O=CCc1ccccc1';
        c.formula = 'C8H8O';
        c.ciaaw_mw = 120.151;
        c.codata_exact_mass = 120.057515;
        c.inchi_key = 'DTUQWGWMVIHBKE-UHFFFAOYSA-N';
        mock.spectra = spectraDto('tests/oracle/fixtures/bmrb/bmse000427_1H');
        loadedSpectra = { ...mock.spectra };
        mock.multiplets = [
          { id: 'M1', label: 'M1', k_start: 120, k_end: 150, ppm_center: 9.74, ppm_high: 9.80, ppm_low: 9.68, raw_area: 1.0, normalized_h: 1.0, lines_hz: [4868.5], multiplicity: 't', j_hz: [2.2] },
          { id: 'M2', label: 'M2', k_start: 340, k_end: 375, ppm_center: 7.34, ppm_high: 7.39, ppm_low: 7.29, raw_area: 2.0, normalized_h: 2.0, lines_hz: [3669.0], multiplicity: 'm', j_hz: [] },
          { id: 'M3', label: 'M3', k_start: 380, k_end: 410, ppm_center: 7.26, ppm_high: 7.29, ppm_low: 7.23, raw_area: 1.0, normalized_h: 1.0, lines_hz: [3629.0], multiplicity: 'm', j_hz: [] },
          { id: 'M4', label: 'M4', k_start: 415, k_end: 445, ppm_center: 7.21, ppm_high: 7.24, ppm_low: 7.18, raw_area: 2.0, normalized_h: 2.0, lines_hz: [3604.0], multiplicity: 'd', j_hz: [7.4] },
          { id: 'M5', label: 'M5', k_start: 710, k_end: 750, ppm_center: 3.69, ppm_high: 3.74, ppm_low: 3.64, raw_area: 2.0, normalized_h: 2.0, lines_hz: [1844.5], multiplicity: 'd', j_hz: [2.2] },
        ];
        mock.nextMultipletNum = 6;
      } else if (exampleId === 'ibuprofen_stereo') {
        title = '(S)-Ibuprofen Stereocenter & Live Structure Check';
        c.label = '(S)-Ibuprofen';
        c.smiles = 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O';
        c.formula = 'C13H18O2';
        c.ciaaw_mw = 206.285;
        c.codata_exact_mass = 206.13068;
        c.inchi_key = 'HEFNNWSXXWATRW-JTQLQIEISA-N';
        c.bondStereos.set('b_7', 'solid_wedge');
      } else {
        throw new Error(`Unknown lab example id: ${exampleId}`);
      }

      mock.compounds.push(c);
      mock.activeId = id;
      mock.documentName = `${exampleId}.chemz`;
      mock.dirty = false;
      const toast_message = `Loaded lab example: ${title}`;
      return {
        id: exampleId,
        title,
        mode,
        study: buildStudyState(toast_message),
        spectra: loadedSpectra,
        open_stoichiometry,
        toast_message,
      };
    },
    'plugin:event|listen': (a) => {
      const id = mock.nextEventId++;
      mock.listeners.set(id, { event: a.event, handlerId: a.handler });
      return id;
    },
    'plugin:event|unlisten': (a) => {
      mock.listeners.delete(a.eventId);
      return null;
    },
    // Tauri rejects window commands the capability file does not grant, so the mock does too.
    'plugin:window|destroy': () => {
      if (!(window.__grantedPermissions || []).includes('core:window:allow-destroy')) {
        throw new Error('window.destroy not allowed. Permissions associated with this command: core:window:allow-destroy');
      }
      mock.windowDestroyed = true;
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
