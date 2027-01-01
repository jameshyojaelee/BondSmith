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

  // ---- Wire constants (mirror src/ipc/wire.ts & Spectra2DCanvas.tsx) -------
  const BSDS_MAGIC = 0x42534453, BSDS_VERSION = 2, BSDS_HEADER_BYTES = 48;
  const NMR1_MAGIC = 0x4e4d5231, NMR1_VERSION = 1, NMR1_HEADER_BYTES = 32;
  const NMR1_FLAG_BASELINE_APPLIED = 1, NMR1_FLAG_AUTO_PHASED = 2, NMR1_FLAG_SOLVENT_REFERENCED = 4;
  const NMR2_VERSION = 1, NMR2_HEADER_BYTES = 32, NMR2_LEVEL_DESCRIPTOR_BYTES = 12, NMR2_SEGMENT_BYTES = 16;
  const NMR2_FLAG_HAS_NEGATIVE = 1;

  function arrayBufferToBase64(buf) {
    const bytes = new Uint8Array(buf);
    let binary = '';
    const chunkSize = 0x8000;
    for (let i = 0; i < bytes.length; i += chunkSize) {
      const slice = bytes.subarray(i, i + chunkSize);
      let part = '';
      for (let j = 0; j < slice.length; j++) {
        part += String.fromCharCode(slice[j]);
      }
      binary += part;
    }
    return btoa(binary);
  }

  function escapeXml(str) {
    return String(str ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;')
      .replace(/'/g, '&apos;');
  }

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
    // v0.5-v1.0 state (defaults keep existing 292 E2E tests 100% unchanged)
    spectrum2d: null,
    crossPeaks2d: [],
    manualPeaks: [],
    nextManualPeakNum: 1,
    mzml: null,
    lastConformerEnsemble: null,
    layoutAnnotations: { showCipLabels: false, showAtomNumbers: false },
    autosaveRecovery: {
      has_recovery: false,
      recovery_path: null,
      document_name: null,
      saved_at_iso: null,
      compound_count: 0,
      byte_size: 0,
    },
    recoveryPending: false,
    autosaveWrittenThisSession: false,
    compoundSpectra: new Map(),
    activeSpectrumId: null,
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
      : styleId === 'rsc_journal_12_2pt'
        ? 0.84
        : styleId === 'nature_research'
          ? 0.75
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

  function emptyAutosaveRecoveryInfo() {
    return {
      has_recovery: false,
      recovery_path: null,
      document_name: null,
      saved_at_iso: null,
      compound_count: 0,
      byte_size: 0,
    };
  }

  function currentSpectraDto() {
    if (!mock.spectra) return null;
    return {
      ...mock.spectra,
      manual_baseline_knots_ppm: [...(mock.spectra.manual_baseline_knots_ppm || [])],
      manual_peaks: mock.manualPeaks.map((p) => ({ ...p })),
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
          smiles: atoms === 0 ? '' : c.smiles,
          atoms,
          active: c.id === active.id,
        };
      }),
      properties: compoundProps(active),
      spectra: currentSpectraDto(),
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

    // v0.5-v1.0 Optional layout annotation overlays (disabled by default)
    if (mock.layoutAnnotations?.showCipLabels && atoms.length > 0) {
      const target = atoms.find(([id]) => id === 'a_7') || atoms[0];
      if (target) {
        const cipText = String(c.smiles || '').includes('[C@H]') ? '(S)' : '(R)';
        glyphs.push({ x: target[1][0] + fpt * 0.55, y: target[1][1] - fpt * 0.45, text: cipText, color: hexToRgba('#2563eb', 255) });
      }
    }
    if (mock.layoutAnnotations?.showAtomNumbers && atoms.length > 0) {
      atoms.forEach(([, pos], idx) => {
        glyphs.push({ x: pos[0] - fpt * 0.65, y: pos[1] - fpt * 0.35, text: String(idx + 1), color: hexToRgba('#475569', 255) });
      });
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
    manual_baseline_knots_ppm: [],
    manual_peaks: [],
  });

  const GEOMETRY = /^(bond\.(sprout|merge|fuse_ring|delete)|atom\.(sprout|delete|set_element|set_superatom)|structure\.(cleanup_2d|clear|flip)|tool\.|draw\.(place|add|erase|text|chain|ring))/;

  const handlers = {
    get_runtime_status: () => ({
      app_name: 'BondSmith', version: '1.1.0-e2e', promotion_status: 'native_mac_os26_plus', low_power_mode: false, rdkit_ready: true,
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
      current_version: '1.1.0',
      latest_version: '1.1.0',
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
      if (mock.autosaveRecovery.has_recovery && !mock.autosaveWrittenThisSession) {
        mock.recoveryPending = true;
      }
      if (!mock.recoveryPending) {
        mock.autosaveRecovery = emptyAutosaveRecoveryInfo();
        mock.autosaveWrittenThisSession = false;
      }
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
      return { cancelled: false, result: currentSpectraDto(), message: 'Loaded bmse000427_1H' };
    },

    // ---- Spectra -----------------------------------------------------------
    open_bruker_1d: (a) => {
      mock.spectra = spectraDto(a.folderPath);
      return currentSpectraDto();
    },
    spectra_import_path: (a) => {
      const folderPath = String(a.path || 'tests/oracle/fixtures/bmrb/bmse000427_1H');
      mock.spectra = spectraDto(folderPath);
      return {
        ...currentSpectraDto(),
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
      return currentSpectraDto();
    },
    drag_phase_frame: (a) => buildNmr1(a.req),
    spectra_auto_phase: () => {
      if (mock.spectra) {
        mock.spectra.ph0_deg = 23.5;
        mock.spectra.ph1_deg = -8.25;
      }
      return { ph0_deg: 23.5, ph1_deg: -8.25, pivot_ppm: 7.26, method: 'high_pass_acme', elapsed_ms: 0.9 };
    },
    document_save: (a) => {
      mock.dirty = false;
      if (mock.autosaveRecovery.has_recovery && !mock.autosaveWrittenThisSession) {
        mock.recoveryPending = true;
      }
      if (!mock.recoveryPending) {
        mock.autosaveRecovery = emptyAutosaveRecoveryInfo();
        mock.autosaveWrittenThisSession = false;
      }
      return receipt(`Saved ${a.path}`);
    },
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
      const before = mock.multiplets.length;
      mock.multiplets = mock.multiplets.filter((m) => m.id !== a.id);
      if (mock.multiplets.length === before) {
        throw new Error(`multiplet not found: ${a.id}`);
      }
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
    ai_launch_cli_login: (a) => {
      const provider = String(a?.provider || 'claude_cli');
      return {
        provider,
        launched: true,
        already_signed_in: false,
        auth_status: 'signed_out',
        account_hint: null,
        verification_url: 'https://example.org/bondsmith-mock-login',
        command_hint: `${provider} login`,
        message: `Opened browser sign-in flow for ${provider}`,
      };
    },
    ai_compact_handoff: (a) => {
      const req = a?.req || a || {};
      const msgs = Array.isArray(req.messages) ? req.messages : [];
      const keepRecent = Math.max(0, Math.min(12, Number(req.keep_recent_turns ?? 4)));
      const split = Math.max(0, msgs.length - keepRecent);
      const older = msgs.slice(0, split);
      const recent = msgs.slice(split);
      const fromProvider = String(req.from_provider || mock.aiSettings.active_provider || 'claude_cli');
      const fromModel = String(req.from_model || fromProvider);
      const toProvider = String(req.to_provider || fromProvider);
      const toModel = String(req.to_model || toProvider);
      const summaryLines = [
        `**Chemistry Handoff Capsule** (\`${fromModel}\` → \`${toModel}\`)`,
        ...(req.note ? [`_Handoff note:_ ${req.note}`] : []),
        ...older.slice(-6).map((m) => `- ${m.role === 'user' ? 'User' : 'Assistant'}: ${String(m.content || '').slice(0, 140)}`),
      ];
      const summary_markdown = summaryLines.join('\n');
      const compacted_messages = [
        { role: 'user', content: `[BondSmith Chemistry Handoff Capsule]\n\n${summary_markdown}` },
        { role: 'assistant', content: `Context handoff received (${toModel}). Ready to continue.` },
        ...recent,
      ];
      const tokensBefore = msgs.reduce((acc, m) => acc + Math.ceil(String(m.content || '').length / 4), 0);
      const tokensAfter = compacted_messages.reduce((acc, m) => acc + Math.ceil(String(m.content || '').length / 4), 0);
      return {
        summary_markdown,
        compacted_messages,
        compacted_turn_count: older.length,
        preserved_recent_count: recent.length,
        tokens_before: tokensBefore,
        tokens_after: tokensAfter,
        pinned_facts: [`Formula: ${activeCompound().formula || 'C9H8O4'}`],
        from_provider: fromProvider,
        from_model: fromModel,
        to_provider: toProvider,
        to_model: toModel,
      };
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
        text = `${c.label}\n  BondSmith 1.1.0\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.1000    1.2124    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  2  3  2  0  0  0  0\nM  END\n`;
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
        ...currentSpectraDto(),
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
        loadedSpectra = currentSpectraDto();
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

    // =========================================================================
    // v0.5 - v1.0 Mocks: 2D NMR, Advanced 1D NMR & Batch, LC-MS/HRMS .mzML,
    // 3D ETKDG Conformers, HELM Biopolymers, Mechanism Checker, TLC Plates,
    // LaTeX/NMReData/SI Publishing, CASE Referee, Annotations & Recovery
    // =========================================================================

    // ---- 1. 2D NMR Commands -------------------------------------------------
    nmr_load_2d_spectrum: (a) => {
      const filePath = String(a.path || 'tests/oracle/fixtures/ibuprofen_HSQC');
      const upper = filePath.toUpperCase();
      const experiment = upper.includes('HMBC')
        ? 'HMBC'
        : upper.includes('COSY')
          ? 'COSY'
          : upper.includes('NOESY')
            ? 'NOESY'
            : upper.includes('ROESY')
              ? 'ROESY'
              : upper.includes('TOCSY')
                ? 'TOCSY'
                : upper.includes('DOSY')
                  ? 'DOSY'
                  : 'HSQC';
      const isHomo = experiment === 'COSY' || experiment === 'NOESY' || experiment === 'ROESY' || experiment === 'TOCSY';
      const f2Ppm = [];
      const f2Int = [];
      const f2Peaks = [[7.22, 0.94], [7.10, 0.91], [4.12, 0.24], [3.71, 0.86], [2.45, 0.92], [2.05, 0.30], [1.85, 0.78], [1.50, 0.96], [1.26, 0.28], [0.90, 1.0]];
      for (let i = 0; i < 128; i++) {
        const ppm = 10.0 - (i / 127) * 10.0;
        let y = 0.01;
        for (const [p0, amp] of f2Peaks) {
          y += amp / (1 + ((ppm - p0) / 0.07) ** 2);
        }
        f2Ppm.push(Number(ppm.toFixed(4)));
        f2Int.push(Number(y.toFixed(5)));
      }
      const f1Max = isHomo ? 10.0 : experiment === 'DOSY' ? -8.5 : 160.0;
      const f1Min = experiment === 'DOSY' ? -10.5 : 0.0;
      const f1Ppm = [];
      const f1Int = [];
      const f1Peaks = isHomo
        ? f2Peaks
        : [[129.4, 0.91], [127.3, 0.94], [60.5, 0.42], [45.1, 0.88], [45.0, 0.92], [30.2, 0.78], [22.4, 1.0], [18.1, 0.96]];
      for (let i = 0; i < 128; i++) {
        const ppm = f1Max - (i / 127) * (f1Max - f1Min);
        let y = 0.01;
        const w = isHomo ? 0.07 : 1.4;
        for (const [p0, amp] of f1Peaks) {
          y += amp / (1 + ((ppm - p0) / w) ** 2);
        }
        f1Ppm.push(Number(ppm.toFixed(4)));
        f1Int.push(Number(y.toFixed(5)));
      }
      const vendor = filePath.toLowerCase().endsWith('.ft2')
        ? 'nmrpipe_2d'
        : filePath.toLowerCase().includes('.fid')
          ? 'varian_2d'
          : 'bruker_2d';
      const loaded = {
        id: `spec2d_${experiment.toLowerCase()}_1`,
        loaded_path: filePath,
        name: filePath.split('/').pop() || `(S)-Ibuprofen ${experiment}`,
        experiment,
        vendor,
        f2_nucleus: '1H',
        f1_nucleus: isHomo ? '1H' : experiment === 'DOSY' ? 'log D' : '13C',
        f2_mhz: 500.13,
        f1_mhz: isHomo ? 500.13 : 125.77,
        pulprog: experiment === 'HSQC' ? 'hsqcedetgpsisp2.3' : experiment === 'HMBC' ? 'hmbcgplpndqf' : experiment === 'COSY' ? 'cosygpppqf' : experiment.toLowerCase(),
        solvent: 'CDCl3',
        rows_f1: 512,
        cols_f2: 1024,
        f2_min_ppm: 0.0,
        f2_max_ppm: 10.0,
        f1_min_ppm: f1Min,
        f1_max_ppm: f1Max,
        noise_sigma: 0.024,
        is_phase_edited: experiment === 'HSQC' || experiment === 'NOESY' || experiment === 'ROESY',
        base_level: 0.12,
        has_raw_fid: true,
        mip_levels: 3,
        f2_projection: { ppmPoints: f2Ppm, intensities: f2Int, label: '1H F2 sky' },
        f1_projection: { ppmPoints: f1Ppm, intensities: f1Int, label: isHomo ? '1H F1 sky' : '13C F1 sky' },
        cross_peaks: [],
        recipe: {
          f2_apod: { kind: 'qsine', shift_deg: 90.0 },
          f1_apod: { kind: 'qsine', shift_deg: 90.0 },
          f2_zf_size: 1024,
          f1_zf_size: 512,
          f1_linear_prediction_points: 0,
          f2_ph0_deg: 0.0,
          f2_ph1_deg: 0.0,
          f2_pivot_frac: 0.5,
          f1_ph0_deg: 0.0,
          f1_ph1_deg: 0.0,
          f1_pivot_frac: 0.5,
          magnitude_mode: experiment === 'COSY' || experiment === 'HMBC',
          t1_noise_subtract: false,
          symmetrize_homonuclear: false,
          baseline_f2: true,
          baseline_f1: false,
          group_delay_f2: 67.98,
        },
        warnings: [],
        elapsed_ms: 2.1,
      };
      mock.spectrum2d = loaded;
      mock.activeSpectrumId = loaded.id;
      const cid = mock.activeId;
      const list = mock.compoundSpectra.get(cid) || [];
      const existingIdx = list.findIndex((s) => s.id === loaded.id);
      const summary = {
        id: loaded.id,
        compound_id: cid,
        name: loaded.name,
        dimension: '2d',
        nucleus: `${loaded.f2_nucleus}-${loaded.f1_nucleus}`,
        experiment: loaded.experiment,
        spectrometer_mhz: loaded.f2_mhz,
        solvent: loaded.solvent,
        pulprog: loaded.pulprog,
        vendor: loaded.vendor,
        active: true,
        payload: loaded,
      };
      if (existingIdx >= 0) list[existingIdx] = summary;
      else list.push(summary);
      mock.compoundSpectra.set(cid, list);
      return { ...loaded };
    },
    nmr_process_2d_spectrum: (a) => {
      const r = a.recipe || a || {};
      if (!mock.spectrum2d) handlers.nmr_load_2d_spectrum({ path: 'tests/oracle/fixtures/ibuprofen_HSQC' });
      const cur = mock.spectrum2d;
      cur.recipe = {
        ...cur.recipe,
        ...r,
        f2_apod: r.f2_apod || cur.recipe.f2_apod,
        f1_apod: r.f1_apod || cur.recipe.f1_apod,
      };
      if (typeof r.f2_zf_size === 'number' && r.f2_zf_size >= 64) cur.cols_f2 = r.f2_zf_size;
      if (typeof r.f1_zf_size === 'number' && r.f1_zf_size >= 32) cur.rows_f1 = r.f1_zf_size;
      if (typeof r.magnitude_mode === 'boolean') {
        cur.is_phase_edited = !r.magnitude_mode && (cur.experiment === 'HSQC' || cur.experiment === 'NOESY' || cur.experiment === 'ROESY');
      }
      cur.elapsed_ms = 2.6;
      return { ...cur, recipe: { ...cur.recipe } };
    },
    nmr_render_2d_frame_nmr2: (a) => {
      const r = a.req || a || {};
      const exp = r.experiment || mock.spectrum2d?.experiment || 'HSQC';
      const isHomo = exp === 'COSY' || exp === 'NOESY' || exp === 'ROESY' || exp === 'TOCSY';
      const rawF2Min = typeof r.f2_min_ppm === 'number' ? r.f2_min_ppm : (mock.spectrum2d?.f2_min_ppm ?? 0.0);
      const rawF2Max = typeof r.f2_max_ppm === 'number' ? r.f2_max_ppm : (mock.spectrum2d?.f2_max_ppm ?? 10.0);
      const rawF1Min = typeof r.f1_min_ppm === 'number' ? r.f1_min_ppm : (mock.spectrum2d?.f1_min_ppm ?? (exp === 'DOSY' ? -10.5 : 0.0));
      const rawF1Max = typeof r.f1_max_ppm === 'number' ? r.f1_max_ppm : (mock.spectrum2d?.f1_max_ppm ?? (isHomo ? 10.0 : exp === 'DOSY' ? -8.5 : 160.0));
      const f2Min = Math.min(rawF2Min, rawF2Max);
      const f2Max = Math.max(rawF2Min, rawF2Max);
      const f1Min = Math.min(rawF1Min, rawF1Max);
      const f1Max = Math.max(rawF1Min, rawF1Max);
      const baseLevel = Math.max(1e-4, Number(r.base_level ?? mock.spectrum2d?.base_level ?? 0.12));
      const levelFactor = Math.max(1.1, Number(r.level_factor ?? 1.45));
      const numLevels = Math.max(1, Math.min(12, Math.round(Number(r.num_levels ?? 6))));
      const includeNeg = r.include_negative !== false;

      // Authentic (S)-Ibuprofen + trace EtOAc 2D cross-peaks:
      // Multiplicity-edited HSQC encodes CH/CH3 positive (+) and CH2 negative (-).
      let peaks;
      if (isHomo) {
        peaks = [
          // Diagonal peaks + J-coupled cross peaks
          [7.22, 7.22, 0.96, 0.07, 0.07],
          [7.10, 7.10, 0.94, 0.07, 0.07],
          [7.22, 7.10, 0.88, 0.065, 0.065],
          [7.10, 7.22, 0.88, 0.065, 0.065],
          [3.71, 1.50, 0.86, 0.06, 0.06],
          [1.50, 3.71, 0.86, 0.06, 0.06],
          [2.45, 1.85, exp === 'NOESY' ? -0.78 : 0.82, 0.065, 0.065],
          [1.85, 2.45, exp === 'NOESY' ? -0.78 : 0.82, 0.065, 0.065],
          [1.85, 0.90, 0.92, 0.07, 0.07],
          [0.90, 1.85, 0.92, 0.07, 0.07],
        ];
      } else if (exp === 'HMBC') {
        peaks = [
          [7.22, 140.8, 0.85, 0.07, 1.5],
          [7.22, 45.1, 0.78, 0.07, 1.4],
          [7.10, 137.0, 0.84, 0.07, 1.5],
          [7.10, 45.0, 0.80, 0.07, 1.4],
          [3.71, 180.5, 0.92, 0.065, 1.6],
          [1.50, 180.5, 0.94, 0.065, 1.6],
          [1.50, 137.0, 0.82, 0.065, 1.5],
          [2.45, 140.8, 0.88, 0.07, 1.5],
          [2.45, 129.4, 0.86, 0.07, 1.4],
          [0.90, 45.0, 0.90, 0.07, 1.4],
        ];
      } else if (exp === 'DOSY') {
        peaks = [
          [7.22, -9.02, 0.92, 0.08, 0.08],
          [3.71, -9.02, 0.86, 0.07, 0.08],
          [2.45, -9.02, 0.88, 0.07, 0.08],
          [0.90, -9.02, 0.96, 0.08, 0.08],
          [4.12, -8.72, 0.65, 0.06, 0.07], // Faster-diffusing trace EtOAc
        ];
      } else {
        // Multiplicity-edited HSQC: CH/CH3 positive (+), CH2 negative (-)
        peaks = [
          [7.22, 127.3, 0.94, 0.075, 1.4],  // Ibuprofen Ar-CH (2',6') +
          [7.10, 129.4, 0.91, 0.075, 1.4],  // Ibuprofen Ar-CH (3',5') +
          [3.71, 45.1, 0.86, 0.065, 1.2],   // Ibuprofen chiral alpha-CH +
          [2.45, 45.0, -0.92, 0.070, 1.25], // Ibuprofen benzylic CH2 (NEGATIVE)
          [1.85, 30.2, 0.78, 0.070, 1.2],   // Ibuprofen isobutyl CH +
          [1.50, 18.1, 0.96, 0.065, 1.15],  // Ibuprofen alpha-CH3 +
          [0.90, 22.4, 1.00, 0.075, 1.25],  // Ibuprofen isobutyl (CH3)2 +
          [4.12, 60.5, -0.58, 0.060, 1.10], // Trace EtOAc O-CH2 (NEGATIVE)
          [2.05, 21.0, 0.54, 0.060, 1.05],  // Trace EtOAc CH3CO +
          [1.26, 14.2, 0.56, 0.060, 1.05],  // Trace EtOAc CH3 +
        ];
      }

      const ringSteps = 16;
      const levels = [];
      for (let i = 0; i < numLevels; i++) {
        const mag = Math.fround(baseLevel * Math.pow(levelFactor, i));
        const segs = [];
        for (const [cx, cy, amp, sx, sy] of peaks) {
          if (amp <= mag) continue;
          const sc = Math.sqrt(2 * Math.log(amp / mag));
          const rx = sx * sc;
          const ry = sy * sc;
          if (cx + rx < f2Min || cx - rx > f2Max || cy + ry < f1Min || cy - ry > f1Max) continue;
          for (let k = 0; k < ringSteps; k++) {
            const a0 = (k * 2 * Math.PI) / ringSteps;
            const a1 = ((k + 1) * 2 * Math.PI) / ringSteps;
            segs.push(
              cx + rx * Math.cos(a0), cy + ry * Math.sin(a0),
              cx + rx * Math.cos(a1), cy + ry * Math.sin(a1),
            );
          }
        }
        levels.push({ levelValue: mag, isPositive: true, segments: segs });
      }

      let hasNegative = false;
      if (includeNeg) {
        for (let i = 0; i < numLevels; i++) {
          const mag = Math.fround(baseLevel * Math.pow(levelFactor, i));
          const segs = [];
          for (const [cx, cy, amp, sx, sy] of peaks) {
            if (amp >= -mag) continue;
            const sc = Math.sqrt(2 * Math.log(-amp / mag));
            const rx = sx * sc;
            const ry = sy * sc;
            if (cx + rx < f2Min || cx - rx > f2Max || cy + ry < f1Min || cy - ry > f1Max) continue;
            for (let k = 0; k < ringSteps; k++) {
              const a0 = (k * 2 * Math.PI) / ringSteps;
              const a1 = ((k + 1) * 2 * Math.PI) / ringSteps;
              segs.push(
                cx + rx * Math.cos(a0), cy + ry * Math.sin(a0),
                cx + rx * Math.cos(a1), cy + ry * Math.sin(a1),
              );
            }
          }
          if (segs.length > 0) hasNegative = true;
          levels.push({ levelValue: -mag, isPositive: false, segments: segs });
        }
      }

      const totalSegments = levels.reduce((acc, l) => acc + l.segments.length / 4, 0);
      const totalBytes =
        NMR2_HEADER_BYTES +
        levels.length * NMR2_LEVEL_DESCRIPTOR_BYTES +
        totalSegments * NMR2_SEGMENT_BYTES;
      const buf = new ArrayBuffer(totalBytes);
      const dv = new DataView(buf);
      dv.setUint8(0, 0x4e); // 'N'
      dv.setUint8(1, 0x4d); // 'M'
      dv.setUint8(2, 0x52); // 'R'
      dv.setUint8(3, 0x32); // '2'
      dv.setUint16(4, NMR2_VERSION, true);
      dv.setUint16(6, hasNegative ? NMR2_FLAG_HAS_NEGATIVE : 0, true);
      dv.setFloat32(8, f2Min, true);
      dv.setFloat32(12, f2Max, true);
      dv.setFloat32(16, f1Min, true);
      dv.setFloat32(20, f1Max, true);
      dv.setUint32(24, levels.length, true);
      dv.setUint32(28, totalSegments, true);

      let off = NMR2_HEADER_BYTES;
      for (const lvl of levels) {
        dv.setFloat32(off, lvl.levelValue, true);
        dv.setInt8(off + 4, lvl.isPositive ? 1 : -1);
        dv.setUint8(off + 5, 0);
        dv.setUint8(off + 6, 0);
        dv.setUint8(off + 7, 0);
        dv.setUint32(off + 8, lvl.segments.length / 4, true);
        off += NMR2_LEVEL_DESCRIPTOR_BYTES;
      }
      for (const lvl of levels) {
        for (let i = 0; i < lvl.segments.length; i++) {
          dv.setFloat32(off, lvl.segments[i], true);
          off += 4;
        }
      }

      const b64 = arrayBufferToBase64(buf);
      return {
        dataset_id: mock.spectrum2d?.id || 'spec2d_mock',
        nmr2_base64: b64,
        byte_length: totalBytes,
        level_count: levels.length,
        total_segments: totalSegments,
        has_negative: hasNegative,
        f2_min_ppm: f2Min,
        f2_max_ppm: f2Max,
        f1_min_ppm: f1Min,
        f1_max_ppm: f1Max,
        base_level: baseLevel,
        mip_level: 0,
        stats: {
          mip_level: 0,
          decimation_f1: 1,
          decimation_f2: 1,
          visible_nodes_f1: 256,
          visible_nodes_f2: 512,
          tiles_in_view: 16,
          tiles_skipped: 0,
          levels_dropped: 0,
          truncated: false,
        },
        elapsed_ms: 1.4,
      };
    },
    nmr_pick_2d_peaks: (a) => {
      const r = a.req || a || {};
      const exp = mock.spectrum2d?.experiment || 'HSQC';
      const includeNeg = r.include_negative !== false;
      const minSnr = Number(r.min_snr ?? 5.0);
      const maxPeaks = Math.max(1, Number(r.max_peaks ?? 200));
      const allPeaks = [
        { id: 'cp_1', f2_ppm: 7.22, f1_ppm: 127.3, intensity: 0.94, volume: 2.18, snr: 39.2, row_f1: 105, col_f2: 285, is_negative: false, is_positive: true, label: "Ar-CH (2',6')", assigned: false },
        { id: 'cp_2', f2_ppm: 7.10, f1_ppm: 129.4, intensity: 0.91, volume: 2.09, snr: 37.9, row_f1: 98, col_f2: 297, is_negative: false, is_positive: true, label: "Ar-CH (3',5')", assigned: false },
        { id: 'cp_3', f2_ppm: 3.71, f1_ppm: 45.1, intensity: 0.86, volume: 1.54, snr: 35.8, row_f1: 368, col_f2: 644, is_negative: false, is_positive: true, label: 'alpha-CH (C-2)', assigned: false },
        { id: 'cp_4', f2_ppm: 2.45, f1_ppm: 45.0, intensity: -0.92, volume: -1.88, snr: 38.3, row_f1: 368, col_f2: 773, is_negative: true, is_positive: false, label: 'Benzylic CH2', assigned: false },
        { id: 'cp_5', f2_ppm: 1.85, f1_ppm: 30.2, intensity: 0.78, volume: 1.32, snr: 32.5, row_f1: 415, col_f2: 835, is_negative: false, is_positive: true, label: 'iBu-CH', assigned: false },
        { id: 'cp_6', f2_ppm: 1.50, f1_ppm: 18.1, intensity: 0.96, volume: 2.35, snr: 40.0, row_f1: 454, col_f2: 870, is_negative: false, is_positive: true, label: 'alpha-CH3', assigned: false },
        { id: 'cp_7', f2_ppm: 0.90, f1_ppm: 22.4, intensity: 1.0, volume: 3.92, snr: 41.7, row_f1: 440, col_f2: 932, is_negative: false, is_positive: true, label: 'iBu-(CH3)2', assigned: false },
        { id: 'cp_8', f2_ppm: 4.12, f1_ppm: 60.5, intensity: -0.58, volume: -0.84, snr: 24.1, row_f1: 318, col_f2: 602, is_negative: true, is_positive: false, label: 'EtOAc CH2 (trace)', assigned: false },
      ];
      const peaks = allPeaks
        .filter((p) => (includeNeg || !p.is_negative) && p.snr >= minSnr)
        .slice(0, maxPeaks);
      mock.crossPeaks2d = peaks.map((p) => ({ ...p }));
      return {
        experiment: exp,
        peaks,
        positive_count: peaks.filter((p) => !p.is_negative).length,
        negative_count: peaks.filter((p) => p.is_negative).length,
        elapsed_ms: 0.9,
      };
    },
    nmr_auto_assign_2d: () => ({
      atom_assignments: [
        { atom_id: 1, element: 'C', h_count: 1, equivalent_group: 1, environment: "Aromatic CH (2',6')", predicted_h_ppm: 7.21, assigned_h_ppm: 7.22, delta_h_ppm: 0.01, proton_1d_id: 'H1', predicted_c_ppm: 127.4, assigned_c_ppm: 127.3, delta_c_ppm: -0.1, carbon_1d_id: 'C1', hsqc_peak_id: 'cp_1', hsqc_ch2_polarity_matched: true, confidence: 0.97 },
        { atom_id: 2, element: 'C', h_count: 1, equivalent_group: 2, environment: "Aromatic CH (3',5')", predicted_h_ppm: 7.11, assigned_h_ppm: 7.10, delta_h_ppm: -0.01, proton_1d_id: 'H2', predicted_c_ppm: 129.3, assigned_c_ppm: 129.4, delta_c_ppm: 0.1, carbon_1d_id: 'C2', hsqc_peak_id: 'cp_2', hsqc_ch2_polarity_matched: true, confidence: 0.96 },
        { atom_id: 7, element: 'C', h_count: 1, equivalent_group: 3, environment: 'Chiral alpha-CH (C-2)', predicted_h_ppm: 3.72, assigned_h_ppm: 3.71, delta_h_ppm: -0.01, proton_1d_id: 'H3', predicted_c_ppm: 45.2, assigned_c_ppm: 45.1, delta_c_ppm: -0.1, carbon_1d_id: 'C7', hsqc_peak_id: 'cp_3', hsqc_ch2_polarity_matched: true, confidence: 0.98 },
        { atom_id: 10, element: 'C', h_count: 2, equivalent_group: 4, environment: 'Benzylic CH2 (isobutyl)', predicted_h_ppm: 2.46, assigned_h_ppm: 2.45, delta_h_ppm: -0.01, proton_1d_id: 'H4', predicted_c_ppm: 45.0, assigned_c_ppm: 45.0, delta_c_ppm: 0.0, carbon_1d_id: 'C10', hsqc_peak_id: 'cp_4', hsqc_ch2_polarity_matched: true, confidence: 0.99 },
        { atom_id: 11, element: 'C', h_count: 1, equivalent_group: 5, environment: 'Isobutyl methine CH', predicted_h_ppm: 1.86, assigned_h_ppm: 1.85, delta_h_ppm: -0.01, proton_1d_id: 'H5', predicted_c_ppm: 30.1, assigned_c_ppm: 30.2, delta_c_ppm: 0.1, carbon_1d_id: 'C11', hsqc_peak_id: 'cp_5', hsqc_ch2_polarity_matched: true, confidence: 0.96 },
        { atom_id: 8, element: 'C', h_count: 3, equivalent_group: 6, environment: 'Propanoic alpha-CH3', predicted_h_ppm: 1.49, assigned_h_ppm: 1.50, delta_h_ppm: 0.01, proton_1d_id: 'H6', predicted_c_ppm: 18.2, assigned_c_ppm: 18.1, delta_c_ppm: -0.1, carbon_1d_id: 'C8', hsqc_peak_id: 'cp_6', hsqc_ch2_polarity_matched: true, confidence: 0.98 },
        { atom_id: 12, element: 'C', h_count: 3, equivalent_group: 7, environment: 'Isobutyl terminal (CH3)2', predicted_h_ppm: 0.90, assigned_h_ppm: 0.90, delta_h_ppm: 0.0, proton_1d_id: 'H7', predicted_c_ppm: 22.4, assigned_c_ppm: 22.4, delta_c_ppm: 0.0, carbon_1d_id: 'C12', hsqc_peak_id: 'cp_7', hsqc_ch2_polarity_matched: true, confidence: 0.99 },
      ],
      satisfied_correlations: [
        { peak_id: 'cp_4', kind: { type: 'hsqc', is_ch2: true }, f2_ppm: 2.45, f1_ppm: 45.0, f2_atom_ids: [10], f1_atom_ids: [10], bond_distance: 0, noe_distance_angstrom: null, score_contribution: 1.0, rationale: 'Negative edited-HSQC cross-peak unambiguously identifies benzylic CH2 at 2.45 / 45.0 ppm' },
        { peak_id: 'cp_3', kind: { type: 'hsqc', is_ch2: false }, f2_ppm: 3.71, f1_ppm: 45.1, f2_atom_ids: [7], f1_atom_ids: [7], bond_distance: 0, noe_distance_angstrom: null, score_contribution: 0.98, rationale: 'Positive edited-HSQC cross-peak separates chiral alpha-CH (3.71 / 45.1 ppm) from adjacent CH2 carbon' },
        { peak_id: 'hmbc_1', kind: { type: 'hmbc' }, f2_ppm: 1.50, f1_ppm: 180.5, f2_atom_ids: [8], f1_atom_ids: [9], bond_distance: 2, noe_distance_angstrom: null, score_contribution: 0.95, rationale: '3J/2J HMBC from alpha-CH3 (1.50 ppm) to carboxylic acid C=O (180.5 ppm)' },
      ],
      contradictions: [],
      overall_score: 95.6,
      consistency_verdict: 'strongly_consistent',
      elapsed_ms: 1.8,
    }),
    nmr_export_2d_figure: (a) => {
      const r = a.req || a || {};
      const fmt = String(r.format || 'svg').toLowerCase() === 'pdf' ? 'pdf' : 'svg';
      const exp = r.experiment || mock.spectrum2d?.experiment || 'HSQC';
      const title = escapeXml(r.title || `(S)-Ibuprofen ${exp} (500 MHz, CDCl3)`);
      const svg = fmt === 'svg'
        ? `<svg xmlns="http://www.w3.org/2000/svg" width="520" height="420" viewBox="0 0 520 420"><rect width="520" height="420" fill="#ffffff"/><text x="260" y="24" text-anchor="middle" font-size="12" fill="#0f172a">${title}</text><rect x="64" y="48" width="400" height="310" fill="none" stroke="#1f2937" stroke-width="1"/><ellipse cx="220" cy="180" rx="14" ry="10" fill="none" stroke="#0072B2" stroke-width="1.2"/><ellipse cx="310" cy="240" rx="14" ry="10" fill="none" stroke="#D55E00" stroke-width="1.2"/></svg>`
        : null;
      const pdfBytesB64 = fmt === 'pdf' ? btoa('%PDF-1.4\n% BondSmith Mock 2D\n%%EOF\n') : null;
      const outPath = typeof r.path === 'string' && r.path.trim() ? r.path.trim() : null;
      const bytesWritten = fmt === 'svg' ? (svg ? svg.length : 0) : 34;
      return {
        ok: true,
        message: `Exported 2D ${exp} figure as ${fmt.toUpperCase()}`,
        path: outPath,
        format: fmt,
        svg,
        bytes_base64: pdfBytesB64,
        bytes_written: bytesWritten,
        elapsed_ms: 1.9,
      };
    },

    // ---- 2. 1D Advanced NMR, Manual Editing & Batch -------------------------
    nmr_deconvolve_region: (a) => {
      const r = a.req || a || {};
      const hi = Math.max(Number(r.ppm_high ?? 7.30), Number(r.ppm_low ?? 7.05));
      const lo = Math.min(Number(r.ppm_high ?? 7.30), Number(r.ppm_low ?? 7.05));
      const mid = 0.5 * (hi + lo);
      const span = Math.max(0.02, hi - lo);
      const sfo1 = Number(r.sfo1_mhz ?? mock.spectra?.spectrometer_mhz ?? 500.13);
      const model = String(r.model || 'pseudo_voigt');
      const eta = model === 'lorentzian' ? 1.0 : model === 'gaussian' ? 0.0 : 0.68;
      const fwhm = Number(Math.max(0.004, span * 0.09).toFixed(5));
      const components = [
        { center_ppm: Number((mid + span * 0.18).toFixed(4)), amplitude: 0.94, fwhm_ppm: fwhm, fwhm_hz: Number((fwhm * sfo1).toFixed(2)), eta, analytical_area: 0.0156, relative_area_pct: 51.8 },
        { center_ppm: Number((mid - span * 0.18).toFixed(4)), amplitude: 0.88, fwhm_ppm: fwhm, fwhm_hz: Number((fwhm * sfo1).toFixed(2)), eta, analytical_area: 0.0145, relative_area_pct: 48.2 },
      ].slice(0, Math.max(1, Number(r.max_peaks ?? 8)));
      const n = 48;
      const ppm_axis = [];
      const fitted_curve = [];
      const residual = [];
      for (let i = 0; i < n; i++) {
        const x = hi - (i / (n - 1)) * (hi - lo);
        ppm_axis.push(Number(x.toFixed(4)));
        let y = 0;
        for (const c of components) {
          const g = 0.5 * c.fwhm_ppm;
          const u = (x - c.center_ppm) / g;
          y += c.amplitude * (c.eta / (1 + u * u) + (1 - c.eta) * Math.exp(-Math.LN2 * u * u));
        }
        fitted_curve.push(Number(y.toFixed(5)));
        residual.push(Number((0.0008 * Math.sin(i * 0.7)).toFixed(5)));
      }
      return {
        components,
        ppm_axis,
        fitted_curve,
        residual,
        residual_rms: 0.0006,
        r_squared: 0.9991,
        iterations: 16,
        converged: true,
        elapsed_ms: 1.5,
      };
    },
    nmr_detect_impurities: (a) => {
      const r = a.req || a || {};
      const solvent = String(r.solvent || mock.spectra?.solvent || 'CDCl3');
      const nucleus = String(r.nucleus || mock.spectra?.nucleus || '1H');
      const isDmso = /dmso/i.test(solvent);
      const etoac = isDmso
        ? { ch2: 4.03, ac: 1.99, ch3: 1.17, h2o: 3.33 }
        : { ch2: 4.12, ac: 2.05, ch3: 1.26, h2o: 1.56 };
      return {
        solvent,
        nucleus,
        matches: [
          {
            compound: 'Ethyl acetate',
            short_name: 'EtOAc',
            solvent,
            nucleus,
            matched_peaks: [
              { reference: { compound: 'Ethyl acetate', short_name: 'EtOAc', signal_label: 'CH2 (q)', nucleus, shift_ppm: etoac.ch2, multiplicity: 'q', j_hz: 7.1 }, observed_peak_index: 4, observed_ppm: Number((etoac.ch2 + 0.002).toFixed(3)), observed_intensity: 0.14, delta_ppm: 0.002 },
              { reference: { compound: 'Ethyl acetate', short_name: 'EtOAc', signal_label: 'CH3CO (s)', nucleus, shift_ppm: etoac.ac, multiplicity: 's', j_hz: null }, observed_peak_index: 8, observed_ppm: Number((etoac.ac - 0.001).toFixed(3)), observed_intensity: 0.22, delta_ppm: -0.001 },
              { reference: { compound: 'Ethyl acetate', short_name: 'EtOAc', signal_label: 'CH3 (t)', nucleus, shift_ppm: etoac.ch3, multiplicity: 't', j_hz: 7.1 }, observed_peak_index: 12, observed_ppm: Number((etoac.ch3 + 0.001).toFixed(3)), observed_intensity: 0.21, delta_ppm: 0.001 },
            ],
            matched_signal_count: 3,
            expected_signal_count: 3,
            coverage: 1.0,
            mean_abs_delta_ppm: 0.0013,
            confidence: 0.96,
            multi_signal_confirmed: true,
          },
          {
            compound: 'Water',
            short_name: 'H2O',
            solvent,
            nucleus,
            matched_peaks: [
              { reference: { compound: 'Water', short_name: 'H2O', signal_label: 'OH (s)', nucleus, shift_ppm: etoac.h2o, multiplicity: 's', j_hz: null }, observed_peak_index: 10, observed_ppm: Number((etoac.h2o + 0.002).toFixed(3)), observed_intensity: 0.16, delta_ppm: 0.002 },
            ],
            matched_signal_count: 1,
            expected_signal_count: 1,
            coverage: 1.0,
            mean_abs_delta_ppm: 0.002,
            confidence: 0.79,
            multi_signal_confirmed: false,
          },
        ],
        exclusion_windows: [
          [Number((etoac.ch2 - 0.05).toFixed(2)), Number((etoac.ch2 + 0.05).toFixed(2))],
          [Number((etoac.ac - 0.05).toFixed(2)), Number((etoac.ac + 0.05).toFixed(2))],
          [Number((etoac.h2o - 0.05).toFixed(2)), Number((etoac.h2o + 0.05).toFixed(2))],
          [Number((etoac.ch3 - 0.05).toFixed(2)), Number((etoac.ch3 + 0.05).toFixed(2))],
        ],
        elapsed_ms: 0.45,
      };
    },
    nmr_compute_qnmr: (a) => {
      const r = a.req || a || {};
      const mode = r.mode || {
        kind: 'internal_standard',
        std_name: '1,3,5-Trimethoxybenzene',
        std_mass_mg: 8.40,
        std_mw: 168.19,
        std_purity_pct: 99.8,
        std_protons: 3.0,
        std_integral: 3.0,
      };
      const analyte = r.analyte || {
        analyte_name: '(S)-Ibuprofen',
        analyte_mass_mg: 10.65,
        analyte_mw: 206.285,
        signals: [
          { label: "Ar-H (2',6')", ppm: 7.22, num_protons: 2, integral: 1.96 },
          { label: 'alpha-CH', ppm: 3.71, num_protons: 1, integral: 0.975 },
          { label: 'Benzylic CH2', ppm: 2.45, num_protons: 2, integral: 1.95 },
        ],
      };
      const mmolPerArea = mode.kind === 'external_calibration'
        ? Number(mode.calibration_factor_mmol_per_area)
        : ((Number(mode.std_mass_mg) / Number(mode.std_mw)) * (Number(mode.std_purity_pct) / 100) * Number(mode.std_protons)) / Number(mode.std_integral);
      const sampleVol = mode.kind === 'external_calibration' ? Number(mode.sample_volume_ml) : null;
      const signals = (analyte.signals || []).map((s) => {
        const analyte_mmol = (mmolPerArea * Number(s.integral)) / Number(s.num_protons);
        const purity_pct = (100 * analyte_mmol * Number(analyte.analyte_mw)) / Number(analyte.analyte_mass_mg);
        return {
          label: s.label,
          ppm: Number(s.ppm),
          analyte_mmol: Number(analyte_mmol.toFixed(6)),
          purity_pct: Number(purity_pct.toFixed(3)),
        };
      });
      const n = Math.max(1, signals.length);
      const mean_purity_pct = signals.reduce((acc, s) => acc + s.purity_pct, 0) / n;
      const analyte_mmol = signals.reduce((acc, s) => acc + s.analyte_mmol, 0) / n;
      const sd_purity_pct = signals.length > 1
        ? Math.sqrt(signals.reduce((acc, s) => acc + (s.purity_pct - mean_purity_pct) ** 2, 0) / (signals.length - 1))
        : null;
      const rsd_pct = sd_purity_pct !== null && mean_purity_pct > 0 ? (100 * sd_purity_pct) / mean_purity_pct : null;
      const warnings = [];
      if (rsd_pct === null) warnings.push({ kind: 'single_signal' });
      else if (rsd_pct > 2.0) warnings.push({ kind: 'high_rsd', rsd_pct: Number(rsd_pct.toFixed(3)) });
      if (mean_purity_pct > 102.0) {
        warnings.push({ kind: 'mean_purity_above_limit', purity_pct: Number(mean_purity_pct.toFixed(3)) });
      } else {
        for (const s of signals) {
          if (s.purity_pct > 102.0) warnings.push({ kind: 'signal_purity_above_limit', label: s.label, purity_pct: s.purity_pct });
        }
      }
      return {
        analyte_name: analyte.analyte_name,
        signals,
        mean_purity_pct: Number(mean_purity_pct.toFixed(3)),
        sd_purity_pct: sd_purity_pct !== null ? Number(sd_purity_pct.toFixed(3)) : null,
        rsd_pct: rsd_pct !== null ? Number(rsd_pct.toFixed(3)) : null,
        analyte_mmol: Number(analyte_mmol.toFixed(6)),
        concentration_mmol_per_l: sampleVol ? Number(((1000 * analyte_mmol) / sampleVol).toFixed(3)) : null,
        warnings,
      };
    },
    nmr_fit_pseudo2d: (a) => {
      const r = a.req || a || {};
      const kind = String(r.kind || 't1');
      if (kind === 't2') {
        const times = Array.isArray(r.echo_times_s) ? r.echo_times_s : [0.02, 0.06, 0.12, 0.25, 0.5, 1.0];
        const ints = Array.isArray(r.intensities) ? r.intensities : times.map((t) => Math.exp(-t / 0.24));
        const i0 = Math.max(1e-6, ...ints.map(Math.abs));
        const t2 = 0.24;
        return { kind: 't2', t2_s: t2, i0, offset: Number((0.005 * i0).toFixed(6)), r_squared: 0.9989, fitted_curve: times.map((t) => Number((i0 * Math.exp(-t / t2) + 0.005 * i0).toFixed(6))) };
      }
      if (kind === 'dosy') {
        const grads = Array.isArray(r.grad_strengths_t_per_m) ? r.grad_strengths_t_per_m : [0.05, 0.12, 0.20, 0.28, 0.36, 0.45];
        const ints = Array.isArray(r.intensities) ? r.intensities : [1.0, 0.85, 0.62, 0.39, 0.21, 0.09];
        const params = r.params || { nucleus: '1H', delta_s: 0.002, big_delta_s: 0.05, eta_pa_s: 0.000542, temp_k: 298.15 };
        const gamma = params.nucleus === '19F' ? 2.518148e8 : 2.67522187e8;
        const effDelay = Math.max(1e-6, Number(params.big_delta_s) - Number(params.delta_s) / 3);
        const bVals = grads.map((g) => (gamma * Number(params.delta_s) * Number(g)) ** 2 * effDelay);
        const d = 1.18e-9;
        const i0 = Number(ints[0] ?? 1.0);
        const radius = params.eta_pa_s && params.temp_k
          ? (1e10 * 1.380649e-23 * Number(params.temp_k)) / (6 * Math.PI * Number(params.eta_pa_s) * d)
          : null;
        return {
          kind: 'dosy',
          diffusion_m2_per_s: d,
          log10_d: Number(Math.log10(d).toFixed(4)),
          i0,
          hydrodynamic_radius_angstrom: radius !== null ? Number(radius.toFixed(3)) : null,
          r_squared: 0.9994,
          b_values_s_per_m2: bVals,
          fitted_curve: bVals.map((b) => Number((i0 * Math.exp(-d * b)).toFixed(6))),
        };
      }
      if (kind === 'kinetics') {
        const times = Array.isArray(r.times_s) ? r.times_s : [0, 600, 1200, 2400, 3600, 7200];
        const rAreas = Array.isArray(r.reactant_areas) ? r.reactant_areas : [100, 78, 60, 36, 22, 5];
        const pAreas = Array.isArray(r.product_areas) ? r.product_areas : [0, 22, 40, 64, 78, 95];
        const conversion_pct = rAreas.map((ra, i) => {
          const pa = Number(pAreas[i] ?? 0);
          const tot = Number(ra) + pa;
          return tot > 0 ? Number(((100 * pa) / tot).toFixed(2)) : 0;
        });
        const k = 4.2e-4;
        return {
          kind: 'kinetics',
          conversion_pct,
          k_per_s: k,
          t_half_s: Number((Math.LN2 / k).toFixed(2)),
          initial_reactant_fraction: 1.0,
          r_squared: 0.9982,
          fitted_curve: times.map((t) => Number((100 * (1 - Math.exp(-k * Number(t)))).toFixed(2))),
        };
      }
      const delays = Array.isArray(r.delays_s) ? r.delays_s : [0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0];
      const ints = Array.isArray(r.intensities) ? r.intensities : delays.map((t) => 1 - 2 * Math.exp(-t / 1.42));
      const i0 = Math.max(1e-6, ...ints.map(Math.abs));
      const t1 = 1.42;
      return {
        kind: 't1',
        t1_s: t1,
        i0,
        inversion_efficiency_alpha: 0.985,
        r_squared: 0.9992,
        fitted_curve: delays.map((t) => Number((i0 * (1 - 2 * 0.985 * Math.exp(-Number(t) / t1))).toFixed(6))),
      };
    },
    nmr_batch_process_folder: (a) => {
      const r = a.req || a || {};
      const root = String(r.root_folder || '2026-12-24_Ibuprofen_Batch');
      const firstId = mock.compounds[0]?.id || 'cmpd_001';
      const allSamples = [
        {
          id: 'grp-1a',
          sampleCode: '1a',
          folderPath: `${root}/1a_Ibuprofen`,
          solvent: 'CDCl3',
          frequencyMhz: 500,
          experiments: [
            { id: '1a-10', kind: '1H', expno: '10', pulseProgram: 'zg30', enabled: true },
            { id: '1a-11', kind: '13C', expno: '11', pulseProgram: 'zgpg30', enabled: true },
            { id: '1a-12', kind: 'DEPT', expno: '12', pulseProgram: 'deptsp135', enabled: true },
            { id: '1a-13', kind: 'HSQC', expno: '13', pulseProgram: 'hsqcedetgpsisp2.3', enabled: true },
            { id: '1a-14', kind: 'HMBC', expno: '14', pulseProgram: 'hmbcgplpndqf', enabled: true },
          ],
          matchedCompoundId: firstId,
          matchConfidence: 0.97,
          matchSource: 'auto',
          impurities: [
            { name: 'EtOAc', percentLabel: '3.2%', shiftsPpm: [4.12, 2.05, 1.26], severity: 'moderate' },
            { name: 'H2O', shiftsPpm: [1.56], severity: 'trace' },
          ],
          status: 'imported',
          selected: true,
        },
        {
          id: 'grp-1b',
          sampleCode: '1b',
          folderPath: `${root}/1b_Aspirin`,
          solvent: 'CDCl3',
          frequencyMhz: 500,
          experiments: [
            { id: '1b-10', kind: '1H', expno: '10', pulseProgram: 'zg30', enabled: true },
            { id: '1b-11', kind: '13C', expno: '11', pulseProgram: 'zgpg30', enabled: true },
            { id: '1b-12', kind: 'HSQC', expno: '12', pulseProgram: 'hsqcedetgpsisp2.3', enabled: true },
          ],
          matchedCompoundId: mock.compounds[1]?.id || null,
          matchConfidence: mock.compounds[1] ? 0.92 : null,
          matchSource: mock.compounds[1] ? 'auto' : 'unmatched',
          impurities: [
            { name: 'DCM', shiftsPpm: [5.30], severity: 'trace' },
            { name: 'H2O', shiftsPpm: [1.56], severity: 'trace' },
          ],
          status: 'imported',
          selected: true,
        },
      ];
      const filterIds = Array.isArray(r.sample_ids) && r.sample_ids.length > 0 ? new Set(r.sample_ids) : null;
      const samples = filterIds ? allSamples.filter((s) => filterIds.has(s.id) || filterIds.has(s.sampleCode)) : allSamples;
      for (const s of samples) {
        if (!s.matchedCompoundId) continue;
        const list = mock.compoundSpectra.get(s.matchedCompoundId) || [];
        for (const exp of s.experiments) {
          const specId = `batch_${exp.id}`;
          if (!list.some((item) => item.id === specId)) {
            const is2d = exp.kind === 'HSQC' || exp.kind === 'HMBC' || exp.kind === 'COSY';
            list.push({
              id: specId,
              compound_id: s.matchedCompoundId,
              name: `${s.sampleCode} ${exp.kind} (${s.frequencyMhz} MHz)`,
              dimension: is2d ? '2d' : '1d',
              nucleus: is2d ? '1H-13C' : exp.kind,
              experiment: is2d ? exp.kind : null,
              spectrometer_mhz: s.frequencyMhz,
              solvent: s.solvent,
              pulprog: exp.pulseProgram,
              vendor: is2d ? 'bruker_2d' : 'bruker',
              source_path: `${s.folderPath}/${exp.expno}`,
            });
          }
        }
        mock.compoundSpectra.set(s.matchedCompoundId, list);
      }
      const totalExps = samples.reduce((acc, s) => acc + s.experiments.length, 0);
      return {
        ok: true,
        root_folder: root,
        samples,
        scanned_count: totalExps,
        processed_count: totalExps,
        failed_count: 0,
        truncated_at_limit: false,
        items: samples.flatMap((s) =>
          s.experiments.map((exp) => {
            const is2d = exp.kind === 'HSQC' || exp.kind === 'HMBC' || exp.kind === 'COSY';
            const is13c = exp.kind === '13C' || exp.kind === 'DEPT';
            return {
              id: `batch_${exp.id}`,
              name: `${s.sampleCode} ${exp.kind} (${exp.expno})`,
              relative_path: `${s.sampleCode}/${exp.expno}`,
              vendor: is2d ? 'bruker_2d' : 'bruker',
              nucleus: is2d ? '1H-13C' : exp.kind,
              spectrometer_mhz: s.frequencyMhz,
              solvent: s.solvent || null,
              pulse_program: exp.pulseProgram || null,
              num_points: is2d ? 1024 : 65536,
              ppm_min: is13c ? -10.0 : -0.5,
              ppm_max: is13c ? 220.0 : 12.5,
              top_peaks: is13c
                ? [
                    { ppm: 180.5, intensity: 0.72, snr: 84.0 },
                    { ppm: 129.4, intensity: 1.0, snr: 142.0 },
                    { ppm: 45.1, intensity: 0.85, snr: 110.0 },
                  ]
                : [
                    { ppm: 7.22, intensity: 1.0, snr: 165.0 },
                    { ppm: 3.71, intensity: 0.58, snr: 92.0 },
                    { ppm: 2.45, intensity: 0.88, snr: 138.0 },
                  ],
              impurities: s.impurities.map((imp) => ({
                compound: imp.name,
                short_name: imp.name,
                solvent: s.solvent || 'CDCl3',
                nucleus: is2d ? '1H-13C' : exp.kind,
                matched_peaks: (imp.shiftsPpm || []).map((ppm) => ({
                  label: imp.name,
                  expected_ppm: ppm,
                  observed_ppm: ppm,
                  delta_ppm: 0.0,
                  observed_intensity: 0.25,
                })),
                matched_signal_count: (imp.shiftsPpm || []).length,
                expected_signal_count: Math.max(1, (imp.shiftsPpm || []).length),
                coverage: 1.0,
                mean_abs_delta_ppm: 0.004,
                confidence: 0.95,
                multi_signal_confirmed: (imp.shiftsPpm || []).length > 1,
              })),
              status: 'ok',
              error: null,
            };
          }),
        ),
        imported_samples: samples.length,
        imported_experiments: totalExps,
        matched_compounds: samples.filter((s) => s.matchedCompoundId).length,
        impurities_flagged: samples.reduce((acc, s) => acc + s.impurities.length, 0),
        elapsed_ms: 5.4,
        message: `Processed ${samples.length} sample groups (${totalExps} experiments) from ${root}`,
      };
    },
    spectra_pick_2d_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      return a?.folder === false
        ? 'tests/oracle/fixtures/ibuprofen_HSQC.ft2'
        : 'tests/oracle/fixtures/ibuprofen_HSQC';
    },
    spectra_pick_mzml_dialog: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      return 'tests/oracle/fixtures/ibuprofen_hrms.mzML';
    },
    spectra_pick_batch_folder_dialog: () => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      return '/tmp/mock-batch-nmr';
    },
    export_pick_save_path_dialog: (a) => {
      if (mock.nextDialogCancel) {
        mock.nextDialogCancel = false;
        return null;
      }
      let defaultName = String(a.defaultName || a.default_name || 'export.bin').trim() || 'export.bin';
      const exts = Array.isArray(a.extensions)
        ? a.extensions.map((e) => String(e).trim().replace(/^\./, '').toLowerCase()).filter(Boolean)
        : [];
      if (exts.length > 0) {
        const lower = defaultName.toLowerCase();
        if (!exts.some((ext) => lower.endsWith(`.${ext}`))) {
          defaultName = `${defaultName}.${exts[0]}`;
        }
      }
      return `/tmp/mock-exports/${defaultName}`;
    },
    write_autosave_snapshot: () => {
      if (mock.autosaveRecovery.has_recovery && !mock.autosaveWrittenThisSession) {
        mock.recoveryPending = true;
      }
      if (!mock.dirty || mock.recoveryPending) {
        return emptyAutosaveRecoveryInfo();
      }
      mock.autosaveWrittenThisSession = true;
      mock.autosaveRecovery = {
        has_recovery: true,
        recovery_path: '/tmp/mock-autosave/recovery.chemz',
        document_name: mock.documentName,
        saved_at_iso: new Date().toISOString(),
        compound_count: mock.compounds.length,
        byte_size: 4096 + mock.compounds.length * 512,
      };
      return { ...mock.autosaveRecovery };
    },
    nmr_add_manual_peak: (a) => {
      const ppm = Number(a.ppm ?? 3.71);
      const id = `pk_${mock.nextManualPeakNum++}`;
      mock.manualPeaks.push({ id, ppm, intensity: 0.86, label: `${ppm.toFixed(2)} ppm`, manual: true });
      mock.manualPeaks.sort((x, y) => y.ppm - x.ppm);
      mock.dirty = true;
      return mock.manualPeaks.map((p) => ({ ...p }));
    },
    nmr_delete_manual_peak: (a) => {
      const peakId = String(a.peakId || a.peak_id || '');
      const before = mock.manualPeaks.length;
      mock.manualPeaks = mock.manualPeaks.filter((p) => p.id !== peakId);
      if (mock.manualPeaks.length === before) {
        throw new Error(`manual peak not found: ${peakId}`);
      }
      mock.dirty = true;
      return mock.manualPeaks.map((p) => ({ ...p }));
    },
    nmr_edit_multiplet: (a) => {
      const r = a.req || a || {};
      if (mock.multiplets.length === 0) handlers.spectra_analyze_multiplets({});
      const target = mock.multiplets.find((m) => m.id === r.id);
      if (!target) {
        throw new Error(`multiplet not found: ${r.id}`);
      }
      if (typeof r.label === 'string' && r.label.trim()) target.label = r.label.trim();
      if (typeof r.ppm_high === 'number') target.ppm_high = r.ppm_high;
      if (typeof r.ppm_low === 'number') target.ppm_low = r.ppm_low;
      if (typeof r.ppm_high === 'number' || typeof r.ppm_low === 'number') {
        target.ppm_center = Number((0.5 * (target.ppm_high + target.ppm_low)).toFixed(4));
      }
      if (typeof r.multiplicity === 'string' && r.multiplicity.trim()) target.multiplicity = r.multiplicity.trim();
      if (Array.isArray(r.j_hz)) target.j_hz = r.j_hz.map(Number);
      if (typeof r.normalized_h === 'number') target.normalized_h = r.normalized_h;
      mock.dirty = true;
      return mock.multiplets.map((m) => ({ ...m }));
    },
    nmr_merge_multiplets: (a) => {
      const ids = Array.isArray(a.ids) ? a.ids : [];
      if (ids.length < 2) {
        throw new Error('merge requires at least 2 multiplet ids');
      }
      if (mock.multiplets.length === 0) handlers.spectra_analyze_multiplets({});
      const matched = mock.multiplets.filter((m) => ids.includes(m.id));
      if (matched.length < 2) {
        throw new Error('merge requires at least 2 matching multiplets');
      }
      const hi = Math.max(...matched.map((m) => m.ppm_high));
      const lo = Math.min(...matched.map((m) => m.ppm_low));
      const rawArea = matched.reduce((acc, m) => acc + (m.raw_area || 0), 0);
      const normH = matched.reduce((acc, m) => acc + (m.normalized_h ?? m.raw_area ?? 0), 0);
      const merged = {
        id: matched[0].id,
        label: matched[0].label || matched[0].id,
        k_start: Math.min(...matched.map((m) => m.k_start || 0)),
        k_end: Math.max(...matched.map((m) => m.k_end || 0)),
        ppm_center: Number((0.5 * (hi + lo)).toFixed(4)),
        ppm_high: hi,
        ppm_low: lo,
        raw_area: Number(rawArea.toFixed(3)),
        normalized_h: Number(normH.toFixed(2)),
        lines_hz: matched.flatMap((m) => m.lines_hz || []),
        multiplicity: 'm',
        j_hz: [],
      };
      const firstIdx = mock.multiplets.findIndex((m) => m.id === matched[0].id);
      mock.multiplets = mock.multiplets.filter((m) => !ids.includes(m.id));
      mock.multiplets.splice(Math.max(0, firstIdx), 0, merged);
      mock.dirty = true;
      return mock.multiplets.map((m) => ({ ...m }));
    },
    nmr_split_multiplet: (a) => {
      const id = String(a.id || '');
      const rawSplit = a.splitPpm ?? a.split_ppm;
      const splitPpm = Number(rawSplit);
      if (mock.multiplets.length === 0) handlers.spectra_analyze_multiplets({});
      const idx = mock.multiplets.findIndex((m) => m.id === id);
      if (idx < 0) {
        throw new Error(`multiplet not found: ${id}`);
      }
      const m = mock.multiplets[idx];
      if (rawSplit !== undefined && rawSplit !== null && (!Number.isFinite(splitPpm) || splitPpm >= m.ppm_high || splitPpm <= m.ppm_low)) {
        throw new Error(`split ppm ${rawSplit} out of multiplet bounds (${m.ppm_low}..${m.ppm_high})`);
      }
      const cut = Number.isFinite(splitPpm) && splitPpm < m.ppm_high && splitPpm > m.ppm_low
        ? splitPpm
        : 0.5 * (m.ppm_high + m.ppm_low);
      const fracLeft = (m.ppm_high - cut) / Math.max(1e-6, m.ppm_high - m.ppm_low);
      const fracRight = 1 - fracLeft;
      const idA = `M${mock.nextMultipletNum++}`;
      const idB = `M${mock.nextMultipletNum++}`;
      const mLeft = {
        ...m,
        id: idA,
        label: idA,
        ppm_high: m.ppm_high,
        ppm_low: cut,
        ppm_center: Number((0.5 * (m.ppm_high + cut)).toFixed(4)),
        raw_area: Number((m.raw_area * fracLeft).toFixed(3)),
        normalized_h: m.normalized_h != null ? Number((m.normalized_h * fracLeft).toFixed(2)) : null,
      };
      const mRight = {
        ...m,
        id: idB,
        label: idB,
        ppm_high: cut,
        ppm_low: m.ppm_low,
        ppm_center: Number((0.5 * (cut + m.ppm_low)).toFixed(4)),
        raw_area: Number((m.raw_area * fracRight).toFixed(3)),
        normalized_h: m.normalized_h != null ? Number((m.normalized_h * fracRight).toFixed(2)) : null,
      };
      mock.multiplets.splice(idx, 1, mLeft, mRight);
      mock.dirty = true;
      return mock.multiplets.map((m) => ({ ...m }));
    },
    nmr_update_processing_params: (a) => {
      const r = a.req || a || {};
      if (!mock.spectra) mock.spectra = spectraDto('tests/oracle/fixtures/bmrb/bmse000427_1H');
      for (const k of ['ph0_deg', 'ph1_deg', 'pivot_ppm', 'arpls_enabled', 'arpls_log10_lambda', 'lb_hz', 'zf_factor']) {
        if (k in r && r[k] !== undefined && r[k] !== null) mock.spectra[k] = r[k];
      }
      if (typeof r.apodization === 'string' && r.apodization.trim()) {
        mock.spectra.window_fn = r.apodization.trim().toUpperCase();
      }
      if (typeof r.gb === 'number') mock.spectra.window_gb = r.gb;
      if (typeof r.ssb === 'number') mock.spectra.window_ssb = r.ssb;
      if (typeof r.dc_offset === 'boolean') mock.spectra.dc_offset = r.dc_offset;
      if (typeof r.digital_filter === 'string') mock.spectra.digital_filter = r.digital_filter;
      if (typeof r.zero_fill_size === 'number' && r.zero_fill_size > 0) {
        mock.spectra.num_points = r.zero_fill_size;
      }
      if (typeof r.baseline_method === 'string' && r.baseline_method.trim()) {
        const bm = r.baseline_method.trim().toLowerCase();
        mock.spectra.baseline_method = bm;
        if (bm === 'none' || bm === 'spline') {
          mock.spectra.arpls_enabled = false;
          if (bm === 'none') mock.spectra.manual_baseline_knots_ppm = [];
        } else {
          mock.spectra.arpls_enabled = true;
          if (r.manual_baseline_knots_ppm === undefined) {
            mock.spectra.manual_baseline_knots_ppm = [];
          }
        }
      }
      if (Array.isArray(r.manual_baseline_knots_ppm)) {
        mock.spectra.manual_baseline_knots_ppm = r.manual_baseline_knots_ppm
          .map(Number)
          .filter(Number.isFinite)
          .sort((x, y) => y - x);
      }
      if (r.auto_reference) {
        mock.spectra.solvent_ref_matched = true;
      }
      if (typeof r.manual_shift_delta_ppm === 'number') {
        const prev = mock.spectra.manual_shift_delta_ppm || 0;
        const diff = r.manual_shift_delta_ppm - prev;
        mock.spectra.manual_shift_delta_ppm = r.manual_shift_delta_ppm;
        mock.spectra.offset_ppm += diff;
        mock.spectra.ppm_left += diff;
        mock.spectra.ppm_right += diff;
      }
      mock.dirty = true;
      return {
        ...mock.spectra,
        manual_baseline_knots_ppm: [...(mock.spectra.manual_baseline_knots_ppm || [])],
        manual_peaks: mock.manualPeaks.map((p) => ({ ...p })),
      };
    },

    // ---- 3. LC-MS / HRMS .mzML ----------------------------------------------
    ms_load_mzml: (a) => {
      const filePath = String(a.path || 'tests/oracle/fixtures/ibuprofen_hrms.mzML');
      const rt_min = [];
      const ticInt = [];
      const bpcInt = [];
      for (let i = 0; i <= 60; i++) {
        const rt = Number((0.5 + i * 0.1).toFixed(2));
        const ibuPeak = 9.8e5 * Math.exp(-(((rt - 4.28) / 0.085) ** 2));
        const etoacPeak = 1.4e5 * Math.exp(-(((rt - 1.65) / 0.09) ** 2));
        const base = 1.1e4;
        const y = Math.round(base + ibuPeak + etoacPeak);
        rt_min.push(rt);
        ticInt.push(y);
        bpcInt.push(Math.round(y * 0.72));
      }
      const run = {
        id: 'mzml_run_1',
        loaded_path: filePath,
        name: filePath.split('/').pop() || 'ibuprofen_hrms.mzML',
        sha256: 'e2e-mock-mzml-sha256',
        spectrum_count: 180,
        ms1_count: 150,
        ms2_count: 30,
        polarity: 'Positive',
        rt_min_start: 0.5,
        rt_min_end: 6.5,
        mz_min: 50.0,
        mz_max: 600.0,
        tic: { id: 'TIC', kind: 'Tic', rt_min, intensities: ticInt, target_mz: null, apex_rt_min: 4.28, apex_intensity: 9.91e5, total_area: 2.41e5 },
        bpc: { id: 'BPC', kind: 'Bpc', rt_min, intensities: bpcInt, target_mz: null, apex_rt_min: 4.28, apex_intensity: 7.14e5, total_area: 1.74e5 },
        apex_spectrum: {
          id: 'scan=112',
          index: 111,
          ms_level: 1,
          retention_time_min: 4.28,
          polarity: 'Positive',
          representation: 'Centroid',
          tic: 9.91e5,
          base_peak_mz: 207.1381,
          base_peak_intensity: 7.14e5,
          precursor_mz: null,
          mz: [89.0598, 161.1325, 207.1381, 208.14145, 209.1447, 229.1200],
          intensities: [2.4e4, 1.12e5, 7.14e5, 1.021e5, 9.92e3, 8.6e4],
        },
        elapsed_ms: 2.3,
      };
      mock.mzml = run;
      return run;
    },
    ms_extract_eic: (a) => {
      const r = a.req || a || {};
      if (!mock.mzml) {
        throw new Error('no active .mzML LC-HRMS/MS run is loaded; load an .mzML file first');
      }
      const targetMz = Number(r.target_mz ?? 207.138);
      const isEtOAc = Math.abs(targetMz - 89.06) < 0.5;
      const apexRt = isEtOAc ? 1.65 : Math.abs(targetMz - 207.14) < 30 || Math.abs(targetMz - 181.05) < 30 ? 4.28 : 3.42;
      const apexAmp = isEtOAc ? 1.15e5 : 7.14e5;
      const sigma = 0.085;
      const rt_min = [];
      const intensities = [];
      for (let i = 0; i <= 60; i++) {
        const rt = Number((0.5 + i * 0.1).toFixed(2));
        const y = Math.round(800 + apexAmp * Math.exp(-(((rt - apexRt) / sigma) ** 2)));
        rt_min.push(rt);
        intensities.push(y);
      }
      let totalArea = 0;
      for (let i = 0; i < rt_min.length - 1; i++) {
        totalArea += 0.5 * (intensities[i] + intensities[i + 1]) * (rt_min[i + 1] - rt_min[i]);
      }
      return {
        trace: {
          id: `EIC_${targetMz.toFixed(4)}`,
          kind: 'Eic',
          rt_min,
          intensities,
          target_mz: targetMz,
          apex_rt_min: apexRt,
          apex_intensity: Math.round(800 + apexAmp),
          total_area: Number(totalArea.toFixed(1)),
        },
        main_peak: {
          rt_start_min: Number((apexRt - 0.25).toFixed(2)),
          rt_end_min: Number((apexRt + 0.25).toFixed(2)),
          apex_rt_min: apexRt,
          apex_intensity: Math.round(800 + apexAmp),
          area: Number((totalArea * 0.96).toFixed(1)),
          fwhm_min: 0.14,
        },
        target_mz: targetMz,
        tolerance_ppm: r.tolerance_ppm ?? 5.0,
        tolerance_da: r.tolerance_da ?? null,
        elapsed_ms: 0.7,
      };
    },
    ms_match_hrms_envelope: (a) => {
      const r = a.req || a || {};
      const tol = Number(r.tolerance_ppm ?? 5.0);
      const theo = Array.isArray(r.theoretical_peaks) && r.theoretical_peaks.length > 0
        ? r.theoretical_peaks
        : [
            [207.13796, 100.0],
            [208.14131, 14.3],
            [209.14450, 1.38],
          ];
      const peak_matches = theo.map(([mz, rel], idx) => {
        const deltaDa = 0.00014 + idx * 0.00002;
        const obsMz = Number((Number(mz) + deltaDa).toFixed(5));
        const errPpm = Number((((obsMz - Number(mz)) / Number(mz)) * 1e6).toFixed(3));
        const errMda = Number(((obsMz - Number(mz)) * 1000).toFixed(3));
        return {
          theoretical_mz: Number(mz),
          theoretical_intensity: Number(rel),
          observed_mz: obsMz,
          observed_intensity: Number((Number(rel) * (1 - idx * 0.004)).toFixed(3)),
          mass_error_ppm: errPpm,
          mass_error_mda: errMda,
        };
      });
      const absErrs = peak_matches.map((p) => Math.abs(p.mass_error_ppm));
      const meanErr = absErrs.reduce((acc, v) => acc + v, 0) / Math.max(1, absErrs.length);
      const maxErr = Math.max(...absErrs);
      const passed = maxErr <= tol;
      return {
        tolerance_ppm: tol,
        monoisotopic_error_ppm: peak_matches[0]?.mass_error_ppm ?? 0.68,
        mean_abs_error_ppm: Number(meanErr.toFixed(3)),
        max_abs_error_ppm: Number(maxErr.toFixed(3)),
        isotope_cosine: 0.9994,
        matched_peaks: peak_matches.length,
        total_peaks: peak_matches.length,
        peak_matches,
        passed,
        summary: passed
          ? `HRMS match passed: +${(peak_matches[0]?.mass_error_ppm ?? 0.68).toFixed(2)} ppm error, isotope cosine 0.9994 (${peak_matches.length}/${peak_matches.length} peaks)`
          : `HRMS mass error ${maxErr.toFixed(2)} ppm exceeds tolerance ${tol.toFixed(1)} ppm`,
        formula: r.formula || 'C13H19O2+',
        adduct: r.adduct || 'M+H',
        elapsed_ms: 0.55,
      };
    },

    // ---- 4. 3D Conformers, Biopolymers, Mechanisms, TLC, Publishing, CASE ---
    chem_generate_etkdg_ensemble: (a) => {
      const r = a.req || a || {};
      const c = activeCompound();
      const smiles = String(r.smiles || c.smiles || 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O');
      const maxConfs = Math.max(1, Math.min(20, Number(r.max_confs ?? 3)));
      const tempK = Number(r.temperature_k ?? 298.15);
      const baseAtoms = [
        { index: 0, atomic_num: 6, symbol: 'C', x: 0.0, y: 1.39, z: 0.02 },
        { index: 1, atomic_num: 6, symbol: 'C', x: 1.21, y: 0.69, z: -0.04 },
        { index: 2, atomic_num: 6, symbol: 'C', x: 1.21, y: -0.7, z: -0.02 },
        { index: 3, atomic_num: 6, symbol: 'C', x: 0.0, y: -1.39, z: 0.03 },
        { index: 4, atomic_num: 6, symbol: 'C', x: -1.21, y: -0.69, z: 0.06 },
        { index: 5, atomic_num: 6, symbol: 'C', x: -1.21, y: 0.7, z: 0.05 },
        { index: 6, atomic_num: 6, symbol: 'C', x: 2.52, y: -1.46, z: -0.18 },
        { index: 7, atomic_num: 6, symbol: 'C', x: 3.68, y: -0.58, z: -0.64 },
        { index: 8, atomic_num: 8, symbol: 'O', x: 4.81, y: -1.04, z: -0.78 },
        { index: 9, atomic_num: 1, symbol: 'H', x: 2.38, y: -2.26, z: -0.92 },
        { index: 10, atomic_num: 1, symbol: 'H', x: 0.0, y: -2.47, z: 0.05 },
      ];
      const baseBonds = [
        { begin_idx: 0, end_idx: 1, order: 4 },
        { begin_idx: 1, end_idx: 2, order: 4 },
        { begin_idx: 2, end_idx: 3, order: 4 },
        { begin_idx: 3, end_idx: 4, order: 4 },
        { begin_idx: 4, end_idx: 5, order: 4 },
        { begin_idx: 5, end_idx: 0, order: 4 },
        { begin_idx: 2, end_idx: 6, order: 1 },
        { begin_idx: 6, end_idx: 7, order: 1 },
        { begin_idx: 7, end_idx: 8, order: 2 },
        { begin_idx: 6, end_idx: 9, order: 1 },
        { begin_idx: 3, end_idx: 10, order: 1 },
      ];
      const rt = 0.001987204 * tempK;
      const energies = Array.from({ length: maxConfs }, (_, k) => Number((14.21 + k * 0.42).toFixed(3)));
      const rawWeights = energies.map((e) => Math.exp(-(e - energies[0]) / rt));
      const zSum = rawWeights.reduce((acc, w) => acc + w, 0);
      const conformers = energies.map((e, k) => ({
        energy_kcal: e,
        rel_energy_kcal: Number((e - energies[0]).toFixed(3)),
        boltzmann_weight: Number((rawWeights[k] / zSum).toFixed(4)),
        force_field: 'mmff94s',
        atoms: baseAtoms.map((at) => ({
          ...at,
          z: Number((at.z + (at.index >= 6 ? k * 0.18 : 0)).toFixed(4)),
        })),
        bonds: baseBonds.map((b) => ({ ...b })),
      }));
      const ensemble = {
        smiles,
        method: 'etkdgv3_mmff94s',
        temperature_k: tempK,
        conformers,
        noe_distances: [
          { atom_i: 9, atom_j: 10, heavy_parent_i: 6, heavy_parent_j: 3, r_eff_angstrom: 2.64, min_distance_angstrom: 2.52, max_distance_angstrom: 2.86, relative_intensity: 0.189, intensity_class: 'medium', bond_separation: 4 },
        ],
        elapsed_ms: 4.8,
      };
      mock.lastConformerEnsemble = ensemble;
      return ensemble;
    },
    chem_measure_3d_geometry: (a) => {
      const r = a.req || a || {};
      const indices = Array.isArray(r.atom_indices) ? r.atom_indices.map(Number) : [0, 1];
      const confIdx = Number(r.conformer_index ?? 0);
      const atoms = Array.isArray(r.atoms) && r.atoms.length > 0
        ? r.atoms
        : (mock.lastConformerEnsemble?.conformers?.[confIdx]?.atoms ||
            handlers.chem_generate_etkdg_ensemble({ max_confs: 1 }).conformers[0].atoms);
      const pt = (idx) => atoms[idx] || { x: idx * 1.4, y: 0, z: 0 };
      const sub = (u, v) => ({ x: u.x - v.x, y: u.y - v.y, z: u.z - v.z });
      const dot = (u, v) => u.x * v.x + u.y * v.y + u.z * v.z;
      const cross = (u, v) => ({ x: u.y * v.z - u.z * v.y, y: u.z * v.x - u.x * v.z, z: u.x * v.y - u.y * v.x });
      const norm = (u) => Math.hypot(u.x, u.y, u.z);

      if (indices.length === 2) {
        const d = norm(sub(pt(indices[1]), pt(indices[0])));
        const val = Number(d.toFixed(4));
        return { kind: 'distance', atom_indices: indices, value: val, unit: 'angstrom', distance_angstrom: val, angle_deg: null, dihedral_deg: null, conformation_class: null };
      }
      if (indices.length === 3) {
        const u = sub(pt(indices[0]), pt(indices[1]));
        const v = sub(pt(indices[2]), pt(indices[1]));
        const cosA = Math.max(-1, Math.min(1, dot(u, v) / Math.max(1e-9, norm(u) * norm(v))));
        const deg = Number(((Math.acos(cosA) * 180) / Math.PI).toFixed(2));
        return { kind: 'angle', atom_indices: indices, value: deg, unit: 'deg', distance_angstrom: null, angle_deg: deg, dihedral_deg: null, conformation_class: null };
      }
      const p0 = pt(indices[0] ?? 0), p1 = pt(indices[1] ?? 1), p2 = pt(indices[2] ?? 2), p3 = pt(indices[3] ?? 3);
      const b0 = sub(p0, p1), b1 = sub(p2, p1), b2 = sub(p3, p2);
      const b1Len = Math.max(1e-9, norm(b1));
      const b1u = { x: b1.x / b1Len, y: b1.y / b1Len, z: b1.z / b1Len };
      const v = sub(b0, { x: b1u.x * dot(b0, b1u), y: b1u.y * dot(b0, b1u), z: b1u.z * dot(b0, b1u) });
      const w = sub(b2, { x: b1u.x * dot(b2, b1u), y: b1u.y * dot(b2, b1u), z: b1u.z * dot(b2, b1u) });
      const x = dot(v, w);
      const y = dot(cross(b1u, v), w);
      const deg = Number(((Math.atan2(y, x) * 180) / Math.PI).toFixed(2));
      const absD = Math.abs(deg);
      const conformation_class = absD <= 30 ? 'synperiplanar' : absD <= 90 ? 'synclinal' : absD <= 150 ? 'anticlinal' : 'antiperiplanar';
      return { kind: 'dihedral', atom_indices: indices, value: deg, unit: 'deg', distance_angstrom: null, angle_deg: null, dihedral_deg: deg, conformation_class };
    },
    chem_build_helm_biopolymer: (a) => {
      const r = a.req || a || {};
      const seq = String(r.sequence || 'Ala-Gly-Ser').trim();
      const kind = String(r.kind || 'peptide');
      const cyclic = Boolean(r.cyclic);
      const isOligo = kind === 'dna' || kind === 'rna' || kind === 'modified_oligo';
      if (isOligo) {
        const raw = seq.replace(/^5'-?/i, '').replace(/-?3'$/i, '');
        const tokens = raw.split('*').flatMap((part, idx, arr) => {
          const matches = part.match(/[mfdl+]?[ACGTU]/gi) || ['A'];
          return matches.map((tok, j) => ({
            tok,
            ps: j === matches.length - 1 && idx < arr.length - 1,
          }));
        });
        const beads = tokens.map((t, i) => {
          const base = t.tok.slice(-1).toUpperCase();
          const pref = t.tok.length > 1 ? t.tok[0].toLowerCase() : '';
          const sugar = pref === 'm' ? 'two_prime_o_me' : pref === 'f' ? 'two_prime_f' : pref === 'l' || pref === '+' ? 'lna' : kind === 'dna' ? 'deoxyribose' : 'ribose';
          return {
            index: i + 1,
            symbol: t.tok,
            short_code: t.tok,
            name: `${sugar} ${base}`,
            is_d_isomer: false,
            sugar,
            next_linkage: i === tokens.length - 1 ? 'terminal' : t.ps ? 'phosphorothioate' : 'phosphodiester',
            color_hex: pref === 'm' ? '#7c3aed' : pref === 'f' ? '#0891b2' : '#2563eb',
            position: { x: i * 36, y: 0 },
          };
        });
        const helmBody = beads.map((b, i) => {
          const s = b.sugar === 'deoxyribose' ? 'd' : b.sugar === 'two_prime_o_me' ? '[mR]' : b.sugar === 'two_prime_f' ? '[fR]' : 'R';
          const base = b.symbol.slice(-1).toUpperCase();
          const link = i === beads.length - 1 ? '' : b.next_linkage === 'phosphorothioate' ? '[sP]' : 'P';
          return `${s}(${base})${link}`;
        }).join('.');
        const mono = Number((beads.length * 329.05 + 18.01).toFixed(5));
        const avg = Number((beads.length * 329.21 + 18.015).toFixed(3));
        const pMass = 1.0072764;
        const smiles = 'Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]1O';
        const formula = `C${beads.length * 10}H${beads.length * 13}N${beads.length * 4}O${beads.length * 6}P${Math.max(0, beads.length - 1)}`;
        if (r.insert_into_canvas) {
          const c = activeCompound();
          c.undoStack.push(snapshotCompound(c));
          c.redoStack = [];
          c.cleared = false;
          c.smiles = smiles;
          c.formula = formula;
          c.ciaaw_mw = avg;
          c.codata_exact_mass = mono;
          c.extraBonds.push({ x1: 42, y1: 0, x2: 58, y2: 0, order: 1, stereo: 0 });
          mock.dirty = true;
        }
        return {
          kind,
          normalized_sequence: seq,
          helm: `RNA1{${helmBody}}$$$$`,
          cyclic,
          smiles,
          scene: buildSceneJson(activeCompound()),
          beads,
          monomer_count: beads.length,
          formula,
          element_counts: { C: beads.length * 10, H: beads.length * 13, N: beads.length * 4, O: beads.length * 6, P: Math.max(0, beads.length - 1) },
          monoisotopic_mass: mono,
          average_mw: avg,
          esi_envelope: [
            { label: '[M+H]+', charge: 1, mz: Number((mono + pMass).toFixed(5)), average_mz: Number((avg + pMass).toFixed(3)) },
            { label: '[M+2H]2+', charge: 2, mz: Number(((mono + 2 * pMass) / 2).toFixed(5)), average_mz: Number(((avg + 2 * pMass) / 2).toFixed(3)) },
            { label: '[M-H]-', charge: -1, mz: Number((mono - pMass).toFixed(5)), average_mz: Number((avg - pMass).toFixed(3)) },
            { label: '[M-2H]2-', charge: -2, mz: Number(((mono - 2 * pMass) / 2).toFixed(5)), average_mz: Number(((avg - 2 * pMass) / 2).toFixed(3)) },
          ],
          elapsed_ms: 1.1,
        };
      }
      const threeAaSet = new Set(['ala', 'arg', 'asn', 'asp', 'cys', 'glu', 'gln', 'gly', 'his', 'ile', 'leu', 'lys', 'met', 'phe', 'pro', 'ser', 'thr', 'trp', 'tyr', 'val']);
      let unwrappedPep = seq;
      const helmPep = /^PEPTIDE\d+\{([^}]+)\}\$([^$]*)/i.exec(seq);
      let residues = [];
      if (helmPep && helmPep[1]) {
        const toks = helmPep[1].split('.').map((t) => t.trim()).filter(Boolean);
        if (toks.length > 0 && /^(?:\[(?:ac|Ac|AC|for|For|Boc|Fmoc|Bz)\]|Ac|ac|For|for|HCO|Boc|boc|BOC|Fmoc|fmoc|FMOC|Bz|bz)$/.test(toks[0])) {
          if (cyclic) throw new Error('head-to-tail cyclic peptide cannot simultaneously carry N- or C-terminal caps');
          toks.shift();
        }
        if (toks.length > 0 && /^(?:\[(?:am|OH|NH2|OMe|OEt)\]|OH|oh|NH2|nh2|am|CONH2|OMe|ome|OEt|oet)$/.test(toks[toks.length - 1])) {
          const cap = toks.pop();
          if (cyclic && !/^\[?oh\]?$/i.test(cap)) throw new Error('head-to-tail cyclic peptide cannot simultaneously carry N- or C-terminal caps');
        }
        residues = toks.map((t) => t.replace(/^\[|\]$/g, ''));
      } else {
        if (/^cyclo\(/i.test(unwrappedPep) && unwrappedPep.endsWith(')')) {
          unwrappedPep = unwrappedPep.slice(6, -1).trim();
        } else if (unwrappedPep.startsWith('c(') && unwrappedPep.endsWith(')')) {
          let depth = 0;
          let closesAtEnd = false;
          for (let i = 1; i < unwrappedPep.length; i++) {
            if (unwrappedPep[i] === '(') depth++;
            else if (unwrappedPep[i] === ')') {
              depth--;
              if (depth === 0) {
                closesAtEnd = i === unwrappedPep.length - 1;
                break;
              }
            }
          }
          if (closesAtEnd) unwrappedPep = unwrappedPep.slice(2, -1).trim();
        }
        let body = unwrappedPep;
        let hadCCap = false;
        const ld = body.lastIndexOf('-');
        if (ld > 0) {
          const tail = body.slice(ld + 1).trim();
          if (/^(?:OH|oh|NH2|nh2|am|CONH2|OMe|ome|OEt|oet)$/.test(tail)) {
            if (cyclic && !/^oh$/i.test(tail)) {
              throw new Error('head-to-tail cyclic peptide cannot simultaneously carry N- or C-terminal caps');
            }
            body = body.slice(0, ld).trim();
            hadCCap = true;
          }
        }
        let strippedFreeH = false;
        const fd = body.indexOf('-');
        if (fd > 0) {
          const head = body.slice(0, fd).trim();
          const rest = body.slice(fd + 1).trim();
          if (/^(?:Ac|ac|For|for|HCO|Boc|boc|BOC|Fmoc|fmoc|FMOC|Bz|bz)$/.test(head)) {
            if (cyclic) throw new Error('head-to-tail cyclic peptide cannot simultaneously carry N- or C-terminal caps');
            body = rest;
          } else if (head === 'H') {
            const parts = rest.split('-').map((p) => p.trim());
            const first = parts[0] || '';
            const plain3 = (tok) => {
              const core = tok.replace(/(?:\([^)]+\)|\[[^\]]+\])$/, '');
              return core.length === 3 && threeAaSet.has(core.toLowerCase());
            };
            const any3 = (tok) => {
              const core = tok.replace(/(?:\([^)]+\)|\[[^\]]+\])$/, '');
              return plain3(core) || (core.length === 4 && core.startsWith('d') && plain3(core.slice(1)));
            };
            const is3 = (/^[dDlL]$/.test(first) && parts.length >= 2) ? plain3(parts[1]) : any3(first);
            if (is3) {
              body = rest;
              strippedFreeH = true;
            }
          }
        }
        if (strippedFreeH || body.includes('-')) {
          const rawParts = body.split('-').map((p) => p.trim()).filter(Boolean);
          for (let i = 0; i < rawParts.length; i++) {
            if (/^[dDlL]$/.test(rawParts[i]) && i + 1 < rawParts.length && threeAaSet.has(rawParts[i + 1].toLowerCase())) {
              residues.push(`${rawParts[i].toLowerCase() === 'd' ? 'd' : ''}${rawParts[i + 1]}`);
              i++;
            } else {
              residues.push(rawParts[i]);
            }
          }
        } else if (/^[A-Z][a-z]{2}$/.test(body) && threeAaSet.has(body.toLowerCase())) {
          residues = [body];
        } else if (body.length === 4 && body.startsWith('d') && /^[A-Z][a-z]{2}$/.test(body.slice(1)) && threeAaSet.has(body.slice(1).toLowerCase())) {
          residues = [body];
        } else {
          residues = body.replace(/(?:\([^)]+\)|\[[^\]]+\])/g, '').split('').filter((ch) => /[A-Za-z]/.test(ch));
        }
      }
      if (residues.length === 0) residues = ['A', 'G', 'S'];
      const beads = residues.map((res, i) => {
        const isD = res.length === 1 && res === res.toLowerCase();
        const code = isD ? `d${res.toUpperCase()}` : res;
        return {
          index: i + 1,
          symbol: code,
          short_code: code,
          name: isD ? `D-${res.toUpperCase()}` : res,
          is_d_isomer: isD,
          sugar: 'none',
          next_linkage: i === residues.length - 1 ? (cyclic ? 'peptide' : 'terminal') : 'peptide',
          color_hex: isD ? '#d97706' : '#2563eb',
          position: { x: i * 36, y: 0 },
        };
      });
      const helmCore = beads.map((b) => (b.is_d_isomer ? `[${b.symbol}]` : b.symbol.slice(0, 1).toUpperCase())).join('.');
      const conn = cyclic ? `PEPTIDE1,PEPTIDE1,1:R1-${beads.length}:R2` : '';
      const mono = Number((beads.length * 105.05 + (cyclic ? 0 : 18.01056)).toFixed(5));
      const avg = Number((beads.length * 105.12 + (cyclic ? 0 : 18.015)).toFixed(3));
      const pMass = 1.0072764;
      const smiles = 'C[C@H](N)C(=O)NCC(=O)N[C@@H](CO)C(=O)O';
      const formula = `C${beads.length * 4}H${beads.length * 7 + (cyclic ? 0 : 2)}N${beads.length}O${beads.length + (cyclic ? 0 : 1)}`;
      if (r.insert_into_canvas) {
        const c = activeCompound();
        c.undoStack.push(snapshotCompound(c));
        c.redoStack = [];
        c.cleared = false;
        c.smiles = smiles;
        c.formula = formula;
        c.ciaaw_mw = avg;
        c.codata_exact_mass = mono;
        c.extraBonds.push({ x1: 42, y1: 0, x2: 58, y2: 0, order: 1, stereo: 0 });
        mock.dirty = true;
      }
      return {
        kind: 'peptide',
        normalized_sequence: seq,
        helm: `PEPTIDE1{${helmCore}}$${conn}$$$`,
        cyclic,
        smiles,
        scene: buildSceneJson(activeCompound()),
        beads,
        monomer_count: beads.length,
        formula,
        element_counts: { C: beads.length * 4, H: beads.length * 7 + (cyclic ? 0 : 2), N: beads.length, O: beads.length + (cyclic ? 0 : 1) },
        monoisotopic_mass: mono,
        average_mw: avg,
        esi_envelope: [
          { label: '[M+H]+', charge: 1, mz: Number((mono + pMass).toFixed(5)), average_mz: Number((avg + pMass).toFixed(3)) },
          { label: '[M+2H]2+', charge: 2, mz: Number(((mono + 2 * pMass) / 2).toFixed(5)), average_mz: Number(((avg + 2 * pMass) / 2).toFixed(3)) },
          { label: '[M-H]-', charge: -1, mz: Number((mono - pMass).toFixed(5)), average_mz: Number((avg - pMass).toFixed(3)) },
        ],
        elapsed_ms: 0.9,
      };
    },
    chem_check_mechanism_step: (a) => {
      const r = a.req || a || {};
      const arrows = Array.isArray(r.arrows) ? r.arrows : [];
      if (arrows.length === 0) {
        throw new Error('mechanism check requires at least one electron-pushing arrow');
      }
      const oneE = arrows.filter((ar) => ar.kind === 'one_electron').length;
      if (oneE % 2 === 1) {
        return {
          ok: false,
          valid: false,
          next_scene: null,
          applied_to_canvas: false,
          diagnostics: ['Unpaired single-electron fishhook arrow detected; homolytic cleavage or radical coupling requires paired fishhooks.'],
          charge_conserved: true,
          initial_net_charge: 0,
          final_net_charge: 0,
          formed_bonds: [],
          cleaved_bonds: [],
          updated_bonds: [],
          error: 'unpaired fishhook arrow count',
        };
      }
      const formed_bonds = [];
      const cleaved_bonds = [];
      const updated_bonds = [];
      for (const ar of arrows) {
        if (ar.source?.bond_pair) cleaved_bonds.push(String(ar.source.bond_pair));
        if (ar.sink?.bond_form) formed_bonds.push(`b_mech_${formed_bonds.length + 1}`);
        else if (ar.source?.atom_lone_pair && ar.sink?.atom) updated_bonds.push('b_8');
      }
      const applied = Boolean(r.apply_to_scene && !r.scene_override);
      if (applied) mock.dirty = true;
      return {
        ok: true,
        valid: true,
        next_scene: buildSceneJson(activeCompound()),
        applied_to_canvas: applied,
        diagnostics: [
          `Validated ${arrows.length} curved arrow(s): electron count, octet rules, and net formal charge conserved (0 -> 0).`,
        ],
        charge_conserved: true,
        initial_net_charge: 0,
        final_net_charge: 0,
        formed_bonds,
        cleaved_bonds,
        updated_bonds,
        error: null,
      };
    },
    chem_render_tlc_svg: (a) => {
      const plate = a.plate || a || {};
      const width = Number(plate.width_pt ?? 160);
      const height = Number(plate.height_pt ?? 200);
      const stainMap = {
        uv254: { bg: '#d9f2d0', spot: '#2d2438', label: 'UV 254 nm' },
        kmno4: { bg: '#e8c5dc', spot: '#d99b26', label: 'KMnO4' },
        ninhydrin: { bg: '#f6f0e4', spot: '#7b2cbf', label: 'Ninhydrin' },
        pma: { bg: '#e9edc9', spot: '#1d3557', label: 'PMA' },
        anisaldehyde: { bg: '#f5ebe0', spot: '#9b2226', label: 'p-Anisaldehyde' },
        iodine: { bg: '#f7f3e3', spot: '#8c5a2b', label: 'I2' },
        i2: { bg: '#f7f3e3', spot: '#8c5a2b', label: 'I2' },
        cam: { bg: '#eef4f8', spot: '#1c4d8f', label: 'CAM' },
      };
      const st = stainMap[String(plate.stain || 'uv254').toLowerCase()] || stainMap.uv254;
      const lanes = Array.isArray(plate.lanes) && plate.lanes.length > 0
        ? plate.lanes
        : [{ label: 'SM', spots: [{ rf: 0.32, radius_pt: 5 }] }, { label: 'Co', spots: [{ rf: 0.32, radius_pt: 4 }, { rf: 0.64, radius_pt: 5 }] }, { label: 'Rxn', spots: [{ rf: 0.64, radius_pt: 6 }] }];
      const px = 16, py = 18, pw = width - 32, ph = height - 48;
      const frontY = py + 16;
      const baseY = py + ph - 18;
      const travel = baseY - frontY;
      let spotCount = 0;
      const spotSvg = [];
      lanes.forEach((lane, idx) => {
        const cx = px + ((idx + 0.5) / lanes.length) * pw;
        spotSvg.push(`<text x="${cx.toFixed(1)}" y="${(py + ph + 13).toFixed(1)}" text-anchor="middle" font-size="9" fill="#1e293b">${escapeXml(lane.label || `L${idx + 1}`)}</text>`);
        const laneSpots = Array.isArray(lane.spots)
          ? lane.spots
          : Array.isArray(plate.spots)
            ? plate.spots.filter((s) => s.laneIndex === idx)
            : [];
        for (const sp of laneSpots) {
          spotCount++;
          const rf = Math.max(0, Math.min(1, Number(sp.rf ?? 0.5)));
          const cy = baseY - rf * travel;
          const rad = Math.max(2, Math.min(16, Number(sp.radius_pt ?? (sp.diameter ? sp.diameter / 2 : 5))));
          const fill = escapeXml(sp.color_hex || sp.color || st.spot);
          spotSvg.push(`<ellipse cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" rx="${rad.toFixed(1)}" ry="${(rad * 1.15).toFixed(1)}" fill="${fill}" fill-opacity="0.86"/>`);
          if (plate.show_rf_values !== false) {
            spotSvg.push(`<text x="${(cx + rad + 3).toFixed(1)}" y="${(cy + 3).toFixed(1)}" font-size="7.5" fill="#334155">${rf.toFixed(2)}</text>`);
          }
        }
      });
      const eluentText = plate.eluent ? `<text x="${(width / 2).toFixed(1)}" y="${(height - 4).toFixed(1)}" text-anchor="middle" font-size="8" fill="#475569">${escapeXml(plate.eluent)} (${st.label})</text>` : '';
      const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}"><rect x="${px}" y="${py}" width="${pw}" height="${ph}" rx="3" fill="${st.bg}" stroke="#334155" stroke-width="1.2"/><line x1="${px + 6}" y1="${frontY}" x2="${px + pw - 6}" y2="${frontY}" stroke="#475569" stroke-dasharray="3 2" stroke-width="0.9"/><line x1="${px + 6}" y1="${baseY}" x2="${px + pw - 6}" y2="${baseY}" stroke="#334155" stroke-width="0.9"/>${spotSvg.join('')}${eluentText}</svg>`;
      const rawOut = plate.output_path ?? a.output_path ?? null;
      const output_path = typeof rawOut === 'string' && rawOut.trim() ? rawOut.trim() : null;
      return { svg, width_pt: width, height_pt: height, lane_count: lanes.length, spot_count: spotCount, output_path };
    },
    chem_export_chemfig: (a) => {
      const r = a.req || a || {};
      const c = activeCompound();
      const format = String(r.format || 'chemfig') === 'tikz' ? 'tikz' : 'chemfig';
      const standalone = Boolean(r.standalone);
      const isIbu = String(c.smiles || '').includes('[C@H](C)C(=O)O') || c.formula === 'C13H18O2';
      const core = format === 'tikz'
        ? `\\begin{tikzpicture}[x=1pt,y=1pt]\n  % ${c.label}\n  \\draw[line width=0.6pt] (0,0) -- (14.4,8.3) -- (28.8,0) -- (28.8,-14.4) -- (14.4,-22.7) -- (0,-14.4) -- cycle;\n\\end{tikzpicture}`
        : isIbu
          ? '\\chemfig{*6(-=-(-[:30](<[:90]CH_3)-[:-30]COOH)=-=(-CH_2-CH(CH_3)_2)-)}'
          : '\\chemfig{*6(-=-(-[:30]COOH)=(-[:90]O-[:30](=[:90]O)-[:-30]CH_3)-=)}';
      const settings = r.include_settings !== false && format === 'chemfig'
        ? '\\setchemfig{atom sep=14.4pt,bond style={line width=0.6pt}}\n'
        : '';
      const latex = standalone
        ? `\\documentclass[border=4pt]{standalone}\n\\usepackage{${format === 'tikz' ? 'tikz' : 'chemfig'}}\n\\begin{document}\n${settings}${core}\n\\end{document}\n`
        : `${settings}${core}`;
      if (r.copy_to_clipboard) mock.lastCopiedChemfig = latex;
      return { ok: true, latex, format, standalone, warnings: [], elapsed_ms: 0.6 };
    },
    chem_export_nmredata: (a) => {
      const r = a.req || a || {};
      const c = activeCompound();
      const solvent = String(r.solvent || mock.spectra?.solvent || 'CDCl3');
      const level = r.level === 1 ? 1 : 0;
      const tempK = Number(r.temperature_k ?? 298.15);
      const provenance = 'SHA256=8f4a2c91b7e05d3f6a1c8e2b4d907f1a3c5e7b9d1f3a5c7e9b1d3f5a7c9e1b3d';
      const lines = [
        c.label || '(S)-Ibuprofen',
        '  BondSmith 1.0',
        '',
        '  3  2  0  0  0  0  0  0  0  0999 V2000',
        '    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0',
        '    1.4000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0',
        '    2.1000    1.2124    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0',
        '  1  2  1  0  0  0  0',
        '  2  3  2  0  0  0  0',
        'M  END',
        '>  <NMREDATA_VERSION>',
        '2.0',
        '',
        '>  <NMREDATA_LEVEL>',
        String(level),
        '',
        '>  <NMREDATA_SOLVENT>',
        solvent,
        '',
        '>  <NMREDATA_TEMPERATURE>',
        tempK.toFixed(2),
        '',
        '>  <NMREDATA_SMILES>',
        c.smiles || 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O',
        '',
        '>  <NMREDATA_FORMULA>',
        c.formula || 'C13H18O2',
        '',
        '>  <NMREDATA_ASSIGNMENT>',
        'H2, 3.71, 2\\',
        'H10, 2.45, 10\\',
        'C2, 45.1, 2\\',
        'C10, 45.0, 10',
        '',
        '>  <NMREDATA_1D_1H>',
        'Larmor=500.13\\',
        '3.71, S=q, J=7.2, N=1, L=H2\\',
        '2.45, S=d, J=7.2, N=2, L=H10',
        '',
        '>  <NMREDATA_2D_13C_1J_1H>',
        'Larmor=500.13\\',
        '3.71/45.1, L=H2/C2, I=1.0\\',
        '2.45/45.0, L=H10/C10, I=-1.0',
        '',
        '>  <NMREDATA_ID>',
        provenance,
        '',
        '$$$$',
        '',
      ];
      return {
        ok: true,
        sdf_text: lines.join('\n'),
        version: '2.0',
        provenance_id: provenance,
        assignment_count: 4,
        path: r.path || null,
        elapsed_ms: 1.1,
      };
    },
    chem_import_nmredata: (a) => {
      const sdf = String(a.sdfText || a.sdf_text || '').trim();
      if (!sdf) throw new Error('NMReData SDF text is empty');
      const getTag = (tag) => {
        const re = new RegExp(`>\\s+<${tag}>\\r?\\n([\\s\\S]*?)(?=\\r?\\n\\r?\\n|>\\s+<|\\$\\$\\$\\$)`, 'i');
        const m = re.exec(sdf);
        return m ? m[1].trim() : null;
      };
      const title = sdf.split(/\r?\n/)[0]?.trim() || 'Imported NMReData';
      const version = getTag('NMREDATA_VERSION') || '2.0';
      const level = getTag('NMREDATA_LEVEL') === '1' ? 1 : 0;
      const solvent = getTag('NMREDATA_SOLVENT') || 'CDCl3';
      const tempRaw = getTag('NMREDATA_TEMPERATURE');
      const temperature_k = tempRaw && Number.isFinite(Number(tempRaw)) ? Number(tempRaw) : 298.15;
      const smiles = getTag('NMREDATA_SMILES');
      const formula = getTag('NMREDATA_FORMULA');
      const provenance_id = getTag('NMREDATA_ID');
      const assignRaw = getTag('NMREDATA_ASSIGNMENT') || '';
      const assignments = assignRaw
        .split(/\r?\n/)
        .map((line) => line.replace(/\\$/, '').trim())
        .filter(Boolean)
        .map((line) => {
          const cols = line.split(',').map((s) => s.trim());
          return {
            label: cols[0] || 'H1',
            shift_ppm: Number(cols[1] || 0),
            atom_indices_1based: cols.slice(2).map(Number).filter((n) => Number.isFinite(n) && n > 0),
            comment: null,
          };
        });
      const spectra1dTags = ['NMREDATA_1D_1H', 'NMREDATA_1D_13C', 'NMREDATA_1D_19F', 'NMREDATA_1D_31P'];
      const spectra2dTags = ['NMREDATA_2D_1H_NJ_1H', 'NMREDATA_2D_13C_1J_1H', 'NMREDATA_2D_13C_NJ_1H', 'NMREDATA_2D_1H_D_1H'];
      const spectra_1d_count = spectra1dTags.filter((t) => getTag(t) !== null).length;
      const spectra_2d_count = spectra2dTags.filter((t) => getTag(t) !== null).length;
      const c = activeCompound();
      if (smiles) c.smiles = smiles;
      if (formula) c.formula = formula;
      mock.dirty = true;
      return {
        ok: true,
        title,
        version,
        level,
        solvent,
        temperature_k,
        smiles,
        formula,
        provenance_id,
        assignments,
        spectra_1d_count,
        spectra_2d_count,
        study: buildStudyState(`Imported NMReData v${version} record ${title}`),
        message: `Imported NMReData v${version} (${assignments.length} assignments, ${spectra_1d_count} 1D, ${spectra_2d_count} 2D)`,
      };
    },
    chem_compile_si_pdf: (a) => {
      const r = a.req || a || {};
      if ('manuscript_title' in r && !String(r.manuscript_title || '').trim()) {
        throw new Error('manuscript_title cannot be empty');
      }
      const ids = Array.isArray(r.compound_ids) && r.compound_ids.length > 0
        ? r.compound_ids
        : mock.compounds.map((c) => c.id);
      const count = ids.length;
      const pageCount = (r.include_toc !== false ? 1 : 0) + (r.include_hrms_table !== false ? 1 : 0) + count * 2;
      const outputPath = typeof r.output_path === 'string' && r.output_path.trim() ? r.output_path.trim() : '';
      const baseStem = outputPath ? outputPath.replace(/\.pdf$/i, '') : 'Supporting_Information';
      const bundled = [];
      if (r.include_experimental_docx) bundled.push(`${baseStem}_Experimental.docx`);
      if (r.include_nmredata_sdf) bundled.push(`${baseStem}.nmredata.sdf`);
      return {
        ok: true,
        kind: 'pdf',
        output_path: outputPath,
        summary: `Compiled ${count} compound(s) into PDF 1.4 (${pageCount} pages, ${r.journal_style || 'jacs_acs'})`,
        page_count: pageCount,
        compound_count: count,
        bytes_base64: btoa('%PDF-1.4\n% BondSmith Mock SI\n%%EOF\n'),
        bundled_artifacts: bundled,
        warnings: [],
        elapsed_ms: 14.2,
      };
    },
    chem_export_si_docx: (a) => {
      const r = a.req || a || {};
      if ('manuscript_title' in r && !String(r.manuscript_title || '').trim()) {
        throw new Error('manuscript_title cannot be empty');
      }
      const ids = Array.isArray(r.compound_ids) && r.compound_ids.length > 0
        ? r.compound_ids
        : mock.compounds.map((c) => c.id);
      const count = ids.length;
      const outputPath = typeof r.output_path === 'string' && r.output_path.trim() ? r.output_path.trim() : '';
      return {
        ok: true,
        kind: 'docx',
        output_path: outputPath,
        summary: `Exported OOXML experimental section for ${count} compound(s) (${r.journal_style || 'jacs_acs'})`,
        compound_count: count,
        bytes_base64: btoa('PK\x03\x04BondSmithMockDocx'),
        warnings: [],
        elapsed_ms: 6.1,
      };
    },
    ai_rank_regioisomers_case: (a) => {
      const r = a.req || a || {};
      const cands = Array.isArray(r.candidates) && r.candidates.length > 0
        ? r.candidates
        : [
            { id: 'cand_para', label: '(S)-Ibuprofen (para-isobutyl)', smiles: 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O' },
            { id: 'cand_meta', label: 'Meta-isobutyl isomer', smiles: 'CC(C)Cc1cccc(c1)[C@H](C)C(=O)O' },
            { id: 'cand_ortho', label: 'Ortho-isobutyl isomer', smiles: 'CC(C)Cc1ccccc1[C@H](C)C(=O)O' },
          ];
      const tol = Number(r.hrms_tol_ppm ?? 5.0);
      const obsMh = r.observed_hrms_mh ?? 207.1381;
      const rawScores = cands.map((c, idx) => {
        const isPara = /para|ibuprofen|c1ccc\(/i.test(`${c.label} ${c.smiles}`);
        return isPara ? 0.942 : Math.max(0.32, 0.72 - idx * 0.14);
      });
      const exps = rawScores.map((s) => Math.exp((s - Math.max(...rawScores)) * 8.0));
      const sumExp = exps.reduce((acc, v) => acc + v, 0);
      const ranked = cands
        .map((c, idx) => ({
          c,
          score: Number(rawScores[idx].toFixed(3)),
          post: Number((exps[idx] / sumExp).toFixed(4)),
        }))
        .sort((x, y) => y.score - x.score)
        .map((item, rankIdx) => ({
          rank: rankIdx + 1,
          id: item.c.id,
          label: item.c.label,
          smiles: item.c.smiles,
          formula: 'C13H18O2',
          overall_score: item.score,
          posterior_probability: item.post,
          hrms: {
            formula: 'C13H18O2',
            neutral_monoisotopic_mass: 206.13068,
            predicted_mh: 207.13796,
            observed_mh: obsMh,
            error_ppm: 0.68,
            abs_error_ppm: 0.68,
            tolerance_ppm: tol,
            within_tolerance: true,
            score: 0.99,
          },
          proton_1d: { observed_count: 7, predicted_signal_count: 7, matched_count: rankIdx === 0 ? 7 : 5, excess_observed_count: 0, missing_predicted_count: rankIdx === 0 ? 0 : 2, mae_ppm: rankIdx === 0 ? 0.04 : 0.28, rmsd_ppm: rankIdx === 0 ? 0.06 : 0.34, max_abs_error_ppm: rankIdx === 0 ? 0.11 : 0.62, score: rankIdx === 0 ? 0.95 : 0.68 },
          carbon_13c: { observed_count: 11, predicted_signal_count: 11, matched_count: rankIdx === 0 ? 11 : 8, excess_observed_count: 0, missing_predicted_count: rankIdx === 0 ? 0 : 3, mae_ppm: rankIdx === 0 ? 0.6 : 3.2, rmsd_ppm: rankIdx === 0 ? 0.8 : 4.1, max_abs_error_ppm: rankIdx === 0 ? 1.4 : 7.8, score: rankIdx === 0 ? 0.94 : 0.66 },
          hsqc: { total_peaks: 7, satisfied_count: rankIdx === 0 ? 7 : 5, ch2_phase_mismatches: 0, contradictions: rankIdx === 0 ? 0 : 1, mean_shift_distance: rankIdx === 0 ? 0.05 : 0.31, score: rankIdx === 0 ? 0.96 : 0.70 },
          hmbc: { total_peaks: 6, satisfied_2_3_bond: rankIdx === 0 ? 6 : 4, weak_4_bond: 0, contradictions_gt_4_bond: rankIdx === 0 ? 0 : 2, score: rankIdx === 0 ? 0.95 : 0.58 },
          noesy: null,
          supporting_count: rankIdx === 0 ? 14 : 7,
          contradiction_count: rankIdx === 0 ? 0 : 2,
          citations: [
            {
              kind: 'hsqc',
              support: rankIdx === 0 ? 'supporting' : 'contradicting',
              tag: '[HSQC: dH 2.45 -> dC 45.0 (CH2)]',
              detail: rankIdx === 0
                ? 'Inverted edited-HSQC peak confirms benzylic CH2 and 2-signal para aromatic pattern.'
                : 'Aromatic proton multiplicity does not match symmetric 1,4-disubstituted ring.',
              atom_ids: ['a_10'],
              observed_ppm: 2.45,
              observed_secondary_ppm: 45.0,
              predicted_ppm: 2.46,
              bond_distance: 0,
              distance_angstrom: null,
            },
            {
              kind: 'hmbc',
              support: rankIdx === 0 ? 'supporting' : 'contradicting',
              tag: '[HMBC: dH 7.22 -> dC 45.1]',
              detail: rankIdx === 0
                ? '3J HMBC from ortho aromatic CH to chiral alpha-CH matches para substitution.'
                : 'Observed HMBC correlation requires >4 bonds on this regioisomer.',
              atom_ids: ['a_1', 'a_7'],
              observed_ppm: 7.22,
              observed_secondary_ppm: 45.1,
              predicted_ppm: 45.2,
              bond_distance: rankIdx === 0 ? 3 : 5,
              distance_angstrom: null,
            },
          ],
        }));
      const winner = ranked[0];
      const margin = ranked.length > 1 ? Number((winner.overall_score - ranked[1].overall_score).toFixed(3)) : winner.overall_score;
      return {
        winner_id: winner.id,
        winner_label: winner.label,
        confidence_margin: Math.max(0, Math.min(1, margin)),
        active_modalities: ['HRMS', '1H NMR', '13C NMR', 'HSQC', 'HMBC'],
        ranked_candidates: ranked,
        citations: winner.citations,
        markdown_summary: `Top CASE candidate: **${winner.label}** (score ${winner.overall_score.toFixed(3)}, posterior ${(winner.posterior_probability * 100).toFixed(1)}%, margin +${margin.toFixed(3)}).`,
      };
    },
    set_layout_annotation_options: (a) => {
      const o = a.opts || a || {};
      const showCip = Boolean(o.showCipLabels ?? o.show_cip_labels ?? false);
      const showNum = Boolean(o.showAtomNumbers ?? o.show_atom_numbers ?? false);
      mock.layoutAnnotations = { showCipLabels: showCip, showAtomNumbers: showNum };
      return {
        ...receipt(`Layout annotations updated (CIP: ${showCip ? 'on' : 'off'}, Atom numbers: ${showNum ? 'on' : 'off'})`),
        show_cip_labels: showCip,
        show_atom_numbers: showNum,
      };
    },
    check_autosave_recovery: () => {
      if (mock.autosaveRecovery.has_recovery && !mock.autosaveWrittenThisSession) {
        mock.recoveryPending = true;
      }
      return { ...mock.autosaveRecovery };
    },
    restore_autosave_recovery: () => {
      mock.recoveryPending = false;
      mock.autosaveWrittenThisSession = false;
      mock.autosaveRecovery = emptyAutosaveRecoveryInfo();
      mock.dirty = true;
      return buildStudyState('Restored autosaved study');
    },
    discard_autosave_recovery: () => {
      mock.recoveryPending = false;
      mock.autosaveWrittenThisSession = false;
      mock.autosaveRecovery = emptyAutosaveRecoveryInfo();
      return receipt('Discarded autosave recovery snapshot');
    },
    reorder_compounds: (a) => {
      const order = Array.isArray(a.order) ? a.order : [];
      const byId = new Map(mock.compounds.map((c) => [c.id, c]));
      const next = [];
      const seen = new Set();
      for (const id of order) {
        if (byId.has(id) && !seen.has(id)) {
          next.push(byId.get(id));
          seen.add(id);
        }
      }
      for (const c of mock.compounds) {
        if (!seen.has(c.id)) next.push(c);
      }
      mock.compounds = next;
      mock.dirty = true;
      return buildStudyState('Reordered compounds');
    },
    list_compound_spectra: (a) => {
      const cid = String(a.compoundId || a.compound_id || mock.activeId);
      const stored = mock.compoundSpectra.get(cid) || [];
      const out = [];
      if (mock.spectra && cid === mock.activeId && !stored.some((s) => s.dimension === '1d')) {
        out.push({
          id: 'spec_1d_active',
          compound_id: cid,
          name: mock.spectra.name,
          dimension: '1d',
          nucleus: mock.spectra.nucleus,
          experiment: null,
          spectrometer_mhz: mock.spectra.spectrometer_mhz,
          solvent: mock.spectra.solvent,
          pulprog: mock.spectra.pulprog,
          vendor: 'bruker',
          source_path: mock.spectra.loaded_path || null,
          active: !mock.activeSpectrumId || mock.activeSpectrumId === 'spec_1d_active',
        });
      }
      for (const entry of stored) {
        out.push({
          id: entry.id,
          compound_id: entry.compound_id,
          name: entry.name,
          dimension: entry.dimension,
          nucleus: entry.nucleus,
          experiment: entry.experiment ?? null,
          spectrometer_mhz: entry.spectrometer_mhz,
          solvent: entry.solvent,
          pulprog: entry.pulprog,
          vendor: entry.vendor,
          source_path: entry.source_path ?? null,
          active: entry.id === mock.activeSpectrumId,
        });
      }
      if (out.length === 0) {
        out.push(
          {
            id: 'spec_1h_ibuprofen',
            compound_id: cid,
            name: '(S)-Ibuprofen 1H (500 MHz)',
            dimension: '1d',
            nucleus: '1H',
            experiment: null,
            spectrometer_mhz: 500.13,
            solvent: 'CDCl3',
            pulprog: 'zg30',
            vendor: 'bruker',
            source_path: 'tests/oracle/fixtures/bmrb/bmse000427_1H',
            active: mock.activeSpectrumId !== 'spec_hsqc_ibuprofen',
          },
          {
            id: 'spec_hsqc_ibuprofen',
            compound_id: cid,
            name: '(S)-Ibuprofen HSQC (edited)',
            dimension: '2d',
            nucleus: '1H-13C',
            experiment: 'HSQC',
            spectrometer_mhz: 500.13,
            solvent: 'CDCl3',
            pulprog: 'hsqcedetgpsisp2.3',
            vendor: 'bruker_2d',
            source_path: 'tests/oracle/fixtures/ibuprofen_HSQC',
            active: mock.activeSpectrumId === 'spec_hsqc_ibuprofen',
          },
        );
      }
      return out;
    },
    select_compound_spectrum: (a) => {
      const spectrumId = String(a.spectrumId || a.spectrum_id || 'spec_1h_ibuprofen');
      const cid = mock.activeId;
      mock.activeSpectrumId = spectrumId;
      const stored = (mock.compoundSpectra.get(cid) || []).find((s) => s.id === spectrumId);
      const is2d = stored ? stored.dimension === '2d' : /2d|hsqc|hmbc|cosy|noesy|roesy|tocsy|dosy/i.test(spectrumId);
      if (is2d) {
        const s2d = stored?.payload || mock.spectrum2d || handlers.nmr_load_2d_spectrum({ path: `tests/oracle/fixtures/${spectrumId}` });
        mock.spectrum2d = s2d;
        return {
          ok: true,
          spectrum_id: spectrumId,
          compound_id: cid,
          dimension: '2d',
          experiment: s2d.experiment || 'HSQC',
          source_path: s2d.loaded_path || null,
          spectra_1d: null,
          spectra_2d: { ...s2d },
          message: `Selected 2D spectrum ${s2d.name}`,
        };
      }
      const s1d = mock.spectra || spectraDto('tests/oracle/fixtures/bmrb/bmse000427_1H');
      mock.spectra = s1d;
      return {
        ok: true,
        spectrum_id: spectrumId,
        compound_id: cid,
        dimension: '1d',
        experiment: null,
        source_path: s1d.loaded_path || null,
        spectra_1d: currentSpectraDto(),
        spectra_2d: null,
        message: `Selected 1D spectrum ${s1d.name}`,
      };
    },

    // ---- 5. BondSmith v1.1: DFT-GIAO, 3D Forward NMR, Adductomics & 25-Gate CASE ----
    nmr_generate_dft_deck: (a) => {
      const r = a.req || a || {};
      const engine = String(r.engine || 'orca');
      const preset = String(r.preset || 'mpw1pw91_6311g2dp_chcl3');
      const title = String(r.title || activeCompound().label || 'BondSmith_Molecule').trim() || 'BondSmith_Molecule';
      const charge = Number.isFinite(Number(r.charge)) ? Number(r.charge) : 0;
      const mult = Number.isFinite(Number(r.multiplicity)) ? Number(r.multiplicity) : 1;
      const nprocs = Number.isFinite(Number(r.nprocs)) ? Number(r.nprocs) : 4;
      const maxcore = Number.isFinite(Number(r.maxcore_mb)) ? Number(r.maxcore_mb) : 2000;
      const nuclei = Array.isArray(r.nuclei) && r.nuclei.length > 0 ? r.nuclei : ['1H', '13C'];
      const jFlag = Boolean(r.compute_j_couplings);
      const ext = engine === 'gaussian' ? '.gjf' : engine === 'xtb_crest' ? '.xyz' : '.inp';
      const slug = title.replace(/[^A-Za-z0-9_-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 32) || 'molecule';
      const fileName = `${slug}_conf01${ext}`;
      const coordLines = [
        '  C    0.00000    1.39100    0.01200',
        '  C    1.20500    0.69500   -0.01400',
        '  C    1.20500   -0.69600   -0.01100',
        '  C    0.00000   -1.39100    0.01500',
        '  O    2.48200   -1.34100   -0.04200',
        '  H   -0.00100    2.47800    0.02100',
        '  H    2.14700    1.23900   -0.03200',
      ];
      let deck;
      let commands;
      if (engine === 'gaussian') {
        const jOpt = jFlag ? ',SpinSpin,Mixed' : '';
        deck = [
          `%nprocshared=${nprocs}`,
          `%mem=${nprocs * maxcore}MB`,
          `#p mPW1PW91/6-311+G(2d,p) NMR=(GIAO${jOpt}) SCRF=(SMD,Solvent=Chloroform)`,
          '',
          `${title} (${preset})`,
          '',
          `${charge} ${mult}`,
          ...coordLines.map((l) => l.trim()),
          '',
        ].join('\n');
        commands = [{ program: 'g16', args: [fileName] }];
      } else if (engine === 'xtb_crest') {
        deck = [
          String(coordLines.length),
          `${title} conf_01 (${preset})`,
          ...coordLines.map((l) => l.trim()),
          '',
        ].join('\n');
        commands = [{ program: 'crest', args: [fileName, '--gfn2', '--alpb', 'chcl3', '-T', String(nprocs)] }];
      } else {
        const eprLines = [];
        if (nuclei.includes('1H')) eprLines.push(`  Nuclei = all H { shift${jFlag ? ', ssall' : ''} }`);
        if (nuclei.includes('13C')) eprLines.push(`  Nuclei = all C { shift${jFlag ? ', ssall' : ''} }`);
        if (nuclei.includes('19F')) eprLines.push('  Nuclei = all F { shift }');
        if (nuclei.includes('31P')) eprLines.push('  Nuclei = all P { shift }');
        if (nuclei.includes('15N')) eprLines.push('  Nuclei = all N { shift }');
        if (eprLines.length === 0) eprLines.push('  Nuclei = all H { shift }');
        deck = [
          `# BondSmith DFT-GIAO ORCA 6 input (${preset})`,
          '! mPW1PW91 6-311+G(2d,p) NMR SMD(Chloroform) TightSCF',
          `%pal nprocs ${nprocs} end`,
          `%maxcore ${maxcore}`,
          '%eprnmr',
          ...eprLines,
          'end',
          `* xyz ${charge} ${mult}`,
          ...coordLines,
          '*',
          '',
        ].join('\n');
        commands = [{ program: 'orca', args: [fileName] }];
      }
      return {
        ok: true,
        decks: [
          {
            engine,
            preset,
            conformer_label: 'conf_01',
            conformer_index: 0,
            file_name: fileName,
            deck,
            commands,
            atom_map: [
              { scene_atom_id: 'a_1', element: 'C', qm_index: 1 },
              { scene_atom_id: 'a_2', element: 'C', qm_index: 2 },
              { scene_atom_id: 'a_3', element: 'C', qm_index: 3 },
              { scene_atom_id: 'a_4', element: 'C', qm_index: 4 },
              { scene_atom_id: 'a_5', element: 'O', qm_index: 5 },
              { scene_atom_id: null, element: 'H', qm_index: 6 },
              { scene_atom_id: null, element: 'H', qm_index: 7 },
            ],
            warnings: [],
          },
        ],
        warnings: [],
        error: null,
      };
    },
    nmr_save_dft_deck_file: (a) => {
      const r = a.req || a || {};
      const ALLOWED_EXTS = ['inp', 'gjf', 'com', 'xyz', 'txt'];
      const rawPath = String(r.output_path || r.file_name || '').trim();
      if (!rawPath) {
        throw new Error('output_path must not be empty');
      }
      if (/[\x00-\x1f\x7f]/.test(rawPath)) {
        throw new Error('output_path must not contain control characters');
      }
      if (rawPath.split(/[\\/]+/).includes('..')) {
        throw new Error('output_path must not contain parent-directory traversal');
      }
      if (r.file_extension) {
        const reqExt = String(r.file_extension).trim().replace(/^\./, '').toLowerCase();
        if (!ALLOWED_EXTS.includes(reqExt)) {
          throw new Error(`unsupported file_extension \`${r.file_extension}\` (expected one of: .inp, .gjf, .com, .xyz, .txt)`);
        }
      }
      const extMatch = /\.([A-Za-z0-9]+)$/.exec(rawPath);
      const ext = extMatch ? extMatch[1].toLowerCase() : '';
      if (!ALLOWED_EXTS.includes(ext)) {
        throw new Error(`output path \`${rawPath}\` does not have an allowed DFT deck extension (.inp, .gjf, .com, .xyz, .txt)`);
      }
      const content = String(r.content ?? r.deck ?? '');
      const bytes_written = new TextEncoder().encode(content).length;
      mock.lastSavedDftDeck = { path: rawPath, engine: r.engine || 'orca', bytes: bytes_written };
      return {
        ok: true,
        cancelled: false,
        saved_path: rawPath,
        bytes_written,
        message: `Saved ${bytes_written} bytes to ${rawPath}`,
      };
    },
    nmr_parse_dft_boltzmann: (a) => {
      const r = a.req || a || {};
      const outputs = Array.isArray(r.conformer_outputs) ? r.conformer_outputs : [];
      if (outputs.length === 0) {
        throw new Error('conformer_outputs must contain at least one QM output');
      }
      const tempK = Number(r.temperature_k ?? 298.15);
      if (!Number.isFinite(tempK) || tempK < 1.0 || tempK > 2000.0) {
        throw new Error(`temperature_k (${tempK}) must be finite and within 1..=2000 K`);
      }
      for (const entry of outputs) {
        const text = String(entry?.content ?? '');
        const hasOrca =
          (/\* O\s+R\s+C\s+A \*|CHEMICAL SHIELDING SUMMARY|FINAL SINGLE POINT ENERGY/.test(text) &&
            /^\s*\d+\s+[A-Z][a-z]?\s+[-+]?\d+(?:\.\d+)?\s+[-+]?\d+(?:\.\d+)?/m.test(text));
        const hasGaussian =
          /SCF GIAO Magnetic shielding tensor/i.test(text) && /Isotropic\s*=/i.test(text);
        const lines = text.trim().split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
        const hasXtbXyz =
          lines.length >= 3 &&
          /^\d+$/.test(lines[0]) &&
          Number(lines[0]) >= 1 &&
          /^[A-Z][a-z]?\s+[-+]?\d+(?:\.\d+)?\s+[-+]?\d+(?:\.\d+)?\s+[-+]?\d+(?:\.\d+)?/.test(lines[2]);
        if (!hasOrca && !hasGaussian && !hasXtbXyz) {
          throw new Error(
            `Could not parse QM output "${entry?.label || 'conformer'}": expected valid ORCA shielding table (index, element, isotropic, anisotropy), Gaussian GIAO log, or xTB XYZ ensemble.`,
          );
        }
      }
      const preset = String(r.preset || 'mpw1pw91_6311g2dp_chcl3');
      const energySource = String(r.energy_source || 'auto');
      const relKcal = outputs.map((_, idx) => Number((idx * 0.54).toFixed(3)));
      const R_KCAL = 0.00198720425864;
      const rawWeights = relKcal.map((de) => Math.exp(-de / (R_KCAL * tempK)));
      const wSum = rawWeights.reduce((acc, v) => acc + v, 0) || 1;
      const conformers = outputs.map((o, idx) => ({
        label: o.label || `conf_${String(idx + 1).padStart(2, '0')}.out`,
        energy_hartree: Number((-656.81245 + relKcal[idx] / 627.5095).toFixed(6)),
        relative_energy_kcal_mol: relKcal[idx],
        weight: Number((rawWeights[idx] / wSum).toFixed(5)),
        retained: true,
      }));
      const expMap = new Map();
      for (const item of Array.isArray(r.experimental_shifts) ? r.experimental_shifts : []) {
        if (Number.isInteger(item.atom_index) && Number.isFinite(item.shift_ppm)) {
          expMap.set(item.atom_index, Number(item.shift_ppm));
        }
      }
      const baseShifts = [
        { atom_index: 1, element: 'C', nucleus: '13C', equivalence_class: 1, sigma_iso_ppm: 12.64, shift_ppm: 179.48, defExp: 179.8 },
        { atom_index: 2, element: 'C', nucleus: '13C', equivalence_class: 2, sigma_iso_ppm: 45.82, shift_ppm: 140.82, defExp: 140.8 },
        { atom_index: 3, element: 'C', nucleus: '13C', equivalence_class: 3, sigma_iso_ppm: 141.15, shift_ppm: 45.05, defExp: 45.1 },
        { atom_index: 4, element: 'H', nucleus: '1H', equivalence_class: 4, sigma_iso_ppm: 24.48, shift_ppm: 7.22, defExp: 7.22 },
        { atom_index: 5, element: 'H', nucleus: '1H', equivalence_class: 5, sigma_iso_ppm: 24.61, shift_ppm: 7.10, defExp: 7.11 },
        { atom_index: 6, element: 'H', nucleus: '1H', equivalence_class: 6, sigma_iso_ppm: 28.05, shift_ppm: 3.71, defExp: 3.71 },
        { atom_index: 7, element: 'H', nucleus: '1H', equivalence_class: 7, sigma_iso_ppm: 29.32, shift_ppm: 2.45, defExp: 2.45 },
      ];
      const shifts = baseShifts.map((row) => {
        const exp = expMap.has(row.atom_index) ? expMap.get(row.atom_index) : row.defExp;
        const err = exp !== null ? Number((row.shift_ppm - exp).toFixed(4)) : null;
        return {
          atom_index: row.atom_index,
          element: row.element,
          nucleus: row.nucleus,
          equivalence_class: row.equivalence_class,
          sigma_iso_ppm: row.sigma_iso_ppm,
          shift_ppm: row.shift_ppm,
          experimental_ppm: exp,
          error_ppm: err,
        };
      });
      const statsFor = (nuc) => {
        const errs = shifts.filter((s) => s.nucleus === nuc && s.error_ppm !== null).map((s) => Math.abs(s.error_ppm));
        if (errs.length === 0) return null;
        const mae = errs.reduce((x, y) => x + y, 0) / errs.length;
        const rmsd = Math.sqrt(errs.reduce((x, y) => x + y * y, 0) / errs.length);
        return {
          nucleus: nuc,
          count: errs.length,
          mae_ppm: Number(mae.toFixed(4)),
          rmsd_ppm: Number(rmsd.toFixed(4)),
          max_abs_err_ppm: Number(Math.max(...errs).toFixed(4)),
          corrected_mae_ppm: Number((mae * 0.72).toFixed(4)),
          fit_slope: 1.002,
          fit_intercept_ppm: -0.02,
        };
      };
      const error_stats = ['1H', '13C'].map(statsFor).filter(Boolean);
      return {
        ok: true,
        preset,
        temperature_k: tempK,
        energy_source: energySource === 'auto' ? 'electronic' : energySource,
        conformers,
        shifts,
        couplings: [
          { class_a: 6, nucleus_a: '1H', count_a: 1, class_b: 7, nucleus_b: '1H', count_b: 2, j_hz: 7.2 },
        ],
        scaling: [
          { nucleus: '1H', slope: -1.0936, intercept: 31.8018, reference_compound: 'TMS', provenance: 'published_fit', source: 'CHESHIRE 1b' },
          { nucleus: '13C', slope: -1.0533, intercept: 186.5242, reference_compound: 'TMS', provenance: 'published_fit', source: 'CHESHIRE 1b' },
        ],
        error_stats,
        warnings: [],
        error: null,
      };
    },
    nmr_score_dp4_plus: (a) => {
      const r = a.req || a || {};
      const cands = Array.isArray(r.candidates) ? r.candidates : [];
      if (cands.length < 2) {
        return { ok: false, report: null, error: 'DP4+ requires at least 2 candidate isomers.' };
      }
      const level = String(r.options?.level || 'mpw1pw91631_pcm');
      const tmsH = Number(r.options?.tms?.h_ppm ?? 31.559992);
      const tmsC = Number(r.options?.tms?.c_ppm ?? 196.609475);
      const evalCand = (cand) => {
        const obs = Array.isArray(cand.observations) ? cand.observations : [];
        let hErrs = [];
        let cErrs = [];
        for (const o of obs) {
          const calcShift = o.computed?.kind === 'shielding'
            ? (o.nucleus === '1H' ? tmsH : tmsC) - Number(o.computed.ppm)
            : Number(o.computed?.ppm ?? 0);
          const err = Math.abs(calcShift - Number(o.experimental_ppm));
          if (o.nucleus === '1H') hErrs.push(err);
          else cErrs.push(err);
        }
        const hMae = hErrs.length ? hErrs.reduce((x, y) => x + y, 0) / hErrs.length : 0;
        const cMae = cErrs.length ? cErrs.reduce((x, y) => x + y, 0) / cErrs.length : 0;
        const llH = hErrs.length ? -(hErrs.reduce((acc, e) => acc + (e / 0.16) ** 2, 0)) : 0;
        const llC = cErrs.length ? -(cErrs.reduce((acc, e) => acc + (e / 2.0) ** 2, 0)) : 0;
        return {
          label: cand.label,
          hasH: hErrs.length > 0,
          hasC: cErrs.length > 0,
          hMae,
          cMae,
          hMax: hErrs.length ? Math.max(...hErrs) : 0,
          cMax: cErrs.length ? Math.max(...cErrs) : 0,
          llH,
          llC,
          llAll: llH + llC,
        };
      };
      const metrics = cands.map(evalCand);
      const softmaxPct = (vals) => {
        const m = Math.max(...vals);
        const exps = vals.map((v) => Math.exp(Math.max(-60, v - m)));
        const sum = exps.reduce((x, y) => x + y, 0) || 1;
        return exps.map((e) => Number(((e / sum) * 100).toFixed(2)));
      };
      const hasH = metrics.some((m) => m.hasH);
      const hasC = metrics.some((m) => m.hasC);
      const uAll = softmaxPct(metrics.map((m) => m.llAll * 0.9));
      const sAll = softmaxPct(metrics.map((m) => m.llAll * 1.05));
      const dp4All = softmaxPct(metrics.map((m) => m.llAll * 1.2));
      const dp4H = hasH ? softmaxPct(metrics.map((m) => m.llH * 1.15)) : metrics.map(() => null);
      const dp4C = hasC ? softmaxPct(metrics.map((m) => m.llC * 1.15)) : metrics.map(() => null);
      const ranked = metrics
        .map((m, i) => ({
          label: m.label,
          rank: 0,
          udp4_plus: { h_pct: dp4H[i], c_pct: dp4C[i], all_pct: uAll[i] },
          sdp4_plus: { h_pct: dp4H[i], c_pct: dp4C[i], all_pct: sAll[i] },
          dp4_plus: { h_pct: dp4H[i], c_pct: dp4C[i], all_pct: dp4All[i] },
          ln_likelihood: Number(m.llAll.toFixed(3)),
          h_fit: m.hasH ? { slope: 1.01, intercept_ppm: -0.02, corrected_mae_ppm: Number((m.hMae * 0.8).toFixed(3)), max_abs_err_ppm: Number(m.hMax.toFixed(3)) } : null,
          c_fit: m.hasC ? { slope: 1.02, intercept_ppm: -0.25, corrected_mae_ppm: Number((m.cMae * 0.8).toFixed(3)), max_abs_err_ppm: Number(m.cMax.toFixed(3)) } : null,
        }))
        .sort((x, y) => y.dp4_plus.all_pct - x.dp4_plus.all_pct)
        .map((item, idx) => ({ ...item, rank: idx + 1 }));
      return {
        ok: true,
        report: {
          parameter_level: level,
          candidates: ranked,
          best_label: ranked[0].label,
          warnings: [],
        },
        error: null,
      };
    },
    nmr_predict_3d_forward: (a) => {
      const r = a.req || a || {};
      return {
        ok: true,
        smiles: String(r.smiles || activeCompound().smiles || 'CC(=O)Oc1ccccc1C(=O)O'),
        conformer_count: 2,
        method: 'etkdgv3_mmff94s',
        used_rdkit: true,
        force_field: 'mmff94s',
        used_sidecar: false,
        sidecar: null,
        sidecar_error: null,
        elapsed_ms: 4.2,
        solvent: String(r.solvent || 'CDCl3'),
        temperature_k: Number(r.temperature_k ?? 298.15),
        conformer_weights: [0.68, 0.32],
        shifts: [
          {
            atom_index: 0,
            atom_id: 1,
            nucleus: '1H',
            base_hose_ppm: 7.18,
            ring_current_delta_ppm: 0.04,
            anisotropy_delta_ppm: 0.0,
            gamma_gauche_delta_ppm: 0.0,
            predicted_ppm: 7.22,
            conformer_std_ppm: 0.03,
            uncertainty_ppm: 0.14,
            exchangeable: false,
            rotor_averaged: false,
            environment: 'Aromatic CH',
            hose_code: 'H-1;C(CC/CC,C)',
            per_conformer: [],
          },
          {
            atom_index: 1,
            atom_id: 2,
            nucleus: '13C',
            base_hose_ppm: 141.1,
            ring_current_delta_ppm: 0.0,
            anisotropy_delta_ppm: 0.0,
            gamma_gauche_delta_ppm: -0.3,
            predicted_ppm: 140.8,
            conformer_std_ppm: 0.18,
            uncertainty_ppm: 1.4,
            exchangeable: false,
            rotor_averaged: false,
            environment: 'Aromatic Cq',
            hose_code: 'C-3;CC(C/C)',
            per_conformer: [],
          },
        ],
        couplings: [
          {
            kind: '3J_HH',
            path: [0, 1, 2, 3],
            atom_ids: [1, 4],
            pathway: 'Haasnoot-de Leeuw-Altona',
            j_hz: 7.2,
            conformer_std_hz: 0.3,
            exchangeable: false,
            rotor_averaged: false,
            per_conformer: [],
          },
        ],
        aromatic_rings: [{ atom_indices: [0, 1, 2, 3, 4, 5], relative_intensity: 1.0 }],
        warnings: [],
      };
    },
    ms_build_covalent_adduct: (a) => {
      const r = a.req || a || {};
      const PROTON = 1.007276466621;
      const SODIUM = 22.989220702;
      const MONO = {
        C: 12.0, H: 1.00782503223, N: 14.00307400443, O: 15.99491461957,
        S: 31.9720711744, P: 30.97376199842, F: 18.99840316273, Cl: 34.968852682,
        Br: 78.9183376, I: 126.9044719, Si: 27.97692653465, B: 11.00930536,
        Na: 22.989769282, K: 38.9637064864, Pt: 194.9647911, Se: 79.9165218,
      };
      const AVG = {
        C: 12.0107, H: 1.00794, N: 14.0067, O: 15.9994, S: 32.065, P: 30.973762,
        F: 18.998403, Cl: 35.453, Br: 79.904, I: 126.90447, Si: 28.0855, B: 10.811,
        Na: 22.989769, K: 39.0983, Pt: 195.084, Se: 78.971,
      };
      const NUC = {
        CysSh: { label: 'Cys-SH', formula: 'C3H7NO2S' },
        Glutathione: { label: 'Glutathione (GSH)', formula: 'C10H17N3O6S', gsh: true },
        LysNh2: { label: 'Lys-ε-NH2', formula: 'C6H14N2O2' },
        HisN: { label: 'His-N', formula: 'C6H9N3O2' },
        ArgGuanidino: { label: 'Arg', formula: 'C6H14N4O2' },
        NTermNh2: { label: 'N-term (Hb-Val)', formula: 'C5H11NO2' },
        TyrOh: { label: 'Tyr-OH', formula: 'C9H11NO3' },
        SerOh: { label: 'Ser-OH', formula: 'C3H7NO3' },
        dG_N2: { label: 'dG-N2', formula: 'C10H13N5O4', sugar: 'deoxyribose', baseMz: 152.0567, baseLabel: '[Gua+H]+' },
        dG_N7: { label: 'dG-N7', formula: 'C10H13N5O4', sugar: 'deoxyribose', baseMz: 152.0567, baseLabel: '[Gua+H]+' },
        dG_N7_depurinated: { label: 'Gua-N7 (depurinated)', formula: 'C5H5N5O', baseMz: 152.0567, baseLabel: '[Gua+H]+' },
        dG_O6: { label: 'dG-O6', formula: 'C10H13N5O4', sugar: 'deoxyribose', baseMz: 152.0567, baseLabel: '[Gua+H]+' },
        dA_N6: { label: 'dA-N6', formula: 'C10H13N5O3', sugar: 'deoxyribose', baseMz: 136.0618, baseLabel: '[Ade+H]+' },
        dC_N4: { label: 'dC-N4', formula: 'C9H13N3O4', sugar: 'deoxyribose', baseMz: 112.0505, baseLabel: '[Cyt+H]+' },
        dT_O4: { label: 'dT-O4', formula: 'C10H14N2O5', sugar: 'deoxyribose', baseMz: 127.0502, baseLabel: '[Thy+H]+' },
        rG_N7: { label: 'rG-N7', formula: 'C10H13N5O5', sugar: 'ribose', baseMz: 152.0567, baseLabel: '[Gua+H]+' },
        rA_N6: { label: 'rA-N6', formula: 'C10H13N5O4', sugar: 'ribose', baseMz: 136.0618, baseLabel: '[Ade+H]+' },
        rC_N4: { label: 'rC-N4', formula: 'C9H13N3O5', sugar: 'ribose', baseMz: 112.0505, baseLabel: '[Cyt+H]+' },
      };
      const ELEC = {
        acrolein: { label: 'Acrolein', formula: 'C3H4O' },
        '4-hne': { label: '4-HNE', formula: 'C9H16O2' },
        mda: { label: 'MDA', formula: 'C3H4O2' },
        glyoxal: { label: 'Glyoxal', formula: 'C2H2O2' },
        methylglyoxal: { label: 'Methylglyoxal', formula: 'C3H4O2' },
        formaldehyde: { label: 'Formaldehyde', formula: 'CH2O' },
        acetaldehyde: { label: 'Acetaldehyde', formula: 'C2H4O' },
        crotonaldehyde: { label: 'Crotonaldehyde', formula: 'C4H6O' },
        'styrene-oxide': { label: 'Styrene oxide', formula: 'C8H8O' },
        badge: { label: 'BADGE', formula: 'C21H24O4' },
        'bpa-o-quinone': { label: 'BPA-o-quinone', formula: 'C15H14O3' },
        bhet: { label: 'BHET (PET)', formula: 'C12H14O6' },
        'terephthalic-acid': { label: 'Terephthalic acid', formula: 'C8H6O4' },
        mehp: { label: 'MEHP', formula: 'C16H22O4' },
        dbp: { label: 'DBP', formula: 'C16H22O4' },
        'epsilon-caprolactam': { label: 'Epsilon-caprolactam', formula: 'C6H11NO' },
        acrylamide: { label: 'Acrylamide', formula: 'C3H5NO' },
        'vinyl-chloride-epoxide': { label: 'Vinyl chloride epoxide', formula: 'C2H3ClO' },
        'ethylene-oxide': { label: 'Ethylene oxide', formula: 'C2H4O' },
        'propylene-oxide': { label: 'Propylene oxide', formula: 'C3H6O' },
        bpde: { label: 'BPDE', formula: 'C20H14O3' },
        nem: { label: 'NEM', formula: 'C6H7NO2' },
        iam: { label: 'IAM', formula: 'C2H4INO' },
        '4-vinylpyridine': { label: '4-Vinylpyridine', formula: 'C7H7N' },
        cisplatin: { label: 'Cisplatin [Pt(NH3)2]', formula: 'H6N2Pt' },
        chlorambucil: { label: 'Chlorambucil', formula: 'C14H19Cl2NO2' },
      };
      const MECH_LABELS = {
        michael_addition: 'Michael Addition',
        epoxide_ring_opening: 'Epoxide Ring Opening',
        schiff_base: 'Schiff Base (-H2O)',
        acylation: 'Acylation',
        sn2_alkylation: 'SN2 Alkylation',
        crosslink: 'Crosslink',
      };
      const parseF = (str) => {
        const counts = {};
        const re = /(Cl|Br|Si|Na|Pt|Se|[CHNOPSFIBK])(\d*)/g;
        let m;
        while ((m = re.exec(String(str || ''))) !== null) {
          counts[m[1]] = (counts[m[1]] || 0) + (m[2] ? Number(m[2]) : 1);
        }
        return counts;
      };
      const formatHill = (counts) => {
        const keys = Object.keys(counts).filter((k) => counts[k] > 0);
        const hasC = counts.C > 0;
        const ordered = [];
        if (hasC) ordered.push('C');
        if (hasC && counts.H > 0) ordered.push('H');
        for (const k of keys.sort()) {
          if (hasC && (k === 'C' || k === 'H')) continue;
          ordered.push(k);
        }
        return ordered.map((k) => `${k}${counts[k] > 1 ? counts[k] : ''}`).join('');
      };
      const massOf = (counts, tbl) =>
        Object.entries(counts).reduce((acc, [el, n]) => acc + (tbl[el] || 0) * n, 0);

      const nucId = String(r.nucleophile_id || 'dG_N2');
      const elecId = String(r.electrophile_id || '4-hne');
      const mech = String(r.mechanism || 'michael_addition');
      const stoich = Math.max(1, Math.min(6, Number(r.stoichiometry ?? 1)));
      const nucMeta = nucId === 'custom'
        ? { label: r.nucleophile_label || 'Custom Nu', formula: r.custom_nucleophile_formula || 'C10H13N5O4' }
        : (NUC[nucId] || NUC.dG_N2);
      const elecMeta = elecId === 'custom'
        ? { label: r.electrophile_label || 'Custom E', formula: r.custom_electrophile_formula || 'C8H8O' }
        : (ELEC[elecId] || ELEC['4-hne']);

      const cNu = parseF(nucMeta.formula);
      const cEl = parseF(elecMeta.formula);
      const leaveStr = r.leaving_group !== undefined && r.leaving_group !== null
        ? String(r.leaving_group)
        : (mech === 'schiff_base' ? 'H2O' : (elecId === 'cisplatin' && mech === 'crosslink' ? 'H2' : ''));
      const cLv = parseF(leaveStr);
      const total = { ...cNu };
      for (const [el, n] of Object.entries(cEl)) total[el] = (total[el] || 0) + n * stoich;
      for (const [el, n] of Object.entries(cLv)) {
        const next = (total[el] || 0) - n * stoich;
        if (next < 0) {
          return {
            ok: false,
            adduct_id: `${nucId}_${elecId}_${mech}`,
            display_name: `${nucMeta.label} + ${elecMeta.label}`,
            nucleophile_id: nucId,
            nucleophile_label: nucMeta.label,
            electrophile_id: elecId,
            electrophile_label: elecMeta.label,
            stoichiometry: stoich,
            mechanism: mech,
            mechanism_label: MECH_LABELS[mech] || mech,
            adduct_formula_hill: '',
            delta_mass_da: 0,
            monoisotopic_neutral_mass: 0,
            average_molecular_weight: 0,
            smiles: null,
            esi_ladder: [],
            isotope_envelope: [],
            diagnostic_fragments: [],
            warnings: [],
            error: `Impossible formula subtraction for ${el}: leaving group ${leaveStr} exceeds available atoms.`,
          };
        }
        if (next === 0) delete total[el];
        else total[el] = next;
      }
      const nuMass = massOf(cNu, MONO);
      const monoMass = massOf(total, MONO);
      const avgMass = massOf(total, AVG);
      const deltaMass = monoMass - nuMass;
      const hill = formatHill(total);
      const mh = monoMass + PROTON;
      const esi_ladder = [
        { charge_state: 'MH+', adduct_label: '[M+H]+', polarity: 'positive', charge: 1, mz: Number(mh.toFixed(6)) },
        { charge_state: 'M2H2+', adduct_label: '[M+2H]2+', polarity: 'positive', charge: 2, mz: Number(((monoMass + 2 * PROTON) / 2).toFixed(6)) },
        { charge_state: 'M3H3+', adduct_label: '[M+3H]3+', polarity: 'positive', charge: 3, mz: Number(((monoMass + 3 * PROTON) / 3).toFixed(6)) },
        { charge_state: 'M4H4+', adduct_label: '[M+4H]4+', polarity: 'positive', charge: 4, mz: Number(((monoMass + 4 * PROTON) / 4).toFixed(6)) },
        { charge_state: 'M5H5+', adduct_label: '[M+5H]5+', polarity: 'positive', charge: 5, mz: Number(((monoMass + 5 * PROTON) / 5).toFixed(6)) },
        { charge_state: 'M6H6+', adduct_label: '[M+6H]6+', polarity: 'positive', charge: 6, mz: Number(((monoMass + 6 * PROTON) / 6).toFixed(6)) },
        { charge_state: 'MNa+', adduct_label: '[M+Na]+', polarity: 'positive', charge: 1, mz: Number((monoMass + SODIUM).toFixed(6)) },
        { charge_state: 'M-H-', adduct_label: '[M-H]-', polarity: 'negative', charge: -1, mz: Number((monoMass - PROTON).toFixed(6)) },
      ];
      const isotope_envelope = total.Pt > 0
        ? [
            { nominal_offset: -1, offset_label: 'M-1', mz: Number((mh - 1.00211).toFixed(6)), relative_intensity: 93.8, probability: 0.281 },
            { nominal_offset: 0, offset_label: 'M', mz: Number(mh.toFixed(6)), relative_intensity: 100.0, probability: 0.300 },
            { nominal_offset: 1, offset_label: 'M+1', mz: Number((mh + 1.00016).toFixed(6)), relative_intensity: 80.5, probability: 0.241 },
            { nominal_offset: 2, offset_label: 'M+2', mz: Number((mh + 2.00351).toFixed(6)), relative_intensity: 12.6, probability: 0.038 },
            { nominal_offset: 3, offset_label: 'M+3', mz: Number((mh + 3.00310).toFixed(6)), relative_intensity: 22.8, probability: 0.068 },
          ]
        : [
            { nominal_offset: 0, offset_label: 'M', mz: Number(mh.toFixed(6)), relative_intensity: 100.0, probability: 0.78 },
            { nominal_offset: 1, offset_label: 'M+1', mz: Number((mh + 1.00335).toFixed(6)), relative_intensity: Number(Math.min(95, (total.C || 10) * 1.1).toFixed(1)), probability: 0.17 },
            { nominal_offset: 2, offset_label: 'M+2', mz: Number((mh + 2.00671).toFixed(6)), relative_intensity: Number(Math.min(60, ((total.C || 10) * 0.12) + (total.S || 0) * 4.2 + (total.Cl || 0) * 32.0).toFixed(1)), probability: 0.05 },
          ];
      const diagnostic_fragments = [];
      if (nucMeta.sugar === 'deoxyribose') {
        diagnostic_fragments.push({
          label: "2'-Deoxyribose neutral loss",
          kind: 'neutral_loss',
          target_da_or_mz: 116.047344,
          polarity: 'positive',
          is_signature: true,
          formula_loss_or_ion: 'C5H8O3',
          diagnostic_note: 'Canonical 2-deoxyribonucleoside CNL (-116.0473 Da)',
        });
      } else if (nucMeta.sugar === 'ribose') {
        diagnostic_fragments.push({
          label: 'Ribose neutral loss',
          kind: 'neutral_loss',
          target_da_or_mz: 132.042259,
          polarity: 'positive',
          is_signature: true,
          formula_loss_or_ion: 'C5H8O4',
          diagnostic_note: 'Canonical RNA nucleoside CNL (-132.0423 Da)',
        });
      }
      if (nucMeta.baseMz) {
        diagnostic_fragments.push({
          label: `Nucleobase product ion ${nucMeta.baseLabel}`,
          kind: 'product_ion',
          target_da_or_mz: nucMeta.baseMz,
          polarity: 'positive',
          is_signature: true,
          formula_loss_or_ion: nucMeta.baseLabel,
          diagnostic_note: 'Protonated nucleobase fragment ion in MS/MS',
        });
      }
      if (nucMeta.gsh) {
        diagnostic_fragments.push({
          label: 'Pyroglutamate neutral loss (GSH)',
          kind: 'neutral_loss',
          target_da_or_mz: 129.042593,
          polarity: 'positive',
          is_signature: true,
          formula_loss_or_ion: 'C5H7NO3',
          diagnostic_note: 'Diagnostic glutathione CNL (-129.0426 Da)',
        });
      }
      if (diagnostic_fragments.length === 0) {
        diagnostic_fragments.push({
          label: 'Formic acid neutral loss',
          kind: 'neutral_loss',
          target_da_or_mz: 46.005479,
          polarity: 'positive',
          is_signature: false,
          formula_loss_or_ion: 'CH2O2',
          diagnostic_note: 'Alpha-amino-acid immonium cleavage (-46.0055 Da)',
        });
      }
      return {
        ok: true,
        adduct_id: `${nucId}_${elecId}_${mech}`,
        display_name: `${nucMeta.label} + ${elecMeta.label}`,
        nucleophile_id: nucId,
        nucleophile_label: nucMeta.label,
        electrophile_id: elecId,
        electrophile_label: elecMeta.label,
        stoichiometry: stoich,
        mechanism: mech,
        mechanism_label: MECH_LABELS[mech] || mech,
        adduct_formula_hill: hill,
        delta_mass_da: Number(deltaMass.toFixed(6)),
        monoisotopic_neutral_mass: Number(monoMass.toFixed(6)),
        average_molecular_weight: Number(avgMass.toFixed(4)),
        smiles: null,
        esi_ladder,
        isotope_envelope,
        diagnostic_fragments,
        warnings: [],
        error: null,
      };
    },
    ms_screen_mzml_adducts: (a) => {
      const r = a.req || a || {};
      const explicitPath = typeof r.mzml_path === 'string' ? r.mzml_path.trim() : '';
      if (explicitPath) {
        if (/[\x00-\x1f\x7f]/.test(explicitPath)) {
          throw new Error('mzml_path must not contain control characters');
        }
        if (!/\.mzml$/i.test(explicitPath)) {
          throw new Error(`mzml_path must have a .mzML extension (got \`${explicitPath}\`)`);
        }
      }
      const resolvedMzmlPath = explicitPath || mock.mzml?.loaded_path || '';
      if (!resolvedMzmlPath) {
        throw new Error(
          'no active .mzML LC-HRMS/MS run is loaded; load an .mzML file or provide `mzml_path`',
        );
      }
      const polarity = String(r.polarity || 'positive');
      const targets = Array.isArray(r.targets) ? r.targets : [];
      const ms1TolPpm = Number.isFinite(Number(r.ms1_ppm_tol)) ? Number(r.ms1_ppm_tol) : 5.0;
      const chargeLabel = polarity === 'negative' ? '[M-H]-' : '[M+H]+';
      const preferred = [];
      const cisHit = targets.find((t) => /cisplatin/i.test(`${t.electrophile_id} ${t.name}`));
      if (cisHit) preferred.push(cisHit);
      for (const t of targets) {
        if (preferred.length >= 3) break;
        if (!preferred.some((p) => p.target_id === t.target_id)) preferred.push(t);
      }
      const tiers = ['tier1_confirmed', 'tier2_putative', 'tier3_ms1_only'];
      const rts = [3.84, 5.12, 6.45];
      const errPpms = [0.64, -1.42, 2.35];
      const cosines = [0.994, 0.962, 0.928];
      const intensities = [6.42e5, 2.85e5, 9.14e4];
      const hits = preferred.map((t, idx) => {
        const theo = polarity === 'negative' && Number.isFinite(t.target_mz_neg)
          ? Number(t.target_mz_neg)
          : Number(t.target_mz_pos || 495.1063);
        const errPpm = errPpms[idx] ?? 1.2;
        const obs = Number((theo * (1 + errPpm * 1e-6)).toFixed(5));
        const tier = tiers[idx] ?? 'tier3_ms1_only';
        const diags = [];
        if (tier === 'tier1_confirmed') {
          diags.push({
            rule_label: "2'-Deoxyribose CNL (-116.0473 Da)",
            kind: 'neutral_loss',
            is_signature: true,
            expected_da_or_mz: 116.0473,
            observed_da_or_mz: 116.0476,
            error_ppm: 2.58,
          });
          diags.push({
            rule_label: '[Gua+H]+ (152.0567)',
            kind: 'product_ion',
            is_signature: true,
            expected_da_or_mz: 152.0567,
            observed_da_or_mz: 152.0569,
            error_ppm: 1.31,
          });
        } else if (tier === 'tier2_putative') {
          diags.push({
            rule_label: "2'-Deoxyribose CNL (-116.0473 Da)",
            kind: 'neutral_loss',
            is_signature: true,
            expected_da_or_mz: 116.0473,
            observed_da_or_mz: 116.0479,
            error_ppm: 5.17,
          });
        }
        return {
          hit_id: `adduct_hit_${idx + 1}`,
          target_id: t.target_id,
          adduct_name: t.name,
          adduct_formula_hill: t.formula_hill,
          charge_label: chargeLabel,
          confidence_tier: tier,
          apex_rt_min: rts[idx] ?? 4.5,
          theoretical_mz: Number(theo.toFixed(5)),
          observed_mz: obs,
          ms1_error_ppm: errPpm,
          isotope_cosine: cosines[idx] ?? 0.94,
          apex_intensity: intensities[idx] ?? 1.0e5,
          matched_ms2_diagnostics: diags,
          polarity,
        };
      });
      const tier1Count = hits.filter((h) => h.confidence_tier === 'tier1_confirmed').length;
      const tier2Count = hits.filter((h) => h.confidence_tier === 'tier2_putative').length;
      const tier3Count = hits.filter((h) => h.confidence_tier === 'tier3_ms1_only').length;
      return {
        ok: true,
        mzml_path: resolvedMzmlPath,
        polarity,
        candidates_screened: targets.length,
        elapsed_ms: 8.6,
        ms1_scan_count: mock.mzml?.ms1_count ?? 150,
        ms2_scan_count: mock.mzml?.ms2_count ?? 30,
        tier1_confirmed_count: tier1Count,
        tier2_putative_count: tier2Count,
        tier3_ms1_only_count: tier3Count,
        hits,
        warnings: [],
        summary: `Screened ${targets.length} target(s): ${tier1Count} Tier 1, ${tier2Count} Tier 2, ${tier3Count} Tier 3 hit(s)`,
        error: null,
        is_demo: false,
        screened_ms1_ppm_tol: ms1TolPpm,
      };
    },
    ai_verify_structure_25_gates: (a) => {
      const r = a.req || a || {};
      const cands = Array.isArray(r.candidates) && r.candidates.length > 0
        ? r.candidates
        : [{ id: 'cand_1', label: activeCompound().label || 'Aspirin', smiles: activeCompound().smiles || 'CC(=O)Oc1ccccc1C(=O)O' }];
      const formula = String(r.target_formula || activeCompound().formula || 'C9H8O4');
      const exactMass = Number.isFinite(Number(r.target_exact_mass_da))
        ? Number(r.target_exact_mass_da)
        : Number(activeCompound().codata_exact_mass || 180.04226);
      const tolPpm = Number.isFinite(Number(r.hrms_ppm_tol)) ? Number(r.hrms_ppm_tol) : 5.0;
      const obsMh = Number.isFinite(Number(r.observed?.observed_hrms_mh))
        ? Number(r.observed.observed_hrms_mh)
        : Number((exactMass + 1.00728 + 0.00012).toFixed(5));
      const predMh = Number((exactMass + 1.00728).toFixed(5));
      const errPpm = Number((((obsMh - predMh) / predMh) * 1e6).toFixed(2));
      const gateCatalog = [
        ['G01', 'RDKit/SMILES Parse & Sanitization', 'valence_electronic'],
        ['G02', 'Octet & Valence Bounds', 'valence_electronic'],
        ['G03', 'Formal-Charge Realism & Net-Charge Parity', 'valence_electronic'],
        ['G04', 'Unpaired Radical Guard', 'valence_electronic'],
        ['G05', 'Small-Ring Cumulated Double/Triple Bonds', 'valence_electronic'],
        ['G06', 'Exact Molecular Formula Match', 'formula_mass'],
        ['G07', 'HRMS Monoisotopic Exact Mass Tolerance', 'formula_mass'],
        ['G08', 'Double Bond Equivalents (DBE) Parity', 'formula_mass'],
        ['G09', 'Nitrogen Rule Parity Consistency', 'formula_mass'],
        ['G10', 'Single Connected Component Check', 'formula_mass'],
        ['G11', "Bredt's Rule Bridgehead Double Bond", 'ring_strain_topology'],
        ['G12', 'Strained Trans-Cycloalkene Guard', 'ring_strain_topology'],
        ['G13', 'Cyclopropadiene & Anti-Aromatic Small-Ring Clash', 'ring_strain_topology'],
        ['G14', '3-Membered Spiro/Bridged Ring-Junction Strain', 'ring_strain_topology'],
        ['G15', 'Aromaticity & Kekule Canonicalization Consistency', 'ring_strain_topology'],
        ['G16', 'Stereocenter Completeness', 'stereo_symmetry'],
        ['G17', 'Spurious Stereochemistry Guard', 'stereo_symmetry'],
        ['G18', '13C Symmetry-Class Cardinality', 'stereo_symmetry'],
        ['G19', 'Total Non-Exchangeable 1H Integral Parity', 'stereo_symmetry'],
        ['G20', 'HSQC / DEPT-135 Carbon-Multiplicity Compatibility', 'stereo_symmetry'],
        ['G21', 'Carbonyl 13C (160-220 ppm) Parity', 'spectral_functional'],
        ['G22', 'Aldehyde 1H / 13C Parity', 'spectral_functional'],
        ['G23', 'Aromatic Region 1H / 13C Parity', 'spectral_functional'],
        ['G24', 'Oxygenated / Heteroatom sp3 1H / 13C Parity', 'spectral_functional'],
        ['G25', 'Canonical InChIKey Cohort Distinctness', 'spectral_functional'],
      ];
      const ranked = cands.map((cand, idx) => {
        const isTop = idx === 0;
        const outcomes = gateCatalog.map(([gate_id, name, family]) => {
          if (!isTop && gate_id === 'G18') {
            return {
              gate_id,
              name,
              family,
              status: 'fail',
              message: 'Topological 13C symmetry class count does not match observed spectrum.',
              remediation: 'Adjust ring substitution pattern to match the observed aromatic symmetry.',
            };
          }
          return {
            gate_id,
            name,
            family,
            status: 'pass',
            message: `${name} verified deterministically.`,
            remediation: null,
          };
        });
        const passed_count = outcomes.filter((o) => o.status === 'pass').length;
        const failed_count = outcomes.filter((o) => o.status === 'fail').length;
        return {
          rank: idx + 1,
          id: cand.id,
          label: cand.label,
          smiles: cand.smiles,
          gate_report: {
            input_smiles: cand.smiles,
            canonical_smiles: cand.smiles,
            inchikey: isTop ? 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N' : `MOCKKEY${idx + 1}UHFFFAOYSA-N`,
            formula,
            neutral_monoisotopic_mass_da: exactMass,
            used_rdkit: true,
            passed_count,
            failed_count,
            skipped_count: 0,
            all_passed: failed_count === 0,
            outcomes,
          },
          combined_score: Number(Math.max(0.45, 0.96 - idx * 0.22).toFixed(2)),
          hrms: {
            formula,
            neutral_monoisotopic_mass: exactMass,
            predicted_mh: predMh,
            observed_mh: obsMh,
            error_ppm: errPpm,
            abs_error_ppm: Math.abs(errPpm),
            tolerance_ppm: tolPpm,
            within_tolerance: Math.abs(errPpm) <= tolPpm,
            score: 0.99,
          },
          proton_1d: {
            observed_count: 5,
            predicted_signal_count: 5,
            matched_count: isTop ? 5 : 3,
            excess_observed_count: 0,
            missing_predicted_count: isTop ? 0 : 2,
            mae_ppm: isTop ? 0.05 : 0.31,
            rmsd_ppm: isTop ? 0.07 : 0.39,
            max_abs_error_ppm: isTop ? 0.12 : 0.65,
            score: isTop ? 0.95 : 0.66,
          },
          carbon_13c: {
            observed_count: 9,
            predicted_signal_count: 9,
            matched_count: isTop ? 9 : 7,
            excess_observed_count: 0,
            missing_predicted_count: isTop ? 0 : 2,
            mae_ppm: isTop ? 0.7 : 3.4,
            rmsd_ppm: isTop ? 0.9 : 4.2,
            max_abs_error_ppm: isTop ? 1.5 : 7.1,
            score: isTop ? 0.94 : 0.64,
          },
          hsqc: {
            total_peaks: 5,
            satisfied_count: isTop ? 5 : 3,
            ch2_phase_mismatches: 0,
            contradictions: isTop ? 0 : 1,
            mean_shift_distance: isTop ? 0.06 : 0.29,
            score: isTop ? 0.96 : 0.69,
          },
          hmbc: {
            total_peaks: 4,
            satisfied_2_3_bond: isTop ? 4 : 2,
            weak_4_bond: 0,
            contradictions_gt_4_bond: isTop ? 0 : 1,
            score: isTop ? 0.95 : 0.61,
          },
          noesy: null,
          forward_3d: r.use_forward_nmr_3d
            ? { score: isTop ? 0.94 : 0.71, shift_mae_ppm: isTop ? 0.08 : 0.29, coupling_mae_hz: isTop ? 0.4 : 1.5 }
            : null,
          citations: [
            {
              kind: 'hrms',
              support: 'supporting',
              tag: `HRMS [M+H]+ (${formula})`,
              detail: `Observed m/z ${obsMh.toFixed(4)} matches calculated ${predMh.toFixed(4)} (${errPpm >= 0 ? '+' : ''}${errPpm.toFixed(2)} ppm).`,
              atom_ids: [],
              observed_ppm: obsMh,
              predicted_ppm: predMh,
            },
            {
              kind: 'proton_1d',
              support: isTop ? 'supporting' : 'contradicting',
              tag: '1H Aromatic Multiplet (7.22 ppm)',
              detail: isTop
                ? 'Aromatic proton chemical shift and splitting agree with the 3D conformer model.'
                : 'Aromatic proton symmetry contradicts the observed multiplet pattern.',
              atom_ids: ['a_1'],
              observed_ppm: 7.22,
              predicted_ppm: isTop ? 7.24 : 7.62,
            },
            {
              kind: 'hsqc',
              support: isTop ? 'supporting' : 'contradicting',
              tag: 'HSQC 3.71 / 45.1 ppm',
              detail: isTop
                ? 'Edited-HSQC cross-peak matches CH phase and predicted carbon shift.'
                : 'Cross-peak carbon shift deviates by >3 ppm.',
              atom_ids: ['a_2'],
              observed_ppm: 3.71,
              observed_secondary_ppm: 45.1,
              predicted_ppm: 3.72,
              bond_distance: 1,
            },
          ],
        };
      });
      const defects = ranked
        .filter((c) => c.gate_report.failed_count > 0)
        .map((c) => ({
          candidate_id: c.id,
          gate_id: 'G18',
          summary: `${c.label} failed G18 (13C Symmetry-Class Cardinality).`,
        }));
      const directives = defects.map((d) => ({
        candidate_id: d.candidate_id,
        gate_id: d.gate_id,
        instruction: 'Re-position aromatic substituent to satisfy observed 13C symmetry count.',
      }));
      const winner = ranked[0];
      return {
        rounds: [
          {
            round: 1,
            candidates: ranked,
            defects,
            directives,
          },
        ],
        ranked_candidates: ranked,
        stop_reason: `${winner.label} passed all 25 gates with composite score ${winner.combined_score.toFixed(2)}.`,
        evidence_trail: {
          rounds_executed: 1,
          total_candidates_evaluated: ranked.length,
          total_defects_identified: defects.length,
          total_directives_issued: directives.length,
          winning_candidate_id: winner.id,
          winning_round: 1,
          round_digests: [
            {
              round: 1,
              candidate_count: ranked.length,
              zero_failure_count: ranked.filter((c) => c.gate_report.failed_count === 0).length,
              defect_count: defects.length,
              directive_count: directives.length,
              top_candidate_id: winner.id,
              top_combined_score: winner.combined_score,
              top_passed_gates: winner.gate_report.passed_count,
              top_failed_gates: winner.gate_report.failed_count,
            },
          ],
        },
        markdown_summary: [
          '### 25-Gate RDKit CASE Verification Audit',
          '',
          `- Winner: **${winner.label}** (\`${winner.smiles}\`)`,
          `- Gates: **${winner.gate_report.passed_count}/25 passed** (${winner.gate_report.failed_count} failed)`,
          `- HRMS: \`${formula}\` (${errPpm >= 0 ? '+' : ''}${errPpm.toFixed(2)} ppm)`,
        ].join('\n'),
      };
    },
    // ---- v1.3 Open Lookup, ORD Export, Certified Chiral & PDA Homogeneity ----
    lookup_get_status: () => ({
      ready: true,
      privacy_mode: 'strict_offline',
      zero_egress_locked: false,
      pack_dir: '/mock/open-lookup-pack',
      pack_source: 'mock_seed',
      loaded_shards: [
        'uspto_cc0.sqlite',
        'ord_cc_by_sa_4.sqlite',
        'chembl_cc_by_sa_3.sqlite',
        'surechembl_cc_by_4.sqlite',
        'open_nmr_cc0_ccby.sqlite',
        'openalex_cc0_meta.sqlite',
      ],
      reaction_count: 142,
      compound_count: 85,
      nmr_ref_count: 64,
      byoc_loaded: false,
      byoc_count: 0,
      federated_allowlist: ['pubchem.ncbi.nlm.nih.gov', 'www.ebi.ac.uk', 'api.openalex.org', 'chemrxiv.org'],
      egress_bytes_sent: 0,
    }),
    lookup_blur_reaction_preview: (a) => {
      const req = a?.req || a || {};
      const reactant = String(req.reactant_smiles || '').trim();
      const product = String(req.product_smiles || '').trim();
      const radius = Number(req.radius_bonds ?? 2);
      const original = `${reactant}>>${product}`;
      const blurred = '[*]Br.[*]B(O)O>>[*]c1ccccc1[*]';
      return {
        original_reaction_smiles: original,
        blurred_reaction_smiles: blurred,
        reactive_center_tags: ['aryl_halide', 'boronic_acid'],
        radius_bonds: radius,
        atoms_stripped: Math.max(0, Math.floor(original.length / 4)),
        atoms_retained: 8,
        outbound_payload_json: JSON.stringify({
          blurred_reaction_smiles: blurred,
          reactive_center_tags: ['aryl_halide', 'boronic_acid'],
          radius_bonds: radius,
          mode: 'blurred_reaction_center',
        }),
      };
    },
    lookup_reaction_precedents: (a) => {
      const req = a?.req || a || {};
      const privacy = String(req.privacy_mode || 'strict_offline');
      const tClass = String(req.transformation_class || 'Suzuki-Miyaura cross-coupling');
      const rxnSmiles = String(req.reaction_smiles || req.blurred_center_smiles || 'Brc1ccc(OC)cc1.OB(O)c1ccc(F)cc1>>COc1ccc(-c2ccc(F)cc2)cc1');
      const cluster = {
        cluster_id: 'cl_suzuki_pd_etoh',
        transformation_class: tClass,
        condition_label: 'Pd(PPh3)4 (5 mol%), K2CO3 (2.0 equiv), EtOH/H2O, 80 °C, 12 h',
        scale_class: 'flask_prep',
        prophetic_only: false,
        representative_yield_median_pct: 91,
        yield_min_pct: 84,
        yield_max_pct: 95,
        experimental_count: 14,
        prophetic_count: 0,
        collapsed_family_count: 11,
        raw_record_count: 19,
        green_solvent_rating: 'recommended',
        workup_tags: ['aq_workup', 'silica_column'],
        source_shards: ['uspto_cc0.sqlite', 'ord_cc_by_sa_4.sqlite'],
        license_badges: ['CC0-1.0', 'CC-BY-SA-4.0'],
        attribution_tasl: ['USPTO CC0', 'ORD CC BY-SA 4.0'],
        stoichiometry_payload: {
          transformation_class: tClass,
          reagents: [
            { name: 'Pd(PPh3)4', formula: 'C72H60P4Pd', smiles: null, role: 'catalyst', equivalents: 0.05, mw: 1155.56 },
            { name: 'K2CO3', formula: 'CK2O3', smiles: null, role: 'reagent', equivalents: 2.0, mw: 138.21 },
          ],
          solvent: 'EtOH/H2O',
          green_solvent_rating: 'recommended',
          temp_c: 80,
          time_hours: 12,
          atmosphere: 'N2',
          citation_id: 'US20190123456A1',
          citation_doi_or_patent: 'US20190123456A1',
          license: 'cc0',
          attribution_tasl: 'USPTO CC0',
        },
        exemplars: [
          {
            record_id: 'uspto_001',
            source_shard: 'uspto_cc0.sqlite',
            source: 'USPTO / Lowe',
            license: 'cc0',
            attribution_tasl: 'USPTO CC0',
            reaction_smiles: rxnSmiles,
            yield_pct: 91,
            scale_class: 'flask_prep',
            scale_mmol: 1.0,
            prophetic: false,
            docdb_family_id: 'DOCDB-10042',
            canonical_publication_id: 'US20190123456A1',
            collapsed_family_count: 3,
            collapsed_publications: ['US20190123456A1', 'EP3456789A1', 'WO2018123456A1'],
            doi_or_patent: 'US20190123456A1',
            year: 2019,
            solvent: 'EtOH/H2O',
            temp_c: 80,
            time_hours: 12,
            metal: 'Pd',
          },
        ],
      };
      const prophetic = req.exclude_prophetic === false
        ? [
            {
              record_id: 'uspto_proph_01',
              source_shard: 'uspto_cc0.sqlite',
              source: 'USPTO / Lowe',
              license: 'cc0',
              attribution_tasl: 'USPTO CC0',
              reaction_smiles: rxnSmiles,
              yield_pct: null,
              scale_class: 'flask_prep',
              scale_mmol: null,
              prophetic: true,
              docdb_family_id: 'DOCDB-99001',
              canonical_publication_id: 'WO2021000001A1',
              collapsed_family_count: 2,
              collapsed_publications: ['WO2021000001A1', 'US20220000002A1'],
              doi_or_patent: 'WO2021000001A1',
              year: 2021,
              solvent: 'DMF',
              temp_c: 110,
              time_hours: 24,
              metal: 'Pd',
            },
          ]
        : [];
      return {
        clusters: [cluster],
        flask_prep_clusters: [cluster],
        nanomole_hte_clusters: [],
        prophetic_quarantine: prophetic,
        total_raw_matches: 19,
        total_after_docdb_dedup: 11,
        secondary_literature_strip: [
          {
            doi: '10.1021/ja0000001',
            title: 'Palladium-Catalyzed Cross-Coupling Precedent (OpenAlex Metadata)',
            journal: 'J. Am. Chem. Soc.',
            year: 2020,
            transformation_class: tClass,
            source_kind: 'openalex_cc0',
            badge: 'OpenAlex CC0',
            external_url: 'https://doi.org/10.1021/ja0000001',
            license: 'cc0',
          },
        ],
        privacy_mode_used: privacy,
        federated_audit: null,
      };
    },
    lookup_compound_novelty: (a) => {
      const req = a?.req || a || {};
      const privacy = String(req.privacy_mode || 'strict_offline');
      const ik = String(req.inchikey || activeCompound().inchi_key || 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N');
      const name = String(req.name || activeCompound().label || 'Aspirin');
      return {
        query_inchikey: ik,
        connectivity_layer: ik.slice(0, 14),
        exact_match: true,
        novelty_status: 'exact_prior_art_found',
        patent_family_count: 4,
        earliest_priority_year: 1998,
        surechembl_hits: [
          {
            record_id: 'sch_001',
            inchikey: ik,
            connectivity_layer: ik.slice(0, 14),
            match_type: 'exact_inchikey',
            preferred_name: name,
            surechembl_id: 'SCHEMBL1234',
            pubchem_cid: 2244,
            docdb_family_id: 'DOCDB-2244',
            patent_id: 'US6000001A',
            priority_year: 1998,
            patent_family_count: 4,
            license: 'cc_by4',
            attribution_tasl: 'SureChEMBL CC BY 4.0',
          },
        ],
        uspto_reaction_count: 12,
        chembl_summary: req.include_chembl_share_alike === false
          ? null
          : {
              chembl_id: 'CHEMBL25',
              inchikey: ik,
              preferred_name: name,
              max_phase: 4,
              target_count: 3,
              bioactivity_count: 18,
              top_target_summary: 'COX-1 / COX-2 (IC50 1.2 uM)',
              pubchem_cid: 2244,
              license: 'cc_by_sa3',
              license_badge: 'CC BY-SA 3.0',
              attribution_tasl: 'ChEMBL CC BY-SA 3.0',
            },
        byoc_hits: [],
        external_links: [
          { id_type: 'PubChem', identifier: 'CID 2244', url: 'https://pubchem.ncbi.nlm.nih.gov/compound/2244' },
        ],
        privacy_mode_used: privacy,
        federated_compounds: [],
        federated_literature: [],
        federated_audit: null,
      };
    },
    lookup_reference_nmr: (a) => {
      const req = a?.req || a || {};
      const nucleus = String(req.nucleus || '1H');
      const name = String(req.compound_name || activeCompound().label || 'Aspirin');
      const ik = String(req.inchikey || activeCompound().inchi_key || 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N');
      return {
        overlays: [
          {
            spectrum_id: `bmrb_${nucleus.toLowerCase()}_mock`,
            compound_name: name,
            inchikey: ik,
            nucleus,
            solvent: String(req.solvent || 'CDCl3'),
            frequency_mhz: nucleus === '13C' ? 125 : 500,
            peaks: nucleus === '13C'
              ? [
                  { ppm: 169.8, multiplicity: 's', j_hz: [], integration: null, assignment: 'C=O' },
                  { ppm: 134.5, multiplicity: 's', j_hz: [], integration: null, assignment: 'Ar-C' },
                ]
              : [
                  { ppm: 8.11, multiplicity: 'dd', j_hz: [7.9, 1.7], integration: 1.0, assignment: 'H6' },
                  { ppm: 2.35, multiplicity: 's', j_hz: [], integration: 3.0, assignment: 'OAc' },
                ],
            source_id: 'bmse000231',
            source_doi: '10.13018/BMSE000231',
            license: 'cc_by4',
            attribution: 'BMRB Open NMR (CC BY 4.0)',
            overlay_disclaimer: 'Reference literature peaks for visual comparison only.',
            match_score: 0.96,
          },
        ],
        source_shard: 'open_nmr_cc0_ccby.sqlite',
        privacy_mode_used: 'strict_offline',
      };
    },
    lookup_export_verified_ord: (a) => {
      const req = a?.req || a || {};
      const embargo = req.embargo_until_doi !== false;
      const ready = !embargo || Boolean(String(req.doi_or_preprint || '').trim());
      const rxnId = String(req.reaction_id || 'bs_ord_mock_001');
      const license = String(req.depositor_license || 'cc_by_sa4');
      const pii = req.depositor_email && !req.allow_depositor_email
        ? ['depositor_email:stripped_opt_in_required']
        : [];
      return {
        schema_version: 'ord-schema-v0.3',
        reaction_id: rxnId,
        depositor_license: license,
        embargo_until_doi: embargo,
        ready_for_public_submission: ready,
        ord_reaction_json: {
          schema_version: 'ord-schema-v0.3',
          reaction_id: rxnId,
          identifiers: [
            { type: 'REACTION_SMILES', value: String(req.reaction_smiles || '') },
            { type: 'NAME', value: String(req.title || 'Untitled Reaction') },
          ],
          provenance: {
            doi: req.doi_or_preprint || null,
            license: license === 'cc0' ? 'CC0-1.0' : 'CC-BY-SA-4.0',
            embargo_until_doi: embargo,
            ready_for_public_submission: ready,
          },
        },
        nmredata_manifest_json: {
          manifest_version: '1.0',
          reaction_id: rxnId,
          nmredata_sha256: req.nmredata_sha256 || null,
          hrms_verified: Boolean(req.hrms_verified),
        },
        pii_redactions_applied: pii,
        ord_json_sha256: 'a'.repeat(64),
        manifest_sha256: 'b'.repeat(64),
        bundle_sha256: 'c'.repeat(64),
      };
    },
    ms_analyze_chiral_certified: (a) => {
      const req = a?.req || a || {};
      const conv = String(req.convention || 'usp621_harmonized');
      const split = String(req.split_mode || 'auto');
      const skim = split !== 'perpendicular_drop';
      const ee = skim ? 96.4 : 94.8;
      const hasRac = Boolean(req.racemate_mzml_path || req.racemate_trace_json);
      const rs = 2.18;
      const minRs = Number(req.min_resolution_rs ?? 1.5);
      return {
        major_retention_min: 7.42,
        minor_retention_min: 8.15,
        major_area: 98.2,
        minor_area: 1.8,
        ee_pct: ee,
        perp_drop_ee_percent: 94.8,
        er_major_pct: 50 + ee / 2,
        er_minor_pct: 50 - ee / 2,
        resolution_rs: rs,
        split_mode: skim ? 'exponential_tangent_skim' : 'perpendicular_drop',
        rider_skim_applied: skim,
        rider_skim_recommended: true,
        racemate_ee_pct: hasRac ? 0.6 : null,
        racemate_resolution_rs: hasRac ? 2.12 : null,
        certified: hasRac && rs >= minRs,
        convention: conv,
        convention_badge:
          conv === 'usp_legacy_tangent'
            ? 'USP Legacy [Tangent, T@5%]'
            : conv === 'foley_dorsey_emg'
              ? 'Foley-Dorsey EMG [As@10%]'
              : 'USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]',
        warnings: hasRac ? [] : ['No paired racemate reference attached; uncertified %ee estimate.'],
      };
    },
    ms_analyze_pda_homogeneity: (a) => {
      const req = a?.req || a || {};
      const start = Number(req.start_min ?? 7.1);
      const end = Number(req.end_min ?? 7.7);
      return {
        label: 'PDA Spectral Homogeneity (Chromophore Similarity)',
        start_min: start,
        end_min: end,
        apex_rt_min: (start + end) * 0.5,
        max_absorbance_au: 0.74,
        saturation_warning: false,
        min_cosine_similarity: 0.9984,
        mean_cosine_similarity: 0.9992,
        max_spectral_angle_deg: 3.24,
        is_homogeneous: true,
        caveat:
          'Permanent caveat: PDA chromophore similarity cannot distinguish co-eluting isomers or impurities that share an identical UV-Vis chromophore.',
        warnings: [],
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
