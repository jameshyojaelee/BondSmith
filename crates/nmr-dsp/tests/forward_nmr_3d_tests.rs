//! Integration tests for the 3D-conformer forward NMR predictor and the loopback sidecar
//! contract. All geometries are built analytically in this file.

use nmr_dsp::forward_nmr_3d::*;
use nmr_dsp::{NmrDspError, Solvent};

type V3 = [f64; 3];

const CC: f64 = 1.53;
const CH: f64 = 1.09;

// ---------------------------------------------------------------------------
// Molecule builder
// ---------------------------------------------------------------------------

#[derive(Clone, Default)]
struct Mol {
    atoms: Vec<Atom3DNode>,
    bonds: Vec<Bond3DEdge>,
    xyz: Vec<V3>,
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V3) -> V3 {
    mul(a, 1.0 / dot(a, a).sqrt())
}

/// Position at `length` from `c` with `angle` to `b` and dihedral `d` to `a` (degrees).
fn place(a: V3, b: V3, c: V3, length: f64, angle: f64, d: f64) -> V3 {
    let (angle, d) = (angle.to_radians(), d.to_radians());
    let bc = unit(sub(c, b));
    let n = unit(cross(sub(b, a), bc));
    let m = cross(n, bc);
    let local = [
        -length * angle.cos(),
        length * angle.sin() * d.cos(),
        length * angle.sin() * d.sin(),
    ];
    add(
        c,
        add(add(mul(bc, local[0]), mul(m, local[1])), mul(n, local[2])),
    )
}

impl Mol {
    fn atom(&mut self, element: &str, xyz: V3) -> usize {
        self.atoms.push(Atom3DNode {
            id: 1000 + self.atoms.len() as u64,
            element: element.to_string(),
            formal_charge: 0,
        });
        self.xyz.push(xyz);
        self.atoms.len() - 1
    }

    fn bond(&mut self, a: usize, b: usize, order: u8) {
        self.bonds.push(Bond3DEdge {
            begin_idx: a,
            end_idx: b,
            order,
        });
    }

    /// Adds an atom bonded to `c` using internal coordinates relative to `a-b-c`.
    #[allow(clippy::too_many_arguments)]
    fn grow(
        &mut self,
        el: &str,
        a: usize,
        b: usize,
        c: usize,
        len: f64,
        ang: f64,
        dih: f64,
    ) -> usize {
        let xyz = place(self.xyz[a], self.xyz[b], self.xyz[c], len, ang, dih);
        let i = self.atom(el, xyz);
        self.bond(c, i, 1);
        i
    }

    /// Completes `c` with three staggered hydrogens relative to `a-b-c`.
    fn methyl_hydrogens(&mut self, a: usize, b: usize, c: usize) -> [usize; 3] {
        [60.0, 180.0, 300.0].map(|d| self.grow("H", a, b, c, CH, 109.47, d))
    }

    /// Substituent pointing away from the two in-plane neighbors of `center`.
    fn outward(
        &mut self,
        el: &str,
        center: usize,
        n1: usize,
        n2: usize,
        len: f64,
        order: u8,
    ) -> usize {
        let c = self.xyz[center];
        let dir = unit(add(unit(sub(c, self.xyz[n1])), unit(sub(c, self.xyz[n2]))));
        let i = self.atom(el, add(c, mul(dir, len)));
        self.bond(center, i, order);
        i
    }

    fn input(&self) -> ForwardNmr3DInput {
        ForwardNmr3DInput {
            atoms: self.atoms.clone(),
            bonds: self.bonds.clone(),
            conformers: vec![frame(&self.xyz)],
        }
    }
}

fn frame(xyz: &[V3]) -> Conformer3DFrame {
    Conformer3DFrame {
        coordinates_angstrom: xyz.to_vec(),
        boltzmann_weight: None,
        rel_energy_kcal_mol: None,
    }
}

/// Regular planar ring in the xy plane centered on the origin.
fn planar_ring(elements: &[&str], orders: &[u8], radius: f64) -> Mol {
    let mut m = Mol::default();
    let n = elements.len();
    for (k, el) in elements.iter().enumerate() {
        let t = std::f64::consts::TAU * k as f64 / n as f64;
        m.atom(el, [radius * t.cos(), radius * t.sin(), 0.0]);
    }
    for (k, order) in orders.iter().enumerate() {
        m.bond(k, (k + 1) % n, *order);
    }
    m
}

fn benzene(kekule: bool) -> Mol {
    let orders = if kekule { [2, 1, 2, 1, 2, 1] } else { [4; 6] };
    let mut m = planar_ring(&["C"; 6], &orders, 1.39);
    for k in 0..6 {
        m.outward("H", k, (k + 1) % 6, (k + 5) % 6, CH, 1);
    }
    m
}

/// Benzene plus a remote methane whose first hydrogen sits exactly at `probe`.
fn benzene_with_probe(probe: V3) -> (Mol, usize) {
    let mut m = benzene(false);
    let away = if probe[2].abs() > 0.1 {
        [0.0, 0.0, 1.0]
    } else {
        unit(probe)
    };
    let c = m.atom("C", add(probe, mul(away, CH)));
    let h = m.atom("H", probe);
    m.bond(c, h, 1);
    let helper = [0.4, 0.9, -0.7]; // any point off the C-H axis
    for d in [60.0, 180.0, 300.0] {
        let xyz = place(helper, probe, m.xyz[c], CH, 109.47, d);
        let i = m.atom("H", xyz);
        m.bond(c, i, 1);
    }
    (m, h)
}

/// Ideal cyclohexane chair with one substituent on C0; `axial[k]` and `equatorial[k]` are the
/// atoms attached to ring carbon `k`.
struct Chair {
    mol: Mol,
    axial: [usize; 6],
    equatorial: [usize; 6],
}

fn chair(substituent: &str, substituent_axial: bool) -> Chair {
    let mut m = Mol::default();
    let up = |k: usize| if k.is_multiple_of(2) { 1.0 } else { -1.0 };
    for k in 0..6 {
        let t = std::f64::consts::FRAC_PI_3 * k as f64;
        m.atom("C", [1.4425 * t.cos(), 1.4425 * t.sin(), 0.255 * up(k)]);
    }
    for k in 0..6 {
        m.bond(k, (k + 1) % 6, 1);
    }
    let (mut axial, mut equatorial) = ([0; 6], [0; 6]);
    for k in 0..6 {
        let t = std::f64::consts::FRAC_PI_3 * k as f64;
        let ax = [0.0, 0.0, up(k)];
        let eq = [0.9428 * t.cos(), 0.9428 * t.sin(), -up(k) / 3.0];
        for (is_axial, dir) in [(true, ax), (false, eq)] {
            let (el, len) = if k == 0 && is_axial == substituent_axial {
                (
                    substituent,
                    if substituent == "H" {
                        CH
                    } else if substituent == "O" {
                        1.43
                    } else {
                        CC
                    },
                )
            } else {
                ("H", CH)
            };
            let i = m.atom(el, add(m.xyz[k], mul(dir, len)));
            m.bond(k, i, 1);
            if is_axial {
                axial[k] = i
            } else {
                equatorial[k] = i
            }
        }
    }
    let s = if substituent_axial {
        axial[0]
    } else {
        equatorial[0]
    };
    if substituent == "C" {
        m.methyl_hydrogens(1, 0, s);
    } else if substituent == "O" {
        m.grow("H", 1, 0, s, 0.96, 108.0, 180.0);
    }
    Chair {
        mol: m,
        axial,
        equatorial,
    }
}

/// n-Butane backbone with the given C-C-C-C dihedral.
fn butane(dihedral: f64) -> Mol {
    let mut m = Mol::default();
    let c1 = m.atom("C", [0.0, 0.0, 0.0]);
    let c2 = m.atom("C", [CC, 0.0, 0.0]);
    m.bond(c1, c2, 1);
    let c3 = m.atom(
        "C",
        place([0.0, 1.0, 0.0], m.xyz[c1], m.xyz[c2], CC, 112.0, 180.0),
    );
    m.bond(c2, c3, 1);
    let c4 = m.grow("C", c1, c2, c3, CC, 112.0, dihedral);
    m.methyl_hydrogens(c3, c2, c1);
    m.methyl_hydrogens(c2, c3, c4);
    for d in [120.0, -120.0] {
        m.grow("H", c4, c3, c2, CH, 109.47, dihedral + d);
        m.grow("H", c1, c2, c3, CH, 109.47, dihedral + d);
    }
    m
}

/// 2-Butene with the given `C-C=C-C` dihedral, plus its two vinyl protons.
fn butene(dihedral: f64) -> (Mol, usize, usize) {
    let mut m = Mol::default();
    let c1 = m.atom("C", [0.0, 0.0, 0.0]);
    let c2 = m.atom("C", [1.5, 0.0, 0.0]);
    m.bond(c1, c2, 1);
    let c3 = m.atom(
        "C",
        place([0.0, 1.0, 0.0], m.xyz[c1], m.xyz[c2], 1.34, 124.0, 180.0),
    );
    m.bond(c2, c3, 2);
    let c4 = m.grow("C", c1, c2, c3, 1.5, 124.0, dihedral);
    let h2 = m.grow("H", c4, c3, c2, CH, 118.0, dihedral + 180.0);
    let h3 = m.grow("H", c1, c2, c3, CH, 118.0, dihedral + 180.0);
    m.methyl_hydrogens(c3, c2, c1);
    m.methyl_hydrogens(c2, c3, c4);
    (m, h2, h3)
}

// ---------------------------------------------------------------------------
// Query helpers
// ---------------------------------------------------------------------------

fn run(input: &ForwardNmr3DInput) -> ForwardNmr3DReport {
    predict_nmr_3d_conformer_ensemble(input, &ForwardNmr3DConfig::default()).expect("prediction")
}

fn shift(r: &ForwardNmr3DReport, atom: usize) -> &AtomShift3DPrediction {
    r.shifts
        .iter()
        .find(|s| s.atom_index == atom)
        .expect("shift")
}

fn coupling(
    r: &ForwardNmr3DReport,
    kind: CouplingKind3D,
    a: usize,
    b: usize,
) -> &Coupling3DPrediction {
    r.couplings
        .iter()
        .find(|c| {
            c.kind == kind && ((c.path[0], c.path[3]) == (a, b) || (c.path[0], c.path[3]) == (b, a))
        })
        .expect("coupling")
}

fn j_hh(r: &ForwardNmr3DReport, a: usize, b: usize) -> f64 {
    coupling(r, CouplingKind3D::HH, a, b).j_hz
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[track_caller]
fn assert_between(v: f64, low: f64, high: f64) {
    assert!((low..=high).contains(&v), "{v} is outside {low}..={high}");
}

#[track_caller]
fn assert_invalid(result: Result<ForwardNmr3DReport, NmrDspError>) {
    assert!(result.is_err(), "expected rejection");
}

// ---------------------------------------------------------------------------
// Ring current and bond anisotropy
// ---------------------------------------------------------------------------

#[test]
fn ring_current_shields_above_the_face_and_deshields_in_plane() {
    let (above, h_above) = benzene_with_probe([0.0, 0.0, 2.6]);
    let (beside, h_beside) = benzene_with_probe([3.2, 0.0, 0.0]);
    let (r_above, r_beside) = (run(&above.input()), run(&beside.input()));
    let up = &shift(&r_above, h_above);
    let down = &shift(&r_beside, h_beside);
    // CH4 is not a methyl group, so the probe keeps its own position.
    assert!(!up.rotor_averaged);
    assert_between(up.ring_current_delta_ppm, -2.5, -1.0);
    assert_between(down.ring_current_delta_ppm, 0.1, 1.0);
    // Closed form: -K (3 cos^2 - 1) / r^3 with K = 20 ppm A^3.
    assert!(close(
        up.ring_current_delta_ppm,
        -40.0 / 2.6f64.powi(3),
        1e-9
    ));
    assert!(close(
        down.ring_current_delta_ppm,
        20.0 / 3.2f64.powi(3),
        1e-9
    ));
    // Both faces are equivalent.
    let (below, h_below) = benzene_with_probe([0.0, 0.0, -2.6]);
    let mirrored = run(&below.input());
    assert!(close(
        shift(&mirrored, h_below).ring_current_delta_ppm,
        up.ring_current_delta_ppm,
        1e-9
    ));
}

#[test]
fn ring_current_changes_sign_at_the_magic_angle_and_is_capped_near_the_ring() {
    let magic = (1.0f64 / 3.0).sqrt().acos();
    let (m, h) = benzene_with_probe([4.0 * magic.sin(), 0.0, 4.0 * magic.cos()]);
    assert!(shift(&run(&m.input()), h).ring_current_delta_ppm.abs() < 1e-9);
    let limit = 40.0 / NEAR_FIELD_CAP_ANGSTROM.powi(3);
    for z in [0.0, 1e-12, 0.3, 1.0, 1.79] {
        let mut m = benzene(false);
        let h = m.atom("H", [0.0, 0.0, z]);
        let d = shift(&run(&m.input()), h).ring_current_delta_ppm;
        assert!(d.is_finite() && close(d, -limit, 1e-9), "z={z} gave {d}");
    }
}

#[test]
fn ring_protons_are_excluded_from_their_own_ring_and_kekule_input_is_equivalent() {
    let (a, b) = (run(&benzene(false).input()), run(&benzene(true).input()));
    assert_eq!(a, b);
    assert_eq!(a.aromatic_rings.len(), 1);
    for h in 6..12 {
        assert_eq!(shift(&a, h).ring_current_delta_ppm, 0.0);
        assert_between(shift(&a, h).predicted_ppm, 7.1, 7.5);
    }
    assert_between(j_hh(&a, 6, 7), 7.0, 8.5);
}

#[test]
fn fused_ring_current_reproduces_the_naphthalene_alpha_beta_split() {
    // Two regular hexagons sharing the C0-C5 edge.
    let mut m = Mol::default();
    let shift_x = 1.39 * 3f64.sqrt() / 2.0;
    let hexagon = |cx: f64| {
        (0..6).map(move |k| {
            let t = (30.0 + 60.0 * k as f64).to_radians();
            [cx + 1.39 * t.cos(), 1.39 * t.sin(), 0.0]
        })
    };
    let left: Vec<usize> = hexagon(-shift_x).map(|p| m.atom("C", p)).collect();
    let mut right = Vec::new();
    for (k, p) in hexagon(shift_x).enumerate() {
        right.push(match k {
            2 => left[0],
            3 => left[5],
            _ => m.atom("C", p),
        });
    }
    for k in 0..6 {
        m.bond(left[k], left[(k + 1) % 6], 4);
        if k != 2 {
            m.bond(right[k], right[(k + 1) % 6], 4);
        }
    }
    let alpha = m.outward("H", left[1], left[0], left[2], CH, 1);
    let beta = m.outward("H", left[2], left[1], left[3], CH, 1);
    for k in [3, 4] {
        m.outward("H", left[k], left[k - 1], left[(k + 1) % 6], CH, 1);
    }
    for k in [0, 1, 4, 5] {
        m.outward("H", right[k], right[(k + 5) % 6], right[(k + 1) % 6], CH, 1);
    }
    let r = run(&m.input());
    assert_eq!(r.aromatic_rings.len(), 2);
    // Literature: alpha 7.84, beta 7.48 ppm.
    assert!(close(shift(&r, alpha).predicted_ppm, 7.84, 0.15));
    assert!(close(shift(&r, beta).predicted_ppm, 7.48, 0.15));
}

#[test]
fn carbonyl_anisotropy_shields_above_the_plane_and_deshields_beside_it() {
    let formaldehyde_with = |probe: V3| {
        let mut m = Mol::default();
        let c = m.atom("C", [-0.61, 0.0, 0.0]);
        let o = m.atom("O", [0.61, 0.0, 0.0]);
        m.bond(c, o, 2);
        for y in [0.94, -0.94] {
            let h = m.atom("H", [-1.16, y, 0.0]);
            m.bond(c, h, 1);
        }
        let h = m.atom("H", probe);
        (run(&m.input()), h)
    };
    let (above, h) = formaldehyde_with([0.0, 0.0, 3.0]);
    assert_between(shift(&above, h).anisotropy_delta_ppm, -1.0, -0.2);
    let (beside, h) = formaldehyde_with([0.0, 3.0, 0.0]);
    assert_between(shift(&beside, h).anisotropy_delta_ppm, 0.05, 0.6);
    // The aldehyde protons already carry this effect in their baseline.
    assert_eq!(shift(&above, 2).anisotropy_delta_ppm, 0.0);
}

// ---------------------------------------------------------------------------
// Gamma-gauche and Karplus couplings
// ---------------------------------------------------------------------------

#[test]
fn axial_methyl_carbon_is_upfield_of_equatorial_methyl() {
    let (ax, eq) = (chair("C", true), chair("C", false));
    let (r_ax, r_eq) = (run(&ax.mol.input()), run(&eq.mol.input()));
    let (me_ax, me_eq) = (shift(&r_ax, ax.axial[0]), shift(&r_eq, eq.equatorial[0]));
    assert_between(me_eq.predicted_ppm - me_ax.predicted_ppm, 3.0, 6.0);
    assert_between(me_ax.gamma_gauche_delta_ppm, -5.5, -3.5);
    assert_eq!(me_eq.gamma_gauche_delta_ppm, 0.0);
    // Literature conformer values are roughly 18 and 23 ppm.
    assert_between(me_ax.predicted_ppm, 15.0, 20.5);
    assert_between(me_eq.predicted_ppm, 20.5, 25.5);
    // The syn-axial ring carbons C2 and C4 are compressed too; the ring itself is not.
    for k in [2, 4] {
        assert_between(shift(&r_ax, k).gamma_gauche_delta_ppm, -5.5, -3.5);
        assert_eq!(shift(&r_eq, k).gamma_gauche_delta_ppm, 0.0);
    }
    assert_eq!(shift(&r_ax, 3).gamma_gauche_delta_ppm, 0.0);
}

#[test]
fn chair_couplings_separate_axial_axial_from_gauche_pairs() {
    let c = chair("C", false);
    let r = run(&c.mol.input());
    let (ax, eq) = (c.axial, c.equatorial);
    let jaa = [
        j_hh(&r, ax[0], ax[1]),
        j_hh(&r, ax[1], ax[2]),
        j_hh(&r, ax[2], ax[3]),
    ];
    let jae = [
        j_hh(&r, ax[0], eq[1]),
        j_hh(&r, ax[1], eq[2]),
        j_hh(&r, ax[2], eq[3]),
    ];
    let jee = [j_hh(&r, eq[1], eq[2]), j_hh(&r, eq[2], eq[3])];
    // Cyclohexane itself is close to 13 Hz; carbon and oxygen substituents lower it.
    for j in jaa {
        assert_between(j, 11.0, 13.5);
    }
    for j in jae.into_iter().chain(jee) {
        assert_between(j, 2.5, 4.5);
    }
    let dihedral = coupling(&r, CouplingKind3D::HH, ax[1], ax[2]).per_conformer[0].dihedral_deg;
    assert!(close(dihedral.abs(), 180.0, 1.0));
}

#[test]
fn electronegative_substituents_lower_vicinal_couplings_by_orientation() {
    let (oh_eq, oh_ax) = (chair("O", false), chair("O", true));
    let (r_eq, r_ax) = (run(&oh_eq.mol.input()), run(&oh_ax.mol.input()));
    let jaa = j_hh(&r_eq, oh_eq.axial[0], oh_eq.axial[1]);
    let methyl = chair("C", false);
    let reference = run(&methyl.mol.input());
    assert_between(jaa, 10.0, 12.0);
    assert!(jaa < j_hh(&reference, methyl.axial[0], methyl.axial[1]) - 0.5);
    // Same H-C-C-H dihedral magnitude, but the axial OH is anti to the axial neighbor proton.
    let gauche_oh = j_hh(&r_eq, oh_eq.axial[0], oh_eq.equatorial[1]);
    let anti_oh = j_hh(&r_ax, oh_ax.equatorial[0], oh_ax.axial[1]);
    assert!(
        anti_oh < gauche_oh - 1.0,
        "anti {anti_oh} gauche {gauche_oh}"
    );
}

#[test]
fn predictions_are_invariant_to_rotation_translation_and_reflection() {
    let c = chair("O", true);
    let input = c.mol.input();
    let reference = run(&input);
    let (s, k) = 0.7f64.sin_cos();
    for mirror in [1.0, -1.0] {
        let mut moved = input.clone();
        for p in &mut moved.conformers[0].coordinates_angstrom {
            let q = [mirror * p[0], p[1], p[2]];
            *p = [
                k * q[0] - s * q[1] + 5.0,
                s * q[0] + k * q[1] - 3.0,
                q[2] + 40.0,
            ];
        }
        let r = run(&moved);
        for (a, b) in reference.shifts.iter().zip(&r.shifts) {
            assert!(close(a.predicted_ppm, b.predicted_ppm, 1e-9));
        }
        for (a, b) in reference.couplings.iter().zip(&r.couplings) {
            assert!(close(a.j_hz, b.j_hz, 1e-9), "{:?}", a.path);
        }
    }
}

#[test]
fn reported_dihedrals_follow_the_iupac_sign() {
    for expected in [60.0f64, -60.0, 150.0] {
        let (s, c) = expected.to_radians().sin_cos();
        let mut m = Mol::default();
        // Looking along +z (C to O), rotating from +x toward +y is clockwise, hence positive.
        let carbon = m.atom("C", [0.0, 0.0, 0.0]);
        let oxygen = m.atom("O", [0.0, 0.0, 1.43]);
        let hc = m.atom("H", [1.0, 0.0, -0.4]);
        let ho = m.atom("H", [0.9 * c, 0.9 * s, 1.75]);
        m.bond(carbon, oxygen, 1);
        m.bond(carbon, hc, 1);
        m.bond(oxygen, ho, 1);
        let r = run(&m.input());
        let j = coupling(&r, CouplingKind3D::HH, hc, ho);
        assert!(close(j.per_conformer[0].dihedral_deg, expected, 1e-9));
    }
}

/// Moves atom `i` to position `to[i]` and also reverses every bond.
fn permuted(input: &ForwardNmr3DInput, to: &[usize]) -> ForwardNmr3DInput {
    let mut out = input.clone();
    for (i, &t) in to.iter().enumerate() {
        out.atoms[t] = input.atoms[i].clone();
        for (new, old) in out.conformers.iter_mut().zip(&input.conformers) {
            new.coordinates_angstrom[t] = old.coordinates_angstrom[i];
        }
    }
    for b in &mut out.bonds {
        (b.begin_idx, b.end_idx) = (to[b.end_idx], to[b.begin_idx]);
    }
    out.bonds.reverse();
    out
}

/// Environment label. The increment engine names only the first substituent of an aliphatic
/// group, so that part of the text may follow the atom order.
fn label_of(s: &AtomShift3DPrediction) -> &str {
    match s.environment.split_once(" (") {
        Some((group, _)) if group.starts_with("Aliphatic") => group,
        _ => &s.environment,
    }
}

/// The reversed order of `n` atoms, followed by seven pseudo-random orders.
fn atom_orders(n: usize) -> Vec<Vec<usize>> {
    let mut state = 1u64;
    let mut out = vec![(0..n).rev().collect::<Vec<usize>>()];
    for _ in 0..7 {
        let mut to: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            to.swap(i, (state >> 33) as usize % (i + 1));
        }
        out.push(to);
    }
    out
}

/// Compares complete reports for several atom orders.
#[track_caller]
fn assert_order_invariant(input: &ForwardNmr3DInput, label: &str) {
    let reference = run(input);
    for (round, to) in atom_orders(input.atoms.len()).into_iter().enumerate() {
        let r = run(&permuted(input, &to));
        assert_eq!(reference.shifts.len(), r.shifts.len());
        for s in &reference.shifts {
            let t = shift(&r, to[s.atom_index]);
            assert_eq!(
                (s.atom_id, &s.hose_code, label_of(s), s.exchangeable),
                (t.atom_id, &t.hose_code, label_of(t), t.exchangeable),
                "{label} round {round}"
            );
            for (what, a, b) in [
                ("base", s.base_hose_ppm, t.base_hose_ppm),
                ("ring", s.ring_current_delta_ppm, t.ring_current_delta_ppm),
                ("anisotropy", s.anisotropy_delta_ppm, t.anisotropy_delta_ppm),
                ("gamma", s.gamma_gauche_delta_ppm, t.gamma_gauche_delta_ppm),
                ("total", s.predicted_ppm, t.predicted_ppm),
                ("uncertainty", s.uncertainty_ppm, t.uncertainty_ppm),
            ] {
                assert!(
                    close(a, b, 1e-9),
                    "{label} round {round}: {what} of atom {} is {a} or {b}",
                    s.atom_index
                );
            }
        }
        assert_eq!(reference.couplings.len(), r.couplings.len(), "{label}");
        for c in &reference.couplings {
            let t = coupling(&r, c.kind, to[c.path[0]], to[c.path[3]]);
            assert!(close(c.j_hz, t.j_hz, 1e-9), "{label}: {:?}", c.path);
            assert_eq!(c.pathway, t.pathway, "{label}");
        }
        let ring_sets = |report: &ForwardNmr3DReport, map: &dyn Fn(usize) -> usize| {
            let mut sets: Vec<Vec<usize>> = report
                .aromatic_rings
                .iter()
                .map(|ring| {
                    let mut atoms: Vec<usize> = ring.atom_indices.iter().map(|&i| map(i)).collect();
                    atoms.sort_unstable();
                    atoms
                })
                .collect();
            sets.sort();
            sets
        };
        assert_eq!(
            ring_sets(&reference, &|i| to[i]),
            ring_sets(&r, &|i| i),
            "{label}"
        );
    }
}

#[test]
fn atom_order_does_not_change_the_result() {
    assert_order_invariant(&chair("O", true).mol.input(), "axial cyclohexanol");
    assert_order_invariant(&benzaldehyde(25.0).0.input(), "twisted benzaldehyde");
    assert_order_invariant(&dipeptide("C").0.input(), "alanine dipeptide");
    assert_order_invariant(&cyclobutane().input(), "cyclobutane");
    for hypervalent in [false, true] {
        assert_order_invariant(&pyridine_oxide(hypervalent).input(), "pyridine N-oxide");
    }
}

#[test]
fn alkene_couplings_distinguish_trans_from_cis() {
    let (trans, a, b) = butene(180.0);
    assert_between(j_hh(&run(&trans.input()), a, b), 15.0, 17.0);
    let (cis, a, b) = butene(0.0);
    assert_between(j_hh(&run(&cis.input()), a, b), 8.0, 11.0);
}

#[test]
fn carbon_proton_couplings_follow_the_dihedral_and_methyls_are_rotor_averaged() {
    let r = run(&butane(180.0).input());
    let ch: Vec<&Coupling3DPrediction> = r
        .couplings
        .iter()
        .filter(|c| c.kind == CouplingKind3D::CH)
        .collect();
    assert!(!ch.is_empty());
    for c in &ch {
        let phi = c.per_conformer[0].dihedral_deg.abs();
        if !c.rotor_averaged && close(phi, 180.0, 5.0) {
            assert_between(c.j_hz, 8.0, 10.0);
        } else if !c.rotor_averaged && close(phi, 60.0, 5.0) {
            assert_between(c.j_hz, 1.0, 3.5);
        }
    }
    // Freely rotating CH3-CH2: every pair reports the same averaged 7 Hz coupling.
    let methyl: Vec<f64> = r
        .couplings
        .iter()
        .filter(|c| c.kind == CouplingKind3D::HH && c.rotor_averaged)
        .map(|c| c.j_hz)
        .collect();
    assert_eq!(methyl.len(), 12);
    for j in &methyl {
        assert_between(*j, 6.0, 8.0);
        assert!(close(*j, methyl[0], 0.1));
    }
}

// ---------------------------------------------------------------------------
// Ensemble averaging
// ---------------------------------------------------------------------------

#[test]
fn boltzmann_blend_is_the_exact_weighted_average_of_single_conformers() {
    let (anti, gauche) = (butane(180.0), butane(62.0));
    let (ra, rg) = (run(&anti.input()), run(&gauche.input()));
    let mut blend = anti.input();
    blend.conformers = vec![frame(&anti.xyz), frame(&gauche.xyz)];
    blend.conformers[0].boltzmann_weight = Some(70.0);
    blend.conformers[1].boltzmann_weight = Some(30.0);
    let r = run(&blend);
    assert!(close(r.conformer_weights[0], 0.7, 1e-15) && close(r.conformer_weights[1], 0.3, 1e-15));
    for ((m, a), g) in r.shifts.iter().zip(&ra.shifts).zip(&rg.shifts) {
        let mean = 0.7 * a.predicted_ppm + 0.3 * g.predicted_ppm;
        assert!(close(m.predicted_ppm, mean, 1e-12));
        let std = (0.7f64 * 0.3).sqrt() * (a.predicted_ppm - g.predicted_ppm).abs();
        assert!(close(m.conformer_std_ppm, std, 1e-12));
        let parts = m.base_hose_ppm
            + m.ring_current_delta_ppm
            + m.anisotropy_delta_ppm
            + m.gamma_gauche_delta_ppm;
        assert!(close(m.predicted_ppm, parts, 1e-12));
        assert_eq!(m.per_conformer.len(), 2);
        assert!(close(
            m.per_conformer[1].predicted_ppm,
            g.predicted_ppm,
            1e-12
        ));
    }
    for ((m, a), g) in r.couplings.iter().zip(&ra.couplings).zip(&rg.couplings) {
        assert_eq!((m.path, m.path), (a.path, g.path));
        assert!(close(m.j_hz, 0.7 * a.j_hz + 0.3 * g.j_hz, 1e-12));
    }
    // The blend is not trivial: terminal carbons and CH2-CH2 couplings differ by conformer.
    assert!(shift(&r, 0).conformer_std_ppm > 1.0);
    assert!(r.couplings.iter().any(|c| c.conformer_std_hz > 2.0));
}

#[test]
fn energies_become_populations_without_overflow() {
    let m = butane(180.0);
    let weights = |energies: &[f64], t: f64| {
        let mut input = m.input();
        input.conformers = energies
            .iter()
            .map(|e| Conformer3DFrame {
                rel_energy_kcal_mol: Some(*e),
                ..frame(&m.xyz)
            })
            .collect();
        let config = ForwardNmr3DConfig {
            temperature_k: t,
            ..Default::default()
        };
        predict_nmr_3d_conformer_ensemble(&input, &config)
            .expect("prediction")
            .conformer_weights
    };
    // RT ln(7/3) at 298.15 K gives a 70/30 population.
    let gap = 0.001_987_204_258_640_831_6 * 298.15 * (7.0f64 / 3.0).ln();
    let w = weights(&[0.0, gap], 298.15);
    assert!(close(w[0], 0.7, 1e-12) && close(w[1], 0.3, 1e-12));
    // Absolute force-field or electronic energies only matter through their differences.
    let shifted = weights(&[-250_000.0, -250_000.0 + gap], 298.15);
    assert!(close(shifted[0], 0.7, 1e-6));
    assert_eq!(weights(&[-1e308, 1e308], 298.15), vec![1.0, 0.0]);
    assert!(weights(&[0.0, gap], 600.0)[1] > 0.3);

    let mut tiny = m.input();
    tiny.conformers = [7e-300, 3e-300]
        .map(|w| Conformer3DFrame {
            boltzmann_weight: Some(w),
            ..frame(&m.xyz)
        })
        .to_vec();
    assert!(close(run(&tiny).conformer_weights[0], 0.7, 1e-12));
}

// ---------------------------------------------------------------------------
// Heteronuclei and biomolecular motifs
// ---------------------------------------------------------------------------

fn star(center: &str, charge: i8, arms: &[(&str, u8, i8)]) -> ForwardNmr3DInput {
    let mut m = Mol::default();
    let c = m.atom(center, [0.0; 3]);
    m.atoms[c].formal_charge = charge;
    for (k, (el, order, q)) in arms.iter().enumerate() {
        let t = std::f64::consts::TAU * k as f64 / arms.len() as f64;
        let i = m.atom(
            el,
            [
                1.5 * t.cos(),
                1.5 * t.sin(),
                if k % 2 == 0 { 0.4 } else { -0.4 },
            ],
        );
        m.atoms[i].formal_charge = *q;
        m.bond(c, i, *order);
    }
    m.input()
}

#[test]
fn heteronuclear_baselines_land_in_their_characteristic_windows() {
    let mut fluorobenzene = planar_ring(&["C"; 6], &[4; 6], 1.39);
    let f = fluorobenzene.outward("F", 0, 1, 5, 1.35, 1);
    let r = run(&fluorobenzene.input());
    assert_eq!(shift(&r, f).nucleus, Nucleus3D::F19);
    assert_between(shift(&r, f).predicted_ppm, -116.0, -110.0);

    let mut hexafluoro = planar_ring(&["C"; 6], &[4; 6], 1.39);
    for k in 0..6 {
        hexafluoro.outward("F", k, (k + 1) % 6, (k + 5) % 6, 1.35, 1);
    }
    assert_between(
        shift(&run(&hexafluoro.input()), 6).predicted_ppm,
        -168.0,
        -160.0,
    );

    let fluoroform = star(
        "C",
        0,
        &[("F", 1, 0), ("F", 1, 0), ("F", 1, 0), ("Cl", 1, 0)],
    );
    assert_between(shift(&run(&fluoroform), 1).predicted_ppm, -85.0, -55.0);

    let phosphate = star(
        "P",
        0,
        &[("O", 2, 0), ("O", 1, -1), ("O", 1, -1), ("O", 1, -1)],
    );
    assert_between(shift(&run(&phosphate), 0).predicted_ppm, -5.0, 8.0);
    let hexafluorophosphate = star("P", -1, &[("F", 1, 0); 6]);
    assert_between(
        shift(&run(&hexafluorophosphate), 0).predicted_ppm,
        -150.0,
        -140.0,
    );
    let mut phosphine = star("P", 0, &[("C", 1, 0); 3]);
    phosphine.conformers[0].coordinates_angstrom[0][2] = 1.0;
    assert_between(shift(&run(&phosphine), 0).predicted_ppm, -70.0, -55.0);

    let pyridine = planar_ring(&["N", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1], 1.38);
    assert_between(
        shift(&run(&pyridine.input()), 0).predicted_ppm,
        300.0,
        325.0,
    );
    let nitro = star("N", 1, &[("C", 1, 0), ("O", 2, 0), ("O", 1, -1)]);
    assert_between(shift(&run(&nitro), 0).predicted_ppm, 365.0, 385.0);
    let ammonium = star("N", 1, &[("H", 1, 0); 4]);
    assert_between(shift(&run(&ammonium), 0).predicted_ppm, 10.0, 35.0);
}

/// Planar 6-ring `N1 C2 N3 C4 C5 C6` with exocyclic groups.
fn pyrimidine(four: &str, five_methyl: bool) -> Mol {
    let cytosine = four == "N";
    let orders = if cytosine {
        [1, 1, 2, 1, 2, 1]
    } else {
        [1, 1, 1, 1, 2, 1]
    };
    let mut m = planar_ring(&["N", "C", "N", "C", "C", "C"], &orders, 1.38);
    m.outward("H", 0, 1, 5, 1.01, 1); // 6
    m.outward("O", 1, 0, 2, 1.22, 2); // 7
    let x4 = m.outward(four, 3, 2, 4, 1.3, if cytosine { 1 } else { 2 }); // 8
    m.outward("H", 5, 4, 0, CH, 1); // 9
    if cytosine {
        m.grow("H", 2, 3, x4, 1.01, 120.0, 0.0);
        m.grow("H", 2, 3, x4, 1.01, 120.0, 180.0);
    } else {
        m.outward("H", 2, 1, 3, 1.01, 1);
    }
    let x5 = m.outward(
        if five_methyl { "C" } else { "H" },
        4,
        3,
        5,
        if five_methyl { 1.5 } else { CH },
        1,
    );
    if five_methyl {
        m.methyl_hydrogens(3, 4, x5);
    }
    m
}

#[test]
fn pyrimidine_nucleobases_are_recognized() {
    let expect = |m: &Mol, label: &str, c4: f64, c5: f64, c6: f64| {
        let r = run(&m.input());
        for (atom, ppm) in [(3, c4), (4, c5), (5, c6)] {
            let s = shift(&r, atom);
            assert!(s.environment.starts_with(label), "{}", s.environment);
            assert!(
                close(s.predicted_ppm, ppm, 3.0),
                "{label} C{} {}",
                atom + 1,
                s.predicted_ppm
            );
        }
        r
    };
    let uracil = expect(&pyrimidine("O", false), "Uracil", 164.0, 102.0, 142.0);
    let cytosine = expect(&pyrimidine("N", false), "Cytosine", 166.0, 96.0, 142.0);
    let thymine = expect(&pyrimidine("O", true), "Thymine", 164.5, 110.0, 137.0);
    assert_between(shift(&uracil, 9).predicted_ppm, 7.4, 8.0);
    // Imino-type N3 of cytosine resonates far downfield of the protonated N3 of uracil.
    assert!(shift(&cytosine, 2).predicted_ppm > shift(&uracil, 2).predicted_ppm + 25.0);
    let methyl = thymine
        .shifts
        .iter()
        .find(|s| s.environment == "Pyrimidine 5-CH3")
        .expect("5-CH3");
    assert!(methyl.nucleus == Nucleus3D::H1 && close(methyl.predicted_ppm, 1.9, 0.4));
}

/// 9H-purine: 6-ring `C4 C5 C6 N1 C2 N3` plus `N7 C8 N9`.
fn purine(guanine: bool) -> Mol {
    let mut m = Mol::default();
    for k in 0..6 {
        let t = (60.0 * k as f64 - 30.0).to_radians();
        m.atom(
            ["C", "C", "C", "N", "C", "N"][k],
            [1.38 * t.cos(), 1.38 * t.sin(), 0.0],
        );
    }
    let (n7, c8, n9) = (
        m.atom("N", [2.5, 1.1, 0.0]),
        m.atom("C", [3.3, 0.0, 0.0]),
        m.atom("N", [2.5, -1.1, 0.0]),
    );
    // Kekule structure of each tautomer.
    let six = if guanine {
        [2, 1, 1, 1, 2, 1]
    } else {
        [2, 1, 2, 1, 2, 1]
    };
    for (k, order) in six.into_iter().enumerate() {
        m.bond(k, (k + 1) % 6, order);
    }
    m.bond(1, n7, 1);
    m.bond(n7, c8, 2);
    m.bond(c8, n9, 1);
    m.bond(n9, 0, 1);
    m.outward("H", c8, n7, n9, CH, 1); // 9
    m.outward("H", n9, 0, c8, 1.01, 1); // 10
    let x6 = m.outward(
        if guanine { "O" } else { "N" },
        2,
        1,
        3,
        1.3,
        if guanine { 2 } else { 1 },
    ); // 11
    let amino = if guanine {
        m.outward("H", 3, 2, 4, 1.01, 1);
        m.outward("N", 4, 3, 5, 1.34, 1)
    } else {
        m.outward("H", 4, 3, 5, CH, 1);
        x6
    };
    let anchor = if guanine { (3, 4) } else { (1, 2) };
    m.grow("H", anchor.0, anchor.1, amino, 1.01, 120.0, 0.0);
    m.grow("H", anchor.0, anchor.1, amino, 1.01, 120.0, 180.0);
    m
}

#[test]
fn purine_nucleobases_are_recognized() {
    let (a, g) = (run(&purine(false).input()), run(&purine(true).input()));
    assert_eq!((a.aromatic_rings.len(), g.aromatic_rings.len()), (2, 2));
    assert_eq!(shift(&a, 7).environment, "Adenine C8");
    assert_eq!(shift(&g, 7).environment, "Guanine C8");
    assert!(close(shift(&a, 2).predicted_ppm, 156.0, 3.0));
    assert!(close(shift(&g, 1).predicted_ppm, 117.0, 3.0));
    for r in [&a, &g] {
        assert_between(shift(r, 9).predicted_ppm, 7.6, 8.6);
        // N7 is pyridine-like, N9 carries the substituent.
        assert!(shift(r, 6).predicted_ppm > shift(r, 8).predicted_ppm + 40.0);
    }
}

/// N-acetyl amino acid N-methylamide; `side` is `H` (Gly) or `C` (Ala).
fn dipeptide(side: &str) -> (Mol, usize, usize) {
    dipeptide_with_phi(side, -140.0)
}

/// Same with an explicit backbone angle `phi` (degrees).
fn dipeptide_with_phi(side: &str, phi: f64) -> (Mol, usize, usize) {
    let mut m = Mol::default();
    let me = m.atom("C", [0.0, 0.0, 0.0]);
    let co = m.atom("C", [1.51, 0.0, 0.0]);
    m.bond(me, co, 1);
    let n = m.atom(
        "N",
        place([0.0, 1.0, 0.0], m.xyz[me], m.xyz[co], 1.33, 116.0, 180.0),
    );
    m.bond(co, n, 1);
    let o = m.atom(
        "O",
        place(m.xyz[n], m.xyz[me], m.xyz[co], 1.23, 121.0, 180.0),
    );
    m.bond(co, o, 2);
    let ca = m.grow("C", me, co, n, 1.46, 122.0, 180.0);
    m.grow("H", me, co, n, 1.01, 119.0, 0.0);
    let c2 = m.grow("C", co, n, ca, 1.53, 111.0, phi);
    let ha = m.grow("H", co, n, ca, CH, 109.0, phi + 120.0);
    let cb = m.grow(
        side,
        co,
        n,
        ca,
        if side == "C" { 1.53 } else { CH },
        110.0,
        phi + 240.0,
    );
    m.grow("O", n, ca, c2, 1.23, 121.0, -40.0);
    m.bonds.last_mut().expect("bond").order = 2;
    let n2 = m.grow("N", n, ca, c2, 1.33, 116.0, 140.0);
    let cm = m.grow("C", ca, c2, n2, 1.46, 122.0, 180.0);
    m.grow("H", ca, c2, n2, 1.01, 119.0, 0.0);
    m.methyl_hydrogens(c2, n2, cm);
    m.methyl_hydrogens(n, co, me);
    if side == "C" {
        m.methyl_hydrogens(n, ca, cb);
    }
    (m, ca, ha)
}

#[test]
fn peptide_backbone_motifs_are_recognized() {
    let (gly, ca, ha) = dipeptide("H");
    let r = run(&gly.input());
    assert!(shift(&r, ca).environment.contains("Gly"));
    assert!(close(shift(&r, ca).predicted_ppm, 45.0, 2.0));
    assert!(close(shift(&r, ha).predicted_ppm, 3.96, 0.4));
    assert_between(shift(&r, 2).predicted_ppm, 104.0, 114.0);

    let (ala, ca, ha) = dipeptide("C");
    let r = run(&ala.input());
    assert!(shift(&r, ca).environment.contains("Ala"));
    assert!(close(shift(&r, ca).predicted_ppm, 52.5, 2.0));
    assert!(close(shift(&r, ha).predicted_ppm, 4.32, 0.4));
    // 3J(HN,HA) uses the peptide parameterization and is flagged as exchangeable.
    let j = r
        .couplings
        .iter()
        .find(|c| c.kind == CouplingKind3D::HH && c.path.contains(&ha) && c.path.contains(&2))
        .expect("HN-HA coupling");
    assert!(j.exchangeable && j.pathway.contains("amide"));
    assert_between(j.j_hz, 0.5, 10.5);
}

#[test]
fn solvent_moves_exchangeable_protons_only() {
    let c = chair("O", false);
    let input = c.mol.input();
    let hydroxyl = input.atoms.len() - 1;
    let predict = |solvent| {
        let config = ForwardNmr3DConfig {
            solvent,
            ..Default::default()
        };
        predict_nmr_3d_conformer_ensemble(&input, &config).expect("prediction")
    };
    let (chloroform, dmso, water) = (
        predict(Solvent::CdCl3),
        predict(Solvent::DmsoD6),
        predict(Solvent::D2O),
    );
    assert!(shift(&dmso, hydroxyl).exchangeable);
    assert!(
        shift(&dmso, hydroxyl).predicted_ppm > shift(&chloroform, hydroxyl).predicted_ppm + 1.5
    );
    assert_eq!(
        shift(&dmso, 0).predicted_ppm,
        shift(&chloroform, 0).predicted_ppm
    );
    assert!(chloroform.warnings.is_empty());
    assert!(water.warnings.iter().any(|w| w.contains("exchangeable")));
}

// ---------------------------------------------------------------------------
// Aromatic ring perception
// ---------------------------------------------------------------------------

/// Two regular planar rings sharing the edge between atoms 0 and 1. The first ring is
/// `0..n1`; the second runs `1, n1, n1 + 1, .., 0`. `orders` lists the first ring's bonds
/// `0-1, 1-2, .., 0` and then the second ring's bonds `1-n1, .., 0`. Every carbon with two
/// ring neighbors, and every atom in `extra_h`, receives one in-plane hydrogen.
fn fused(n1: usize, elements: &[&str], orders: &[u8], extra_h: &[usize]) -> Mol {
    let (n, half) = (elements.len(), 0.7);
    let n2 = n - n1 + 2;
    let mut m = Mol::default();
    let vertex = |size: usize, side: f64, angle: f64| {
        let t = std::f64::consts::PI / size as f64;
        [
            side * half / t.tan() + half / t.sin() * angle.cos(),
            half / t.sin() * angle.sin(),
            0.0,
        ]
    };
    use std::f64::consts::{PI, TAU};
    for (k, el) in elements.iter().enumerate() {
        m.atom(
            el,
            if k < n1 {
                vertex(n1, -1.0, PI / n1 as f64 - TAU * k as f64 / n1 as f64)
            } else {
                let step = (k - n1 + 1) as f64;
                vertex(n2, 1.0, PI + PI / n2 as f64 + TAU * step / n2 as f64)
            },
        );
    }
    let first = (0..n1).map(|k| (k, (k + 1) % n1));
    let second = (0..n2 - 1).map(|k| {
        (
            if k == 0 { 1 } else { n1 + k - 1 },
            if k == n2 - 2 { 0 } else { n1 + k },
        )
    });
    let edges: Vec<(usize, usize)> = first.chain(second).collect();
    assert_eq!(edges.len(), orders.len());
    for (&(a, b), &order) in edges.iter().zip(orders) {
        m.bond(a, b, order);
    }
    for (i, &element) in elements.iter().enumerate() {
        let near: Vec<usize> = edges
            .iter()
            .filter(|e| e.0 == i || e.1 == i)
            .map(|e| e.0 + e.1 - i)
            .collect();
        if near.len() == 2 && (element == "C" || extra_h.contains(&i)) {
            m.outward(
                "H",
                i,
                near[0],
                near[1],
                if element == "C" { CH } else { 1.01 },
                1,
            );
        }
    }
    m
}

/// Same molecule with every bond between the first `ring_atoms` atoms marked aromatic.
fn delocalized(mol: &Mol, ring_atoms: usize) -> ForwardNmr3DInput {
    let mut input = mol.input();
    for b in &mut input.bonds {
        if b.begin_idx < ring_atoms && b.end_idx < ring_atoms {
            b.order = 4;
        }
    }
    input
}

/// Indolizine-type bicycle (bridgehead N at 0); `x` is the atom next to the bridgehead carbon.
fn indolizine(x: &str) -> Mol {
    fused(
        6,
        &["N", "C", "C", "C", "C", "C", x, "C", "C"],
        &[1, 1, 2, 1, 2, 1, 2, 1, 2, 1],
        &[],
    )
}

#[test]
fn kekule_and_aromatic_bond_orders_give_identical_reports() {
    let shared_double = [2, 1, 2, 1, 2, 1, 1, 2, 1, 2, 1];
    let shared_single = [1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1];
    let indole = ["C", "C", "C", "C", "C", "C", "C", "C", "N"];
    let cases = [
        ("naphthalene", fused(6, &["C"; 10], &shared_double, &[]), 10),
        ("naphthalene", fused(6, &["C"; 10], &shared_single, &[]), 10),
        (
            "indole",
            fused(6, &indole, &[2, 1, 2, 1, 2, 1, 1, 2, 1, 1], &[8]),
            9,
        ),
        (
            "indole",
            fused(6, &indole, &[1, 2, 1, 2, 1, 2, 1, 2, 1, 1], &[8]),
            9,
        ),
        ("adenine", purine(false), 9),
        ("indolizine", indolizine("C"), 9),
        ("imidazo[1,2-a]pyridine", indolizine("N"), 9),
        (
            "imidazo[2,1-b]thiazole",
            fused(
                5,
                &["N", "C", "N", "C", "C", "S", "C", "C"],
                &[1, 2, 1, 2, 1, 1, 1, 2, 1],
                &[],
            ),
            8,
        ),
    ];
    for (name, mol, ring_atoms) in &cases {
        let kekule = run(&mol.input());
        assert_eq!(kekule.aromatic_rings.len(), 2, "{name}");
        assert_eq!(kekule, run(&delocalized(mol, *ring_atoms)), "{name}");
        // The increment engine describes a carbon shared by two five-membered rings by the
        // first one it finds, so only the ring perception is compared for that bicycle.
        if name.contains("thiazole") {
            for to in atom_orders(mol.atoms.len()) {
                let r = run(&permuted(&mol.input(), &to));
                assert_eq!(r.aromatic_rings.len(), 2, "{name}");
            }
        } else {
            assert_order_invariant(&mol.input(), name);
        }
    }
    // Guanine keeps its exocyclic C=O, so only the ring perception has to agree.
    let guanine = purine(true);
    assert_eq!(
        run(&guanine.input()).aromatic_rings,
        run(&delocalized(&guanine, 9)).aromatic_rings
    );
}

#[test]
fn both_kekule_forms_of_biphenylene_are_aromatic() {
    for crossing in [false, true] {
        let mut m = Mol::default();
        for (side, x) in [(1.0, -1.95), (-1.0, 1.95)] {
            for k in 0..6 {
                let t = (30.0 - 60.0 * k as f64).to_radians();
                m.atom("C", [x + side * 1.39 * t.cos(), 1.39 * t.sin(), 0.0]);
            }
        }
        let orders = if crossing {
            [1, 1, 2, 1, 2, 1]
        } else {
            [2, 1, 2, 1, 2, 1]
        };
        for ring in [0, 6] {
            for (k, order) in orders.iter().enumerate() {
                m.bond(ring + k, ring + (k + 1) % 6, *order);
            }
            for k in 2..6 {
                m.outward("H", ring + k, ring + k - 1, ring + (k + 1) % 6, CH, 1);
            }
        }
        for k in [0, 1] {
            m.bond(k, 6 + k, if crossing { 2 } else { 1 });
        }
        let r = run(&m.input());
        assert_eq!(r.aromatic_rings.len(), 2, "{crossing}");
        // Crossing-Kekule C=C bridge bonds connecting two aromatic carbons must not emit
        // spurious non-aromatic alkene anisotropy.
        for s in &r.shifts {
            assert_eq!(
                s.anisotropy_delta_ppm, 0.0,
                "crossing={crossing} atom={} got spurious anisotropy {}",
                s.atom_index, s.anisotropy_delta_ppm
            );
        }
    }
}

/// Pyridine N-oxide as `N+-O-` or as pentavalent `N=O`. The oxygen precedes the ring atoms.
fn pyridine_oxide(hypervalent: bool) -> Mol {
    let ring = planar_ring(&["N", "C", "C", "C", "C", "C"], &[2, 1, 2, 1, 2, 1], 1.38);
    let mut m = Mol::default();
    let o = m.atom("O", [1.38 + 1.3, 0.0, 0.0]);
    for (a, p) in ring.atoms.iter().zip(&ring.xyz) {
        m.atom(&a.element, *p);
    }
    for b in &ring.bonds {
        m.bond(b.begin_idx + 1, b.end_idx + 1, b.order);
    }
    m.bond(o, 1, if hypervalent { 2 } else { 1 });
    if !hypervalent {
        m.atoms[o].formal_charge = -1;
        m.atoms[1].formal_charge = 1;
    }
    for k in 1..6 {
        m.outward("H", k + 1, k, (k + 1) % 6 + 1, CH, 1);
    }
    m
}

#[test]
fn endocyclic_double_bonds_take_precedence_over_exocyclic_ones() {
    for hypervalent in [false, true] {
        let r = run(&pyridine_oxide(hypervalent).input());
        assert_eq!(r.aromatic_rings.len(), 1, "hypervalent {hypervalent}");
        assert!(
            close(r.aromatic_rings[0].relative_intensity, 0.95, 1e-12),
            "hypervalent {hypervalent}: expected 0.95, got {}",
            r.aromatic_rings[0].relative_intensity
        );
        assert_eq!(shift(&r, 1).environment, "Azine N-oxide");
    }
}

#[test]
fn hypervalent_acyclic_nitrone_nitrogen_baseline_is_atom_order_invariant() {
    // H2C=N(=O)-CH3 drawn with pentavalent N=O and C=N double bonds.
    let mut m = Mol::default();
    let c_sp2 = m.atom("C", [-1.30, 0.0, 0.0]);
    let n = m.atom("N", [0.0, 0.0, 0.0]);
    let o = m.atom("O", [0.65, 1.12, 0.0]);
    let c_me = m.atom("C", [0.75, -1.25, 0.0]);
    m.bond(c_sp2, n, 2);
    m.bond(n, o, 2);
    m.bond(n, c_me, 1);
    let h1 = m.atom("H", [-1.85, 0.94, 0.0]);
    let h2 = m.atom("H", [-1.85, -0.94, 0.0]);
    m.bond(c_sp2, h1, 1);
    m.bond(c_sp2, h2, 1);
    m.methyl_hydrogens(c_sp2, n, c_me);

    let r = run(&m.input());
    assert_eq!(shift(&r, n).environment, "Nitroso");
    assert_order_invariant(&m.input(), "hypervalent acyclic nitrone");
}

#[test]
fn cross_conjugated_and_chorded_six_cycles_are_not_aromatic() {
    // o-Quinodimethane whose exocyclic C=C bonds sit in two sp3-bridged five-membered rings.
    let mut bridged = planar_ring(&["C"; 6], &[2, 1, 2, 1, 1, 1], 1.4);
    let polar = |r: f64, deg: f64| {
        let t = deg.to_radians();
        [r * t.cos(), r * t.sin(), 0.0]
    };
    for (ring_exo, ring_sp3, angles) in
        [(4, 3, [236.0, 206.0, 180.0]), (5, 0, [304.0, 334.0, 360.0])]
    {
        let exo = bridged.atom("C", polar(2.75, angles[0]));
        let a = bridged.atom("C", polar(3.4, angles[1]));
        let b = bridged.atom("C", polar(2.9, angles[2]));
        bridged.bond(ring_exo, exo, 2);
        bridged.bond(exo, a, 1);
        bridged.bond(a, b, 1);
        bridged.bond(b, ring_sp3, 1);
    }
    // o-Quinone diimine locked in a saturated ring (a dihydroquinoxaline tautomer).
    let diimine = fused(
        6,
        &["C", "C", "C", "C", "C", "C", "N", "C", "C", "N"],
        &[1, 1, 2, 1, 2, 1, 2, 1, 1, 1, 2],
        &[],
    );
    // 2,3-Dihydroimidazo[1,2-a]pyridine: the C=N bond is localized in the saturated ring.
    let amidine = fused(
        6,
        &["N", "C", "C", "C", "C", "C", "N", "C", "C"],
        &[1, 1, 2, 1, 2, 1, 2, 1, 1, 1],
        &[],
    );
    // Bicyclo[2.2.0]hexa-1(4),2,5-triene: the six-membered cycle has a chord.
    let mut chorded = planar_ring(&["C"; 6], &[1, 2, 1, 1, 2, 1], 1.4);
    chorded.bond(0, 3, 2);
    for (name, mol) in [
        ("bridged o-quinodimethane", bridged),
        ("o-quinone diimine", diimine),
        ("cyclic pyridonimine", amidine),
        ("chorded triene", chorded),
    ] {
        let mut input = mol.input();
        input.atoms.push(Atom3DNode {
            id: 1,
            element: "H".to_string(),
            formal_charge: 0,
        });
        input.conformers[0]
            .coordinates_angstrom
            .push([0.0, 0.0, 2.6]);
        let r = run(&input);
        assert!(
            r.aromatic_rings.is_empty(),
            "{name}: {:?}",
            r.aromatic_rings
        );
        assert_eq!(
            shift(&r, input.atoms.len() - 1).ring_current_delta_ppm,
            0.0,
            "{name}"
        );
        assert_order_invariant(&input, name);
    }
}

#[test]
fn pyridones_keep_their_carbonyl_baseline() {
    let mut m = planar_ring(&["N", "C", "C", "C", "C", "C"], &[1, 1, 2, 1, 2, 1], 1.38);
    m.outward("H", 0, 1, 5, 1.01, 1);
    m.outward("O", 1, 0, 2, 1.24, 2);
    for k in 2..6 {
        m.outward("H", k, k - 1, (k + 1) % 6, CH, 1);
    }
    let r = run(&m.input());
    assert_eq!(r.aromatic_rings.len(), 1);
    assert!(r.aromatic_rings[0].relative_intensity < 0.5);
    // Literature: C2 of 2-pyridone near 165 ppm. It must not be treated as an aryl carbon.
    assert!(
        shift(&r, 1).environment.contains("C=O"),
        "{}",
        shift(&r, 1).environment
    );
    assert_between(shift(&r, 1).predicted_ppm, 158.0, 175.0);
}

/// 6-Aminouracil: both ring orientations match the `N C N C C C` element pattern.
fn aminouracil() -> Mol {
    let mut m = planar_ring(&["N", "C", "N", "C", "C", "C"], &[1, 1, 1, 1, 2, 1], 1.38);
    m.outward("H", 0, 1, 5, 1.01, 1);
    m.outward("O", 1, 0, 2, 1.22, 2);
    m.outward("H", 2, 1, 3, 1.01, 1);
    m.outward("O", 3, 2, 4, 1.22, 2);
    m.outward("H", 4, 3, 5, CH, 1);
    let n6 = m.outward("N", 5, 4, 0, 1.34, 1);
    m.grow("H", 4, 5, n6, 1.01, 120.0, 0.0);
    m.grow("H", 4, 5, n6, 1.01, 120.0, 180.0);
    m
}

#[test]
fn six_aminouracil_is_order_invariant() {
    let input = aminouracil().input();
    assert_eq!(run(&input).aromatic_rings.len(), 1);
    assert_order_invariant(&input, "6-aminouracil");
}

#[test]
fn methylene_between_acylated_and_free_azoles_is_order_invariant() {
    // CH2 bridging N1 of an N-acylated pyrrolone-type ring and N1 of plain pyrrole.
    let mut m = Mol::default();
    let bridge = m.atom("C", [0.0, 0.0, 0.0]);
    for (side, acyl) in [(1.0, true), (-1.0, false)] {
        let n = m.atom("N", [side * 1.46, 0.0, 0.0]);
        m.bond(bridge, n, 1);
        let c: Vec<usize> = [(2.2, 1.1), (3.5, 0.7), (3.5, -0.7), (2.2, -1.1)]
            .iter()
            .map(|&(x, y)| m.atom("C", [side * x, y, 0.0]))
            .collect();
        // Pyrrole, or the pyridone-like `N-C(=O)` environment of a six-membered lactam.
        if acyl {
            let extra = m.atom("C", [side * 4.2, 0.0, 0.0]);
            let o = m.atom("O", [side * 1.7, 2.2, 0.0]);
            for (a, b, order) in [
                (n, c[0], 1),
                (c[0], c[1], 1),
                (c[1], extra, 2),
                (extra, c[2], 1),
                (c[2], c[3], 2),
                (c[3], n, 1),
                (c[0], o, 2),
            ] {
                m.bond(a, b, order);
            }
        } else {
            for (a, b, order) in [
                (n, c[0], 1),
                (c[0], c[1], 2),
                (c[1], c[2], 1),
                (c[2], c[3], 2),
                (c[3], n, 1),
            ] {
                m.bond(a, b, order);
            }
        }
    }
    for z in [0.89, -0.89] {
        let h = m.atom("H", [0.0, 0.63, z]);
        m.bond(bridge, h, 1);
    }
    let input = m.input();
    assert_eq!(run(&input).aromatic_rings.len(), 2);
    assert_order_invariant(&input, "bis(azolyl)methane");
}

#[test]
fn bridgehead_nitrogen_shared_by_two_five_rings_is_order_invariant() {
    // 1H-Imidazo[1,2-b]pyrazole: the shared N has an N neighbor in only one of its rings.
    let m = fused(
        5,
        &["N", "C", "C", "C", "N", "N", "C", "C"],
        &[1, 2, 1, 2, 1, 1, 1, 2, 1],
        &[5],
    );
    for input in [m.input(), delocalized(&m, 8)] {
        let r = run(&input);
        assert_eq!(r.aromatic_rings.len(), 2);
        assert_eq!(shift(&r, 0).environment, "Pyrazole N1");
        for to in atom_orders(input.atoms.len()) {
            let t = run(&permuted(&input, &to));
            for n in [0, 4, 5] {
                let (a, b) = (shift(&r, n), shift(&t, to[n]));
                assert_eq!(a.environment, b.environment);
                assert!(close(a.predicted_ppm, b.predicted_ppm, 1e-9));
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Degenerate geometry
// ---------------------------------------------------------------------------

/// Toluene plus a free probe proton. With `noise`, the ring atoms collapse onto a line.
fn toluene(noise: Option<f64>) -> (Mol, usize, usize) {
    let mut m = benzene(false);
    let h = m.atoms.len() - 1; // hydrogen on C5 becomes the methyl carbon
    m.atoms[h].element = "C".to_string();
    let c5 = m.xyz[5];
    m.xyz[h] = mul(unit(c5), 1.39 + 1.5);
    let hs = m.methyl_hydrogens(0, 5, h);
    let probe = m.atom("H", [0.0, 0.0, 2.6]);
    if let Some(noise) = noise {
        for (k, x) in [0.0, 1.4, 2.8, 4.2, 2.8, 1.4].into_iter().enumerate() {
            m.xyz[k] = [x, 0.0, if k % 2 == 0 { noise } else { -noise }];
            m.xyz[k][1] = if k == 1 { noise } else { 0.0 };
        }
        m.xyz[probe] = [2.1, 0.0, 1.8];
    }
    (m, hs[0], probe)
}

fn ring_warning(r: &ForwardNmr3DReport) -> bool {
    r.warnings.iter().any(|w| w.contains("aromatic ring"))
}

#[test]
fn degenerate_aromatic_rings_are_skipped_with_a_warning() {
    let (flat, methyl, probe) = toluene(None);
    let regular = run(&flat.input());
    assert!(!ring_warning(&regular));
    assert!(shift(&regular, probe).ring_current_delta_ppm < -1.0);
    for noise in [0.0, 1e-12, 1e-9, 1e-6, 1e-3] {
        let (m, _, _) = toluene(Some(noise));
        let r = run(&m.input());
        assert_eq!(r.aromatic_rings.len(), 1);
        assert!(ring_warning(&r), "noise {noise}: {:?}", r.warnings);
        for h in [methyl, probe] {
            assert_eq!(shift(&r, h).ring_current_delta_ppm, 0.0, "noise {noise}");
        }
        // The rotamer average stays in the baseline when no ring current replaces it.
        let restored = shift(&r, methyl).base_hose_ppm - shift(&regular, methyl).base_hose_ppm;
        assert!(close(restored, 0.45, 1e-9), "noise {noise}: {restored}");
    }
}

#[test]
fn a_degenerate_ring_matters_only_in_populated_conformers() {
    let ((flat, methyl, probe), (bad, _, _)) = (toluene(None), toluene(Some(1e-9)));
    let blend = |w: f64| {
        let mut input = flat.input();
        input.conformers = vec![frame(&flat.xyz), frame(&bad.xyz)];
        input.conformers[0].boltzmann_weight = Some(1.0);
        input.conformers[1].boltzmann_weight = Some(w);
        run(&input)
    };
    let (regular, collapsed) = (run(&flat.input()), run(&bad.input()));
    let unpopulated = blend(0.0);
    assert!(!ring_warning(&unpopulated), "{:?}", unpopulated.warnings);
    for (a, b) in unpopulated.shifts.iter().zip(&regular.shifts) {
        assert_eq!(a.predicted_ppm, b.predicted_ppm);
    }
    // A populated collapsed conformer falls back to the topological average, without bias.
    let half = blend(1.0);
    assert!(ring_warning(&half));
    for h in [methyl, probe] {
        let mean = 0.5 * (shift(&regular, h).predicted_ppm + shift(&collapsed, h).predicted_ppm);
        assert!(close(shift(&half, h).predicted_ppm, mean, 1e-9));
    }
}

#[test]
fn near_field_ring_current_is_continuous_and_shielding_inside_the_loop() {
    let at = |p: V3| {
        let mut m = benzene(false);
        let h = m.atom("H", p);
        shift(&run(&m.input()), h).ring_current_delta_ppm
    };
    let center = at([0.0; 3]);
    for p in [[1e-8, 0.0, 0.0], [0.0, 1e-6, 0.0], [1e-4, 0.0, 1e-4]] {
        assert!(close(at(p), center, 1e-6), "{p:?} gave {}", at(p));
    }
    // In plane, the sign changes near the loop itself and the cap joins smoothly.
    assert!(at([0.7, 0.0, 0.0]) < 0.0 && at([1.7, 0.0, 0.0]) > 0.0);
    let cap = NEAR_FIELD_CAP_ANGSTROM;
    assert!(close(
        at([cap - 1e-7, 0.0, 0.0]),
        at([cap + 1e-7, 0.0, 0.0]),
        1e-5
    ));
}

#[test]
fn collinear_paths_in_unpopulated_conformers_do_not_drop_couplings() {
    let m = butane(180.0);
    let mut collinear = m.xyz.clone();
    // Put a C2 proton on the C2-C3 axis: every path through it loses its dihedral.
    let h = m
        .bonds
        .iter()
        .find(|b| b.begin_idx == 1 && m.atoms[b.end_idx].element == "H")
        .expect("C2 proton")
        .end_idx;
    let axis = unit(sub(m.xyz[1], m.xyz[2]));
    collinear[h] = add(m.xyz[1], mul(axis, CH));
    let ensemble = |weights: [f64; 2]| {
        let mut input = m.input();
        input.conformers = vec![frame(&m.xyz), frame(&collinear)];
        for (c, w) in input.conformers.iter_mut().zip(weights) {
            c.boltzmann_weight = Some(w);
        }
        run(&input)
    };
    let single = run(&m.input());
    let warned = |r: &ForwardNmr3DReport| r.warnings.iter().any(|w| w.contains("collinear"));
    for tiny in [0.0, 1e-15] {
        let r = ensemble([1.0, tiny]);
        assert!(!warned(&r));
        assert_eq!(r.couplings.len(), single.couplings.len());
        for (a, b) in r.couplings.iter().zip(&single.couplings) {
            assert_eq!(a.path, b.path);
            assert!(close(a.j_hz, b.j_hz, 1e-9) && a.conformer_std_hz.is_finite());
            // The undefined conformer has no record; every other one keeps its index.
            let undefined = a.path.contains(&h) && a.path[1..3].iter().all(|i| [1, 2].contains(i));
            assert_eq!(a.per_conformer.len(), if undefined { 1 } else { 2 });
            assert_eq!(a.per_conformer[0].conformer_index, 0);
        }
    }
    let populated = ensemble([1.0, 0.5]);
    assert!(warned(&populated));
    assert!(populated.couplings.len() < single.couplings.len());
}

// ---------------------------------------------------------------------------
// Pi-bond anisotropy
// ---------------------------------------------------------------------------

/// 2-Pentene with a `C-C=C-C` dihedral and a free probe proton next to the double bond.
/// `linear` puts C1 on the axis of the double bond.
fn pentene(dihedral: f64, linear: bool) -> (Mol, usize, [usize; 3]) {
    let mut m = Mol::default();
    let c2 = m.atom("C", [-0.67, 0.0, 0.0]);
    let c3 = m.atom("C", [0.67, 0.0, 0.0]);
    m.bond(c2, c3, 2);
    let t = if linear { 180f64 } else { 124.0 }.to_radians();
    let c1 = m.atom("C", [-0.67 + 1.5 * t.cos(), 1.5 * t.sin(), 0.0]);
    m.bond(c1, c2, 1);
    let c4_xyz = place([-1.5, 1.2, 0.0], m.xyz[c2], m.xyz[c3], 1.5, 124.0, dihedral);
    let c4 = m.atom("C", c4_xyz);
    m.bond(c3, c4, 1);
    if !linear {
        // Slightly pyramidal vinyl carbons, as in any relaxed twisted alkene.
        m.grow("H", c4, c3, c2, CH, 118.0, dihedral + 174.0);
        m.grow("H", c1, c2, c3, CH, 118.0, dihedral + 171.0);
    }
    let c5 = m.grow("C", c2, c3, c4, 1.53, 112.0, 110.0);
    for d in [-10.0, 230.0] {
        m.grow("H", c2, c3, c4, CH, 109.0, d);
    }
    let methyl = m.methyl_hydrogens(c3, c4, c5);
    let probe = m.atom("H", [0.3, 0.8, 2.4]);
    (m, probe, methyl)
}

#[test]
fn alkene_anisotropy_does_not_depend_on_atom_order() {
    for (dihedral, linear) in [
        (0.0, false),
        (8.0, false),
        (172.0, false),
        (45.0, false),
        (90.0, false),
        (30.0, true),
    ] {
        let (m, probe, methyl) = pentene(dihedral, linear);
        let r = run(&m.input());
        // Guard against a vacuous comparison of zeros.
        assert!(
            shift(&r, probe).anisotropy_delta_ppm.abs() > 0.02,
            "{dihedral} {linear}"
        );
        assert_order_invariant(&m.input(), &format!("2-pentene {dihedral} {linear}"));
        assert!(shift(&r, methyl[0]).anisotropy_delta_ppm.abs() > 1e-3);
    }
}

#[test]
fn a_pi_bond_without_a_plane_is_skipped_with_a_warning() {
    let mut m = Mol::default();
    let c = m.atom("C", [0.0, 0.0, 0.0]);
    let o = m.atom("O", [1.2, 0.0, 0.0]);
    let r = m.atom("C", [-1.5, 0.0, 1e-9]);
    m.bond(c, o, 2);
    m.bond(c, r, 1);
    let probe = m.atom("H", [0.6, 0.0, 2.5]);
    let report = run(&m.input());
    assert_eq!(shift(&report, probe).anisotropy_delta_ppm, 0.0);
    assert!(report.warnings.iter().any(|w| w.contains("pi plane")));
}

/// Benzaldehyde with torsion `C1-C0-C=O`; returns the ortho (on C1, C5) and meta (on C2)
/// protons. At 0 degrees the oxygen is syn to C1.
fn benzaldehyde(torsion: f64) -> (Mol, [usize; 2], usize) {
    let mut m = planar_ring(&["C"; 6], &[4; 6], 1.39);
    let cho = m.outward("C", 0, 1, 5, 1.48, 1);
    m.grow("O", 1, 0, cho, 1.22, 120.5, torsion);
    m.bonds.last_mut().expect("bond").order = 2;
    m.grow("H", 1, 0, cho, 1.1, 116.0, torsion + 180.0);
    let hs: Vec<usize> = (1..6)
        .map(|k| m.outward("H", k, k - 1, (k + 1) % 6, CH, 1))
        .collect();
    (m, [hs[0], hs[4]], hs[1])
}

#[test]
fn covalently_bonded_protons_feel_the_carbonyl_from_three_bonds_on() {
    let (planar, [syn, anti], meta) = benzaldehyde(0.0);
    let r = run(&planar.input());
    let delta = |h: usize| shift(&r, h).anisotropy_delta_ppm;
    // Three-bond ortho protons: in plane, and closer on the oxygen side.
    assert_between(delta(syn), 0.30, 0.45);
    assert_between(delta(anti), 0.10, 0.22);
    // Four-bond meta proton: in plane but remote.
    assert_between(delta(meta), 0.01, 0.12);
    // The aldehyde proton (one bond) already carries the effect in its baseline.
    assert_eq!(delta(8), 0.0);

    // Ring flipping averages the pair to the literature value (7.88 ppm): no double counting.
    let mean = 0.5 * (shift(&r, syn).predicted_ppm + shift(&r, anti).predicted_ppm);
    assert_between(mean, 7.7, 8.05);
    let explicit = 0.5 * (delta(syn) + delta(anti));
    let without = mean - explicit;
    assert!(close(shift(&r, syn).base_hose_ppm, without, 1e-9));
    assert!(close(explicit, 0.27, 0.02));

    // Turning the carbonyl out of the ring plane moves both ortho protons upfield.
    let (twisted, ortho, _) = benzaldehyde(90.0);
    let r90 = run(&twisted.input());
    for h in ortho {
        assert!(shift(&r90, h).anisotropy_delta_ppm < 0.0);
        assert!(shift(&r90, h).predicted_ppm < mean - 0.2);
    }
}

#[test]
fn rigid_ring_and_motif_protons_keep_their_experimental_baseline() {
    // H6 of uracil is three bonds from C2=O and C4=O, but the planar ring fixes both.
    let uracil = run(&pyrimidine("O", false).input());
    assert_eq!(shift(&uracil, 9).anisotropy_delta_ppm, 0.0);
    // The peptide HA sees the preceding amide C=O. Its random-coil average is not added twice,
    // and it moves upfield in a helix and downfield in a strand, as observed in proteins.
    let ha_shift = |phi: f64| {
        let (ala, _, ha) = dipeptide_with_phi("C", phi);
        let r = run(&ala.input());
        assert!(shift(&r, ha).anisotropy_delta_ppm > 0.1);
        shift(&r, ha).predicted_ppm
    };
    let (helix, strand) = (ha_shift(-60.0), ha_shift(-120.0));
    assert!(helix < strand - 0.15, "helix {helix} strand {strand}");
    assert!(
        close(0.5 * (helix + strand), 4.32, 0.08),
        "{helix} {strand}"
    );
}

// ---------------------------------------------------------------------------
// Four-membered rings and isotopes
// ---------------------------------------------------------------------------

/// Planar cyclobutane, C0-C3 then two hydrogens per carbon.
fn cyclobutane() -> Mol {
    let mut m = planar_ring(&["C"; 4], &[1; 4], 1.55 / 2f64.sqrt());
    for k in 0..4 {
        for z in [0.89, -0.89] {
            let out = mul(unit(m.xyz[k]), 0.63);
            let h = m.atom("H", add(m.xyz[k], [out[0], out[1], z]));
            m.bond(k, h, 1);
        }
    }
    m
}

#[test]
fn dual_carbon_proton_pathways_are_summed_into_one_coupling() {
    let ch = |r: &ForwardNmr3DReport| -> Vec<Coupling3DPrediction> {
        r.couplings
            .iter()
            .filter(|c| c.kind == CouplingKind3D::CH)
            .cloned()
            .collect()
    };
    let cyclic = ch(&run(&cyclobutane().input()));
    // Each carbon couples over three bonds to the two protons on the opposite carbon.
    assert_eq!(cyclic.len(), 8);
    let pairs: std::collections::BTreeSet<[u64; 2]> = cyclic.iter().map(|c| c.atom_ids).collect();
    assert_eq!(pairs.len(), 8);
    // Removing one of the two bridging carbons leaves a single pathway of half the size.
    let mut open = cyclobutane().input();
    open.bonds
        .retain(|b| ![b.begin_idx, b.end_idx].contains(&3) || b.begin_idx + b.end_idx > 5);
    let single = ch(&run(&open));
    let find = |list: &[Coupling3DPrediction], c: usize, h: usize| {
        list.iter()
            .find(|x| (x.path[0], x.path[3]) == (c, h))
            .cloned()
            .expect("C-H coupling")
    };
    let (both, one) = (find(&cyclic, 0, 8), find(&single, 0, 8));
    assert_eq!(one.path, [0, 1, 2, 8]);
    assert!(close(both.j_hz, 2.0 * one.j_hz, 1e-9) && one.j_hz > 0.5);
    assert!(close(both.per_conformer[0].j_hz, both.j_hz, 1e-12));
    assert!(both.pathway.contains("2 paths") && !one.pathway.contains("paths"));
}

#[test]
fn deuterium_occupies_the_proton_environment() {
    let labeled = |arms: &[&str]| {
        let arms: Vec<(&str, u8, i8)> = arms.iter().map(|el| (*el, 1, 0)).collect();
        run(&star("C", 0, &arms))
    };
    // Isotope shifts are far below the accuracy of the increments, so D must match H.
    for (heavy, light) in [
        (["D", "Cl", "Cl", "Cl"], ["H", "Cl", "Cl", "Cl"]),
        (["D", "D", "Br", "Br"], ["H", "H", "Br", "Br"]),
        (["D", "D", "D", "C"], ["H", "H", "H", "C"]),
    ] {
        assert_eq!(
            shift(&labeled(&heavy), 0).predicted_ppm,
            shift(&labeled(&light), 0).predicted_ppm,
            "{heavy:?}"
        );
    }
    assert_between(
        shift(&labeled(&["D", "Cl", "Cl", "Cl"]), 0).predicted_ppm,
        74.0,
        81.0,
    );
    // D-CHO is an aldehyde, not a ketone.
    let (mut aldehyde, _, _) = benzaldehyde(0.0);
    let reference = run(&aldehyde.input());
    aldehyde.atoms[8].element = "D".to_string();
    let r = run(&aldehyde.input());
    assert_eq!(shift(&r, 6).environment, shift(&reference, 6).environment);

    // CH2D still rotates: its two protons average over all three positions.
    let (mut partial, methyl, _) = toluene(None);
    let reference = run(&partial.input());
    partial.atoms[methyl].element = "D".to_string();
    let r = run(&partial.input());
    for h in [methyl + 1, methyl + 2] {
        let (a, b) = (shift(&r, h), shift(&reference, h));
        assert!(a.rotor_averaged);
        assert!(close(a.predicted_ppm, b.predicted_ppm, 1e-12));
    }
    assert!(!r.shifts.iter().any(|s| s.atom_index == methyl));
}

// ---------------------------------------------------------------------------
// Validation, limits, and serialization
// ---------------------------------------------------------------------------

#[test]
fn invalid_inputs_are_rejected() {
    let good = butane(180.0).input();
    let config = ForwardNmr3DConfig::default();
    let check = |edit: &dyn Fn(&mut ForwardNmr3DInput)| {
        let mut bad = good.clone();
        edit(&mut bad);
        assert_invalid(predict_nmr_3d_conformer_ensemble(&bad, &config));
    };
    check(&|i| i.atoms.clear());
    check(&|i| i.conformers.clear());
    check(&|i| i.atoms[1].id = i.atoms[0].id);
    check(&|i| i.atoms[0].element = "Xx".to_string());
    check(&|i| i.atoms[0].element = String::new());
    check(&|i| i.bonds[0].end_idx = 99);
    check(&|i| i.bonds[0].end_idx = i.bonds[0].begin_idx);
    check(&|i| i.bonds[0].order = 0);
    check(&|i| i.bonds[0].order = 5);
    check(&|i| i.bonds.push(i.bonds[0]));
    check(&|i| {
        i.bonds.push(Bond3DEdge {
            begin_idx: 4,
            end_idx: 5,
            order: 1,
        })
    });
    check(&|i| i.conformers[0].coordinates_angstrom[2][1] = f64::NAN);
    check(&|i| i.conformers[0].coordinates_angstrom[2][1] = f64::INFINITY);
    check(&|i| i.conformers[0].coordinates_angstrom[2][1] = 1e200);
    check(&|i| i.conformers[0].coordinates_angstrom.truncate(3));
    check(&|i| i.conformers[0].coordinates_angstrom.fill([0.0; 3]));
    check(&|i| i.conformers[0].boltzmann_weight = Some(-1.0));
    check(&|i| i.conformers[0].boltzmann_weight = Some(0.0));
    check(&|i| i.conformers[0].boltzmann_weight = Some(f64::NAN));
    check(&|i| i.conformers[0].rel_energy_kcal_mol = Some(f64::INFINITY));
    check(&|i| i.conformers.push(i.conformers[0].clone()));
    check(&|i| {
        i.conformers.push(i.conformers[0].clone());
        i.conformers[0].boltzmann_weight = Some(1.0);
        i.conformers[1].rel_energy_kcal_mol = Some(1.0);
    });
    check(&|i| i.conformers = vec![i.conformers[0].clone(); MAX_FORWARD_3D_CONFORMERS + 1]);
    // A weight on every conformer does not excuse energies, whatever their value.
    for energy in [f64::NAN, 100.0, 0.0] {
        for mixed in [1, 2] {
            check(&|i| {
                i.conformers.push(i.conformers[0].clone());
                for c in &mut i.conformers {
                    c.boltzmann_weight = Some(1.0);
                }
                for c in i.conformers.iter_mut().take(mixed) {
                    c.rel_energy_kcal_mol = Some(energy);
                }
            });
        }
        check(&|i| {
            i.conformers[0].boltzmann_weight = Some(1.0);
            i.conformers[0].rel_energy_kcal_mol = Some(energy);
        });
    }
    // Impossible valences: multiply bonded hydrogen and octavalent carbon.
    for order in [2, 3, 4] {
        check(&|i| {
            let atoms = i.atoms.clone();
            let bond = i
                .bonds
                .iter_mut()
                .find(|b| atoms[b.end_idx].element == "H")
                .expect("C-H bond");
            bond.order = order;
        });
    }
    assert_invalid(predict_nmr_3d_conformer_ensemble(
        &star("C", 0, &[("C", 2, 0); 4]),
        &config,
    ));
    for bad in [
        ForwardNmr3DConfig {
            temperature_k: 0.0,
            ..config.clone()
        },
        ForwardNmr3DConfig {
            temperature_k: f64::NAN,
            ..config.clone()
        },
        ForwardNmr3DConfig {
            nuclei: Vec::new(),
            ..config.clone()
        },
    ] {
        assert_invalid(predict_nmr_3d_conformer_ensemble(&good, &bad));
    }
}

#[test]
fn size_limits_hold_and_the_largest_ensemble_stays_bounded() {
    // 36 separate butanes of 14 atoms each.
    let unit_mol = butane(180.0);
    let mut big = Mol::default();
    for copy in 0..36 {
        let base = big.atoms.len();
        for (a, p) in unit_mol.atoms.iter().zip(&unit_mol.xyz) {
            big.atom(&a.element, add(*p, [0.0, 0.0, 8.0 * copy as f64]));
        }
        for b in &unit_mol.bonds {
            big.bond(base + b.begin_idx, base + b.end_idx, b.order);
        }
    }
    let mut input = big.input();
    input.conformers = (0..MAX_FORWARD_3D_CONFORMERS)
        .map(|_| Conformer3DFrame {
            boltzmann_weight: Some(1.0),
            ..frame(&big.xyz)
        })
        .collect();
    let r = run(&input);
    assert_eq!(r.shifts.len(), 504);
    // Averages survive even though per-conformer detail would exceed the record limit.
    assert!(r.shifts.iter().all(|s| s.per_conformer.is_empty()));
    assert!(r.warnings.iter().any(|w| w.contains("per-conformer")));
    assert!(close(r.conformer_weights.iter().sum::<f64>(), 1.0, 1e-12));

    let mut oversized = Mol::default();
    for k in 0..=MAX_FORWARD_3D_ATOMS {
        oversized.atom("He", [3.0 * k as f64, 0.0, 0.0]);
    }
    assert_invalid(predict_nmr_3d_conformer_ensemble(
        &oversized.input(),
        &Default::default(),
    ));
}

#[test]
fn nuclei_filter_and_detail_switches_are_respected() {
    let input = butane(180.0).input();
    let config = ForwardNmr3DConfig {
        nuclei: vec![Nucleus3D::H1, Nucleus3D::H1],
        include_per_conformer: false,
        ..Default::default()
    };
    let r = predict_nmr_3d_conformer_ensemble(&input, &config).expect("prediction");
    assert_eq!(r.shifts.len(), 10);
    assert!(
        r.shifts
            .iter()
            .all(|s| s.nucleus == Nucleus3D::H1 && s.per_conformer.is_empty())
    );
    assert!(!r.couplings.is_empty());
    assert!(
        r.couplings
            .iter()
            .all(|c| c.kind == CouplingKind3D::HH && c.per_conformer.is_empty())
    );
    let off = ForwardNmr3DConfig {
        include_couplings: false,
        ..Default::default()
    };
    let r = predict_nmr_3d_conformer_ensemble(&input, &off).expect("prediction");
    assert!(r.couplings.is_empty());
}

#[test]
fn suspicious_geometry_produces_warnings() {
    let mut flat = butane(180.0).input();
    for p in &mut flat.conformers[0].coordinates_angstrom {
        p[2] *= 1e-4;
    }
    let r = run(&flat);
    assert!(
        r.warnings.iter().any(|w| w.contains("2D")),
        "{:?}",
        r.warnings
    );

    let mut bare = Mol::default();
    let a = bare.atom("C", [0.0; 3]);
    let b = bare.atom("C", [CC, 0.0, 0.0]);
    bare.bond(a, b, 1);
    assert!(
        run(&bare.input())
            .warnings
            .iter()
            .any(|w| w.contains("hydrogens"))
    );
}

#[test]
fn input_and_report_round_trip_through_json_deterministically() {
    let input = chair("C", true).mol.input();
    let json = serde_json::to_string(&input).expect("input json");
    assert_eq!(
        serde_json::from_str::<ForwardNmr3DInput>(&json).expect("input"),
        input
    );
    let (a, b) = (run(&input), run(&input));
    let (ja, jb) = (
        serde_json::to_string(&a).expect("json"),
        serde_json::to_string(&b).expect("json"),
    );
    assert_eq!(ja, jb);
    assert_eq!(
        serde_json::from_str::<ForwardNmr3DReport>(&ja).expect("report"),
        a
    );
    assert!(ja.contains("\"nucleus\":\"13C\"") && ja.contains("\"kind\":\"3J_HH\""));
    let config: ForwardNmr3DConfig = serde_json::from_str("{}").expect("defaults");
    assert_eq!(config, ForwardNmr3DConfig::default());
}

// ---------------------------------------------------------------------------
// Sidecar contract
// ---------------------------------------------------------------------------

fn enabled_sidecar() -> External3dNmrSidecarConfig {
    External3dNmrSidecarConfig {
        enabled: true,
        ..Default::default()
    }
}

fn sidecar_request() -> External3dNmrRequest {
    build_sidecar_request(
        &butane(180.0).input(),
        &Default::default(),
        &enabled_sidecar(),
    )
    .expect("request")
}

fn response_body(request: &External3dNmrRequest, shifts: &str) -> String {
    format!(
        "{{\"protocol\":\"{SIDECAR_PROTOCOL}\",\"request_id\":\"{}\",\"model\":\"local-model\",\"shifts\":{shifts}}}",
        request.request_id
    )
}

#[test]
fn sidecar_url_accepts_only_literal_loopback_endpoints() {
    for (url, host, port, path) in [
        (
            "http://127.0.0.1:8765/predict",
            "127.0.0.1",
            8765,
            "/predict",
        ),
        ("http://localhost:1/v1/nmr", "localhost", 1, "/v1/nmr"),
        ("http://LOCALHOST:65535", "localhost", 65535, "/"),
        ("http://[::1]:9000/", "[::1]", 9000, "/"),
    ] {
        let e = validate_sidecar_url(url).expect(url);
        assert_eq!((e.host(), e.port(), e.path()), (host, port, path));
        assert_eq!(e.url(), format!("http://{host}:{port}{path}"));
    }
    for url in [
        "",
        "127.0.0.1:8765/predict",
        "http://169.254.169.254/",
        "http://169.254.169.254:80/latest/meta-data",
        "https://evil.com/",
        "http://evil.com:8765/",
        "https://127.0.0.1:8765/",
        "ftp://127.0.0.1:21/",
        "file:///etc/passwd",
        "http://user:pass@localhost:8765/",
        "http://user@127.0.0.1:8765/",
        "http://127.0.0.1:80@evil.com/",
        "http://127.0.0.1:80@evil.com:80/",
        "http://localhost.evil.com:80/",
        "http://127.0.0.1.evil.com:80/",
        "http://evil.com:80/127.0.0.1:80",
        "http://127.1:80/",
        "http://127.0.0.2:80/",
        "http://2130706433:80/",
        "http://0x7f000001:80/",
        "http://0177.0.0.1:80/",
        "http://0.0.0.0:80/",
        "http://[::]:80/",
        "http://[::ffff:169.254.169.254]:80/",
        "http://::1:80/",
        "http://localhost.:80/",
        "http://127.0.0.1/",
        "http://127.0.0.1:/",
        "http://127.0.0.1:0/",
        "http://127.0.0.1:080/",
        "http://127.0.0.1:65536/",
        "http://127.0.0.1:+80/",
        "http://127.0.0.1:80/?next=http://evil.com",
        "http://127.0.0.1:80/#frag",
        "http://127.0.0.1:80/%2e%2e/admin",
        "http://127.0.0.1:80/a/../admin",
        "http://127.0.0.1:80\\@evil.com/",
        "http://127.0.0.1:8765//evil.com/predict",
        "http://127.0.0.1:8765//",
        "http://127.0.0.1:8765/a//b",
        "http://127.0.0.1:8765/predict//",
        "http://[::1]:8765//evil.com",
        "http://127.0.0.1:8765/a:b",
        "http://127.0.0.1:8765/[::1]",
        "http://[::1%25eth0]:80/",
        "http://[::1%eth0]:80/",
        "http://localhost@evil.com:80/",
        "http://127.0.0.1:80/\r\nHost: evil.com",
        " http://127.0.0.1:80/",
        "http://127.0.0.1:80/ ",
        "http://\u{ff11}27.0.0.1:80/",
        "http://localh\u{f6}st:80/",
    ] {
        assert!(validate_sidecar_url(url).is_err(), "accepted {url:?}");
    }
    assert!(validate_sidecar_url(&format!("http://127.0.0.1:80/{}", "a".repeat(600))).is_err());
}

#[test]
fn sidecar_request_json_matches_serde_and_hides_caller_ids() {
    let request = sidecar_request();
    let json = request.to_json().expect("finite request");
    assert_eq!(
        serde_json::from_str::<External3dNmrRequest>(&json).expect("json"),
        request
    );
    assert_eq!(
        serde_json::to_string(&request).expect("json").len(),
        json.len()
    );
    assert!(!json.contains("\"id\"") && !json.contains("1000"));
    assert_eq!(request.request_id, sidecar_request().request_id);

    let mut moved = butane(180.0).input();
    moved.conformers[0].coordinates_angstrom[0][0] += 1e-9;
    let other = build_sidecar_request(&moved, &Default::default(), &enabled_sidecar()).expect("ok");
    assert_ne!(other.request_id, request.request_id);

    let input = butane(180.0).input();
    let config = ForwardNmr3DConfig::default();
    assert!(build_sidecar_request(&input, &config, &Default::default()).is_err());
    let remote = External3dNmrSidecarConfig {
        endpoint_url: "http://169.254.169.254/".to_string(),
        ..enabled_sidecar()
    };
    assert!(build_sidecar_request(&input, &config, &remote).is_err());
}

#[test]
fn sidecar_response_is_parsed_and_normalized() {
    let request = sidecar_request();
    let shifts = r#"[
        {"atom_index": 4, "nucleus": "1H", "shift_ppm": 9.1e-1, "extra": [true, null]},
        {"atom_index": 0, "nucleus": "13C", "shift_ppm": 13.2, "uncertainty_ppm": 1.5}
    ]"#;
    let body = response_body(&request, shifts).replace(
        "\"model\":\"local-model\"",
        "\"model\":\"caf\\u00e9 \\ud83e\\uddea\",\"couplings\":[{\"atom_a\":4,\"atom_b\":10,\"j_hz\":-7.25}]",
    );
    let r = parse_sidecar_response(body.as_bytes(), &request, &enabled_sidecar()).expect("valid");
    assert_eq!(r.model, "caf\u{e9} \u{1f9ea}");
    assert_eq!(
        r.shifts.iter().map(|s| s.atom_index).collect::<Vec<_>>(),
        [4, 0]
    );
    assert_eq!(
        (r.shifts[0].shift_ppm, r.shifts[1].uncertainty_ppm),
        (0.91, Some(1.5))
    );
    assert_eq!(
        r.couplings,
        [ExternalCoupling3D {
            atom_a: 4,
            atom_b: 10,
            j_hz: -7.25
        }]
    );
}

#[test]
fn sidecar_response_rejects_hostile_or_inconsistent_bodies() {
    let request = sidecar_request();
    let config = enabled_sidecar();
    let reject = |body: &[u8], why: &str| {
        assert!(
            parse_sidecar_response(body, &request, &config).is_err(),
            "accepted: {why}"
        );
    };
    let entry = |v: &str| format!("[{{\"atom_index\":0,\"nucleus\":\"13C\",\"shift_ppm\":{v}}}]");
    assert!(
        parse_sidecar_response(
            response_body(&request, &entry("20.0")).as_bytes(),
            &request,
            &config
        )
        .is_ok()
    );
    for v in [
        "NaN",
        "Infinity",
        "-Infinity",
        "1e999",
        "null",
        "\"20\"",
        "1e6",
        "01",
        "+1",
        ".5",
        "1.",
        "0x1",
    ] {
        reject(response_body(&request, &entry(v)).as_bytes(), v);
    }
    let good = r#"{"atom_index":0,"nucleus":"13C","shift_ppm":20.0}"#;
    for shifts in [
        "[]".to_string(),
        "{}".to_string(),
        format!("[{good},{good}]"),
        good.replace("\"atom_index\":0", "\"atom_index\":14"),
        format!(
            "[{}]",
            good.replace("\"atom_index\":0", "\"atom_index\":14")
        ),
        format!(
            "[{}]",
            good.replace("\"atom_index\":0", "\"atom_index\":-1")
        ),
        format!(
            "[{}]",
            good.replace("\"atom_index\":0", "\"atom_index\":0.5")
        ),
        format!("[{}]", good.replace("13C", "1H")),
        format!("[{}]", good.replace("13C", "2H")),
        format!("[{}]", good.replace('}', ",\"uncertainty_ppm\":-1}")),
        format!("[{}]", good.replace('}', ",\"shift_ppm\":21.0}")),
        format!("[{good},]"),
        format!("[{good}"),
    ] {
        reject(response_body(&request, &shifts).as_bytes(), &shifts);
    }
    let valid = response_body(&request, &format!("[{good}]"));
    reject(
        valid.replace(&request.request_id, "0").as_bytes(),
        "wrong request id",
    );
    reject(
        valid.replace(SIDECAR_PROTOCOL, "other").as_bytes(),
        "wrong protocol",
    );
    reject(valid.replace("local-model", "").as_bytes(), "empty model");
    reject(
        valid.replace("local-model", "a\\u0007b").as_bytes(),
        "control character in model",
    );
    reject(
        valid.replace("local-model", "\\ud800").as_bytes(),
        "unpaired surrogate",
    );
    reject(format!("{valid} x").as_bytes(), "trailing content");
    reject(b"", "empty body");
    reject(b"\xff\xfe", "not UTF-8");
    reject("[".repeat(100_000).as_bytes(), "deep nesting");

    // Oversized bodies are rejected before parsing, and the configured limit cannot be raised.
    let padded = format!("{valid}{}", " ".repeat(MAX_SIDECAR_PAYLOAD_BYTES));
    reject(padded.as_bytes(), "oversized");
    let raised = External3dNmrSidecarConfig {
        max_response_bytes: usize::MAX,
        ..enabled_sidecar()
    };
    assert!(parse_sidecar_response(padded.as_bytes(), &request, &raised).is_err());
    let tight = External3dNmrSidecarConfig {
        max_response_bytes: 64,
        ..enabled_sidecar()
    };
    assert!(parse_sidecar_response(valid.as_bytes(), &request, &tight).is_err());
}

#[test]
fn sidecar_is_opt_in_and_failures_fall_back_to_the_built_in_engine() {
    let input = butane(180.0).input();
    let config = ForwardNmr3DConfig::default();
    let builtin = run(&input);
    let never = |_: &SidecarEndpoint, _: &[u8]| -> Result<Vec<u8>, String> {
        panic!("transport must not be called")
    };
    let off = predict_nmr_3d_with_sidecar(&input, &config, &Default::default(), never).expect("ok");
    assert_eq!(
        (
            &off.report,
            off.sidecar.is_none(),
            off.sidecar_error.is_none()
        ),
        (&builtin, true, true)
    );

    let remote = External3dNmrSidecarConfig {
        endpoint_url: "https://evil.com/".to_string(),
        ..enabled_sidecar()
    };
    let blocked = predict_nmr_3d_with_sidecar(&input, &config, &remote, never).expect("ok");
    assert!(blocked.sidecar.is_none() && blocked.sidecar_error.is_some());

    let down = predict_nmr_3d_with_sidecar(&input, &config, &enabled_sidecar(), |_, _| {
        Err("connection refused".to_string())
    })
    .expect("ok");
    assert_eq!(down.report, builtin);
    assert_eq!(down.sidecar_error.as_deref(), Some("connection refused"));

    let up = predict_nmr_3d_with_sidecar(&input, &config, &enabled_sidecar(), |endpoint, body| {
        assert_eq!((endpoint.host(), endpoint.port()), ("127.0.0.1", 8765));
        let request: External3dNmrRequest =
            serde_json::from_slice(body).map_err(|e| e.to_string())?;
        let shifts = r#"[{"atom_index":0,"nucleus":"13C","shift_ppm":13.1}]"#;
        Ok(response_body(&request, shifts).into_bytes())
    })
    .expect("ok");
    assert_eq!(up.report, builtin);
    assert_eq!(up.sidecar.expect("sidecar").shifts[0].shift_ppm, 13.1);
    assert!(up.sidecar_error.is_none());
}

/// Asserts rejection for the expected reason, so that an unrelated check cannot pass the test.
#[track_caller]
fn assert_rejected<T: std::fmt::Debug>(result: Result<T, NmrDspError>, reason: &str) {
    let error = result.expect_err(reason).to_string();
    assert!(error.contains(reason), "{error:?} lacks {reason:?}");
}

#[test]
fn sidecar_timeout_and_request_id_are_validated() {
    let input = butane(180.0).input();
    let config = ForwardNmr3DConfig::default();
    let with_timeout = |timeout_ms| External3dNmrSidecarConfig {
        timeout_ms,
        ..enabled_sidecar()
    };
    for ok in [1, 30_000, 300_000] {
        assert!(build_sidecar_request(&input, &config, &with_timeout(ok)).is_ok());
    }
    for bad in [0, 300_001, u64::MAX] {
        assert_rejected(
            build_sidecar_request(&input, &config, &with_timeout(bad)),
            "timeout_ms",
        );
        let outcome = predict_nmr_3d_with_sidecar(&input, &config, &with_timeout(bad), |_, _| {
            panic!("transport must not be called")
        })
        .expect("built-in report");
        assert!(outcome.sidecar_error.expect("error").contains("timeout_ms"));
    }
    let mut anonymous = sidecar_request();
    anonymous.request_id.clear();
    let shifts = r#"[{"atom_index":0,"nucleus":"13C","shift_ppm":20.0}]"#;
    let body = response_body(&anonymous, shifts);
    assert_rejected(
        parse_sidecar_response(body.as_bytes(), &anonymous, &enabled_sidecar()),
        "request_id",
    );
}

#[test]
fn sidecar_request_json_rejects_non_finite_numbers_and_encodes_every_solvent() {
    let good = sidecar_request();
    let check = |edit: &dyn Fn(&mut External3dNmrRequest, f64)| {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut bad = good.clone();
            edit(&mut bad, value);
            assert_rejected(bad.to_json(), "finite");
        }
    };
    check(&|r, v| r.temperature_k = v);
    check(&|r, v| r.conformers[0].boltzmann_weight = v);
    check(&|r, v| r.conformers[0].coordinates_angstrom[3][2] = v);
    for solvent in [
        Solvent::CdCl3,
        Solvent::DmsoD6,
        Solvent::Cd3Od,
        Solvent::D2O,
        Solvent::AcetoneD6,
        Solvent::C6D6,
        Solvent::Cd2Cl2,
        Solvent::Cd3Cn,
        Solvent::ThfD8,
        Solvent::DmfD7,
        Solvent::TolueneD8,
        Solvent::PyridineD5,
    ] {
        let mut request = good.clone();
        request.solvent = solvent;
        let json = request.to_json().expect("finite request");
        let parsed: External3dNmrRequest = serde_json::from_str(&json).expect("json");
        assert_eq!(parsed, request);
    }
}

#[test]
fn sidecar_couplings_must_join_two_requested_nuclei() {
    // Fluoromethanol-like graph: C0, then H1, H2, O3, F4.
    let input = star(
        "C",
        0,
        &[("H", 1, 0), ("H", 1, 0), ("O", 1, 0), ("F", 1, 0)],
    );
    let request = |nuclei: &[Nucleus3D]| {
        let config = ForwardNmr3DConfig {
            nuclei: nuclei.to_vec(),
            ..Default::default()
        };
        build_sidecar_request(&input, &config, &enabled_sidecar()).expect("request")
    };
    let parse = |request: &External3dNmrRequest, couplings: &str| {
        let shifts = r#"[{"atom_index":1,"nucleus":"1H","shift_ppm":5.0}]"#;
        let body = response_body(request, shifts);
        let body = format!("{},\"couplings\":{couplings}}}", &body[..body.len() - 1]);
        parse_sidecar_response(body.as_bytes(), request, &enabled_sidecar())
    };
    let pair =
        |a: &str, b: &str, j: &str| format!("{{\"atom_a\":{a},\"atom_b\":{b},\"j_hz\":{j}}}");

    let all = request(&Nucleus3D::ALL);
    // Accepted pairs come back in canonical order.
    let body = format!("[{},{}]", pair("4", "1", "47.5"), pair("2", "0", "150"));
    let r = parse(&all, &body).expect("valid");
    let pairs: Vec<_> = r.couplings.iter().map(|c| (c.atom_a, c.atom_b)).collect();
    assert_eq!(pairs, [(0, 2), (1, 4)]);
    assert!(parse(&all, "null").expect("valid").couplings.is_empty());

    for (a, b, why) in [
        ("1", "3", "spin-0 oxygen"),
        ("3", "1", "spin-0 oxygen first"),
    ] {
        let result = parse(&all, &format!("[{}]", pair(a, b, "5")));
        assert!(result.is_err(), "accepted: {why}");
        assert_rejected(result, "nucleus");
    }
    let protons = request(&[Nucleus3D::H1]);
    assert!(parse(&protons, &format!("[{}]", pair("1", "2", "-11"))).is_ok());
    for (a, b) in [("0", "1"), ("1", "4")] {
        assert_rejected(
            parse(&protons, &format!("[{}]", pair(a, b, "5"))),
            "nucleus",
        );
    }
    for (body, reason) in [
        (pair("1", "1", "5"), "repeated or degenerate"),
        (
            format!("{},{}", pair("1", "2", "5"), pair("2", "1", "5")),
            "repeated or degenerate",
        ),
        (
            format!("{},{}", pair("1", "2", "5"), pair("1", "2", "5")),
            "repeated or degenerate",
        ),
        (pair("1", "5", "5"), "atom_b"),
        (pair("-1", "2", "5"), "atom_a"),
        (pair("0.5", "2", "5"), "atom_a"),
        (pair("1", "2", "5000.1"), "implausible"),
        (pair("1", "2", "\"5\""), "implausible"),
        (pair("1", "2", "NaN"), "malformed JSON"),
        (pair("1", "2", "1e999"), "out of range"),
        ("{}".to_string(), "atom_a"),
    ] {
        assert_rejected(parse(&all, &format!("[{body}]")), reason);
    }
    assert_rejected(parse(&all, "{}"), "array");
    // Five atoms form ten pairs; the count is checked before any entry is read.
    let flood = ["null"; 11].join(",");
    assert_rejected(parse(&all, &format!("[{flood}]")), "11 couplings");
}

#[test]
fn sidecar_shift_count_is_bounded_before_entries_are_read() {
    let request = sidecar_request();
    let n = request.atoms.len();
    for count in [n + 1, 400_000] {
        let body = response_body(&request, &format!("[{}]", vec!["null"; count].join(",")));
        assert_rejected(
            parse_sidecar_response(body.as_bytes(), &request, &enabled_sidecar()),
            &format!("{count} shifts"),
        );
    }
}
