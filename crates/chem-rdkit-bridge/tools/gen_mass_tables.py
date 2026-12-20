#!/usr/bin/env python3
"""Generate crates/chem-rdkit-bridge/src/mass_data.rs from primary sources.

Inputs (download with tools/fetch_mass_sources.sh; SHA-256 is recorded in the output):
  * AME2020 atomic masses       https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt
    (M. Wang et al., Chinese Phys. C 45, 030003 (2021))
  * CIAAW standard atomic weights      https://www.ciaaw.org/atomic-weights.htm
    ("based on the Atomic Weights 2021 report"; Gd, Lu, Zr revised by CIAAW in 2024)
  * CIAAW abridged standard atomic weights  https://www.ciaaw.org/abridged-atomic-weights.htm
    (used ONLY for elements whose standard atomic weight is an interval, e.g. H, C, N,
    O, Cl, Br: the abridged value is the conventional single value, e.g. H 1.0080)
  * CIAAW isotopic compositions        https://www.ciaaw.org/isotopic-abundances.htm
    (used ONLY to pick the most abundant isotope of each element for monoisotopic mass)

Python standard library only. Run with -I.
Usage: gen_mass_tables.py <mass_1.mas20.txt> <atomic-weights.htm> <abridged.htm>
       <isotopic-abundances.htm> <out mass_data.rs>
"""
import hashlib
import html
import re
import sys
from decimal import Decimal


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def clean(cell):
    s = html.unescape(re.sub(r"<[^>]*>", "", cell))
    return s.replace("\xa0", "").replace(" ", "").strip()


def parse_number(s):
    """'4.002602(2)' -> '4.002602'; '1' -> '1'."""
    m = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)(?:\([0-9]+\))?", s)
    if not m:
        raise ValueError(f"cannot parse number {s!r}")
    return m.group(1)


def parse_standard_weights(path):
    text = open(path, encoding="utf-8", errors="replace").read()
    rows = re.findall(r"<tr><td>(\d+)</td><td>(\w+)</td><td>.*?</td><td>(.*?)</td>", text)
    out = {}
    for z, sym, val in rows:
        v = clean(val)
        if v in ("—", "-", "–", ""):
            out[int(z)] = (sym, None, False)
        elif v.startswith("["):
            out[int(z)] = (sym, None, True)  # interval -> conventional value from abridged table
        else:
            out[int(z)] = (sym, parse_number(v), False)
    if len(out) != 118:
        raise SystemExit(f"expected 118 elements in {path}, got {len(out)}")
    return out


def parse_abridged(path):
    text = open(path, encoding="utf-8", errors="replace").read()
    rows = re.findall(r"<tr><td>(\d+)</td><td>(\w+)</td><td>.*?</td><td>(.*?)</td>", text)
    out = {}
    for z, sym, val in rows:
        v = clean(val)
        m = re.match(r"([0-9]+(?:\.[0-9]+)?)", v)
        if m:
            out[int(z)] = m.group(1)
    return out


def parse_compositions(path):
    """-> {Z: [(A, midpoint abundance)]}"""
    text = open(path, encoding="utf-8", errors="replace").read()
    body = text[text.find("<tbody"):]
    comp = {}
    z = None
    # Split on </tr>: the CIAAW page omits the opening <tr> on some rows (e.g. Fe, Br).
    for tr in body.split("</tr>"):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, flags=re.S)
        if not cells:
            continue
        cells = [clean(c) for c in cells]
        if len(cells) >= 5 and cells[0].isdigit():
            z = int(cells[0])
            a, val = cells[3], cells[4]
        elif len(cells) >= 2 and z is not None:
            a, val = cells[0], cells[1]
        else:
            continue
        if not a.isdigit():
            continue
        if val.startswith("["):
            lo, hi = val.strip("[]").split(",")
            ab = (Decimal(lo) + Decimal(hi)) / 2
        else:
            ab = Decimal(parse_number(val))
        comp.setdefault(z, []).append((int(a), ab))
    return comp


def parse_ame2020(path):
    """-> {(Z, A): 'mass in u as exact decimal string'} for experimental (non-#) masses."""
    out = {}
    started = False
    for line in open(path, encoding="ascii", errors="replace"):
        if not started:
            if line.startswith("1N-Z"):
                started = True
            continue
        if len(line) < 123 or line[0] not in "0 ":
            continue
        try:
            z = int(line[9:14])
            a = int(line[14:19])
            whole = line[106:109].strip()
            frac = line[110:123].strip()
        except ValueError:
            continue
        if z == 0 or not whole or not frac or "#" in frac or "*" in frac:
            continue
        micro_u = Decimal(whole) * Decimal(1_000_000) + Decimal(frac)
        out[(z, a)] = format((micro_u / Decimal(1_000_000)).normalize(), "f")
    return out


def main(argv):
    if len(argv) != 6:
        raise SystemExit(__doc__)
    ame_p, saw_p, abr_p, iso_p, out_p = argv[1:]
    masses = parse_ame2020(ame_p)
    saw = parse_standard_weights(saw_p)
    abridged = parse_abridged(abr_p)
    comp = parse_compositions(iso_p)

    # Self-checks against values printed in the sources (fail loudly if parsing drifts).
    assert masses[(1, 1)] == "1.007825031898", masses[(1, 1)]
    assert masses[(6, 12)] == "12", masses[(6, 12)]
    assert saw[11][1] == "22.98976928", saw[11]
    assert saw[1][2] and abridged[1] == "1.0080", abridged.get(1)
    assert max(comp[17], key=lambda t: t[1])[0] == 35
    assert max(comp[35], key=lambda t: t[1])[0] == 79

    elems = []
    for z in range(1, 119):
        sym, val, interval = saw[z]
        if interval:
            val = abridged[z]
        mono_a = None
        if z in comp:
            mono_a = max(comp[z], key=lambda t: t[1])[0]
            if (z, mono_a) not in masses:
                raise SystemExit(f"no AME2020 mass for most abundant isotope {mono_a}{sym}")
        elems.append((z, sym, val, interval, mono_a))

    lines = []
    w = lines.append
    w("// @generated by crates/chem-rdkit-bridge/tools/gen_mass_tables.py -- DO NOT EDIT.")
    w("//")
    w("// Sources (SHA-256 of the exact files used):")
    w(f"//   AME2020 mass_1.mas20.txt                 {sha256(ame_p)}")
    w(f"//   CIAAW standard atomic weights (2021 report + 2024 Gd/Lu/Zr revision) {sha256(saw_p)}")
    w(f"//   CIAAW abridged standard atomic weights   {sha256(abr_p)}")
    w(f"//   CIAAW isotopic compositions              {sha256(iso_p)}")
    w("//")
    w("// ELEMENTS[z]: (symbol, standard/conventional atomic weight, weight-is-conventional-")
    w("// value-for-an-interval, mass number of the most abundant isotope).")
    w("// ISOTOPES: (Z, A, AME2020 atomic mass in u) for every experimentally measured nuclide,")
    w("// sorted by (Z, A). Values are copied digit-for-digit from the sources.")
    w("")
    w("pub(crate) type ElementRow = (&'static str, Option<f64>, bool, Option<u16>);")
    w("")
    w("pub(crate) static ELEMENTS: [ElementRow; 119] = [")
    w('    ("*", None, false, None), // Z = 0 (dummy / attachment point)')
    for z, sym, val, interval, mono_a in elems:
        v = f"Some({val})" if val is not None else "None"
        if val is not None and "." not in val:
            v = f"Some({val}.0)"
        m = f"Some({mono_a})" if mono_a is not None else "None"
        w(f'    ("{sym}", {v}, {str(interval).lower()}, {m}), // Z = {z}')
    w("];")
    w("")
    iso = sorted(masses.items())
    w(f"pub(crate) static ISOTOPES: [(u8, u16, f64); {len(iso)}] = [")
    for (z, a), m in iso:
        lit = m if "." in m else m + ".0"
        w(f"    ({z}, {a}, {lit}),")
    w("];")
    w("")
    with open(out_p, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"wrote {out_p}: {len(elems)} elements, {len(iso)} nuclides")


if __name__ == "__main__":
    main(sys.argv)
