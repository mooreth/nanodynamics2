#!/usr/bin/env python3
"""Build neutral, fixed-topology ND2 inputs for nonperiodic LAMMPS models.
SPDX-License-Identifier: GPL-2.0-or-later
"""

import argparse, csv, hashlib, json, re, tempfile
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.spatial import cKDTree

N = 24001
ROOT = Path(__file__).resolve().parent
SECTIONS = ("Masses", "Atoms", "Bonds", "Angles", "Dihedrals", "Impropers")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_db(folder, name, key="key"):
    with (folder / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return {row[key]: row for row in csv.DictReader(f)}


def edge(i, j):
    return (min(i, j), max(i, j))


def lookup(db, k, r, where):
    matches = {v for v in (k, r) if v in db}
    require(len(matches) == 1, f"{where}: missing or ambiguous parameter {k} / {r}")
    return matches.pop()


def bond_energy(r, p):
    R = float(p["runtime_R0_A"])
    K = float(p["runtime_Ks_eV_per_A2"])
    D = float(p["runtime_De_eV"])
    B = float(p["runtime_beta_per_A"])
    r = np.asarray(r)
    return np.where(
        r < R,
        D * np.expm1(-B * (r - R)) ** 2,
        -D * np.expm1(-K * R * (r - R) ** 2 / (2 * D * r)),
    )


def bond_spline(p):
    # ND1 uses 150 uniform r intervals, with finite difference endpoint derivatives.
    # Limit to ND1 minimization interval; do not implement suspect out-of-range cubic.
    lo = float(p["runtime_table_min_A"])
    hi = float(p["runtime_minimize_inflection_A"])
    r = np.linspace(lo, hi, 151)
    h = 0.0001
    return (
        CubicHermiteSpline(
            r,
            bond_energy(r, p),
            (bond_energy(r + h / 2, p) - bond_energy(r - h / 2, p)) / h,
            extrapolate=False,
        ),
        lo,
        hi,
    )


def vdw_energy_gradient(r, p):
    R = float(p["radius_A"])
    e = float(p["epsilon_eV"])
    s = float(p["cutoff_start_A"])
    t = float(p["cutoff_end_A"])
    r = np.asarray(r)
    q = r / R
    base = e * (2.48e5 * np.exp(-12.5 * q) - 1.924 * q**-6)
    der = e * (-2.48e5 * 12.5 * np.exp(-12.5 * q) + 6 * 1.924 * q**-7) / R
    u = np.clip((r - s) / (t - s), 0, 1)
    S = (1 - u**4) ** 4
    Sp = -16 * u**3 * (1 - u**4) ** 3 / (t - s)
    return base * S, der * S + base * Sp


def vdw_spline(p):
    lo = float(p["nd1_table_min_A"])
    hi = float(p["cutoff_end_A"])
    r = np.linspace(lo, hi, 151)
    E, G = vdw_energy_gradient(r, p)
    return CubicHermiteSpline(r, E, G, extrapolate=False), lo, hi


def write_table(path, sections, n, rsq=False):
    with path.open("w") as f:
        f.write(
            "# DATE: 2026-12-25 UNITS: metal\n# ND2 resampling of ND1's 150-interval cubic Hermite interpolation. E=eV, F=-dE/dr=eV/Angstrom.\n"
        )
        for name, spl, lo, hi, eq in sections:
            r = (
                np.sqrt(np.linspace(lo * lo, hi * hi, n))
                if rsq
                else np.linspace(lo, hi, n)
            )
            # Set endpoints exactly to avoid floating-point extrapolation outside interval.
            r[0] = lo
            r[-1] = hi
            E = spl(r)
            F = -spl(r, 1)
            require(
                np.all(np.isfinite(E)) and np.all(np.isfinite(F)),
                "Nonfinite table " + name,
            )
            header = f"N {n} RSQ {lo:.15g} {hi:.15g}" if rsq else f"N {n} EQ {eq:.15g}"
            f.write(f"\n{name}\n{header}\n\n")
            for j, (x, u, v) in enumerate(zip(r, E, F), 1):
                f.write(f"{j} {x:.15g} {u:.15g} {v:.15g}\n")


def parse_full(lines):
    rows = {k: [] for k in SECTIONS}
    counts = {}
    current = None
    for no, line in enumerate(lines[1:], 2):
        raw, _, comment = line.partition("#")
        s = raw.strip()
        if not s:
            continue
        if s in rows:
            require(not rows[s], f"Repeated section {s}")
            current = s
            if s == "Atoms":
                require(
                    not comment.strip() or comment.split()[0] == "full",
                    "Expected Atoms # full",
                )
            continue
        if current is None:
            m = re.fullmatch(r"(\d+)\s+(.+)", s)
            if m and m[2] in [k.lower() for k in SECTIONS[1:]] + [
                k.lower() + " types"
                for k in ("Atom", "Bond", "Angle", "Dihedral", "Improper")
            ]:
                counts[m[2]] = int(m[1])
            elif not re.search(r"([xyz])lo\s+\1hi$", s):
                raise ValueError(f"Unsupported header on line {no}: {s}")
            continue
        f = s.split()
        require(f[0].isdigit(), f"Unsupported section or data on line {no}: {s}")
        size = dict(Masses=2, Atoms=7, Bonds=4, Angles=5, Dihedrals=6, Impropers=6)[
            current
        ]
        if current == "Atoms" and len(f) == 10:
            require(
                list(map(int, f[7:])) == [0] * 3, "Periodic image flags unsupported"
            )
            f = f[:7]
        require(len(f) == size, f"Invalid {current} line {no}")
        rows[current].append((f, comment.strip()))
    for k in SECTIONS[1:]:
        require(len(rows[k]) == counts.get(k.lower(), 0), f"{k} count mismatch")
        ids = [int(f[0]) for f, _ in rows[k]]
        require(
            len(ids) == len(set(ids)) and all(i > 0 for i in ids),
            f"Duplicate or invalid {k} ID",
        )
        col = 2 if k == "Atoms" else 1
        used = {int(f[col]) for f, _ in rows[k]}
        require(
            used == set(range(1, counts.get(k[:-1].lower() + " types", 0) + 1)),
            f"Unused or inconsistent {k} types",
        )
    return rows


def parse_pdb(lines, elements):
    # PDB connectivity is explicit. Never infer bonds from spatial proximity.
    atoms = {}
    links = set()
    types = {}
    rows = {k: [] for k in SECTIONS}
    for line in lines:
        rec = line[:6].strip()
        require(
            rec not in ("MODEL", "CRYST1"),
            "Expected a single nonperiodic PDB without MODEL or CRYST1",
        )
        if rec in ("ATOM", "HETATM"):
            i = int(line[6:11])
            el = line[76:78].strip().capitalize()
            require(
                i > 0
                and i not in atoms
                and el in elements
                and not line[16].strip()
                and not line[78:80].strip(),
                f"Unsupported PDB atom {i}",
            )
            t = types.setdefault(el, len(types) + 1)
            atoms[i] = (
                [str(i), "0", str(t), "0"]
                + [line[k : k + 8].strip() for k in (30, 38, 46)],
                el,
            )
        if rec == "CONECT":
            ids = [
                int(line[k : k + 5])
                for k in range(6, len(line), 5)
                if line[k : k + 5].strip()
            ]
            require(
                ids and len(set(ids)) == len(ids),
                "Repeated PDB neighbor or self bond; use full data with explicit orders",
            )
            links.update(edge(ids[0], j) for j in ids[1:])
    require(links, "PDB requires CONECT records")
    rows["Masses"] = [
        ([str(t), elements[e]["mass_g_per_mol"]], e) for e, t in types.items()
    ]
    rows["Atoms"] = list(atoms.values())
    adj = defaultdict(set)
    for i, j in sorted(links):
        require(i in atoms and j in atoms, f"Missing CONECT endpoint {i},{j}")
        adj[i].add(j)
        adj[j].add(i)
    for k, items in [
        ("Bonds", sorted(links)),
        (
            "Angles",
            (
                (i, j, l)
                for j in sorted(adj)
                for i, l in combinations(sorted(adj[j]), 2)
            ),
        ),
    ]:
        labels = {}
        for n, item in enumerate(items, 1):
            chem = tuple(atoms[i][1] for i in item)
            t = labels.setdefault(min(chem, chem[::-1]), len(labels) + 1)
            rows[k].append((list(map(str, (n, t, *item))), ""))
    return rows


def identify(rows, db, overrides):
    types = {}
    symbols = {
        k: float(v["mass_g_per_mol"])
        for k, v in db.items()
        if v["type_class"] == "element"
    }
    for (t, m), note in rows["Masses"]:
        t = int(t)
        m = float(m)
        require(
            t > 0 and t not in types and np.isfinite(m) and m > 0,
            f"Invalid mass for type {t}",
        )
        labels = note.split()
        label = labels[0] if labels and labels[0] in symbols else None
        candidates = [
            e for e, v in symbols.items() if abs(m - v) <= max(0.04, 0.002 * v)
        ]
        el = overrides.get(
            t, label or (candidates[0] if len(candidates) == 1 else None)
        )
        require(
            el in symbols
            and (not label or el == label)
            and (t in overrides or el in candidates),
            f"Type {t}: check element label, mass {m} or supply elements override",
        )
        types[t] = el
    require(set(overrides) <= set(types), "Unknown type in elements override")
    return dict(sorted(types.items()))


def assign(rows, folder, opts, db):
    el = identify(rows, db, opts.get("elements", {}))
    atom = {}
    pos = {}
    adj = defaultdict(set)
    for f, note in rows["Atoms"]:
        i, m, t = map(int, f[:3])
        require(
            m >= 0 and t in el and float(f[3]) == 0,
            f"Atom {i}: invalid molecule/type or nonzero charge",
        )
        if note in db and db[note]["type_class"] == "element":
            require(note == el[t], f"Atom {i} label {note} conflicts with type {t}")
        atom[i] = t
        pos[i] = np.array(f[4:], float)
        require(np.isfinite(pos[i]).all(), f"Atom {i}: nonfinite coordinates")
    require(
        sorted(el) == list(range(1, len(el) + 1)), "Atom types must be numbered from 1"
    )
    require(
        atom and set(atom.values()) == set(el), "Missing atoms or inconsistent Masses"
    )
    for k in ("Dihedrals", "Impropers"):
        for f, _ in rows[k]:
            ids = set(map(int, f[2:]))
            require(len(ids) == 4 and ids <= atom.keys(), f"Invalid {k} ID {f[0]}")
    bdb = read_db(folder, "bonds")
    adb = read_db(folder, "angles")
    pdb = read_db(folder, "vdw_pairs")
    bonds = {}
    angles = {}
    pairs = {}
    orders = {}
    hyb = {}

    def bind(mapping, t, key, where):
        require(
            mapping.setdefault(t, key) == key,
            f"{where}: type {t} mixes {mapping[t]} and {key}; split this type in the source",
        )

    for f, _ in rows["Bonds"]:
        n, t, i, j = map(int, f)
        loc = f"Bond {n}, atoms {i},{j}"
        require(
            i in atom and j in atom and i != j and j not in adj[i],
            loc + ": invalid or duplicate",
        )
        x, y = el[atom[i]], el[atom[j]]
        o = str(opts.get("bond_orders", {}).get(t, "1"))
        require(o in ("1", "2", "3"), loc + ": unsupported bond order")
        key = lookup(bdb, f"{x}-{o}-{y}", f"{y}-{o}-{x}", loc)
        p = bdb[key]
        require(p["quadratic"] == "0", loc + ": quadratic bond unsupported")
        dist = np.linalg.norm(pos[i] - pos[j])
        require(
            float(p["runtime_table_min_A"])
            <= dist
            <= float(p["runtime_minimize_inflection_A"]),
            f"{loc}: {key} at {dist:.6g} A outside bond table",
        )
        bind(bonds, t, key, loc)
        orders[edge(i, j)] = o
        adj[i].add(j)
        adj[j].add(i)
    require(
        bonds and opts.get("bond_orders", {}).keys() <= bonds.keys(),
        "No bonds or unknown bond type override",
    )
    require(
        opts.get("hybridization", {}).keys() <= atom.keys(),
        "Unknown atom in hybridization override",
    )
    expected = set()
    for i, t in atom.items():
        x = el[t]
        ns = adj[i]
        total = sum(int(orders[edge(i, j)]) for j in ns)
        val = int(db[x]["nominal_bond_count"])
        require(
            total == val and total > 0,
            f"Atom {i} {x}: order sum {total}, expected {val}. Check topology and bond_orders.",
        )
        if len(ns) < 2:
            require(
                i not in opts.get("hybridization", {}),
                f"Atom {i} is not an angle center",
            )
            continue
        h = opts.get("hybridization", {}).get(i)
        if h is None:
            if x in {"C", "Si"}:
                h = {4: "sp3", 3: "sp2", 2: "sp"}.get(len(ns))
            elif x in {"N", "O", "S", "P"} and total == len(ns):
                h = "sp3"
        require(
            h in {"sp3", "sp2", "sp"}, f"Atom {i} {x}: specify hybridization explicitly"
        )
        require(
            len(ns) <= {"sp3": 4, "sp2": 3, "sp": 2}[h],
            f"Atom {i}: incompatible hybridization",
        )
        hyb[i] = h
        expected.update((a, i, b) for a, b in combinations(sorted(ns), 2))
    for f, _ in rows["Angles"]:
        n, t, i, j, k = map(int, f)
        loc = f"Angle {n}, atoms {i},{j},{k}"
        triple = (min(i, k), j, max(i, k))
        require(triple in expected, loc + ": duplicate or not in bond graph")
        expected.remove(triple)
        x, y, z = (el[atom[v]] for v in (i, j, k))
        a, b = orders[edge(i, j)], orders[edge(j, k)]
        center = y + "." + hyb[j]
        key = lookup(adb, f"{x}-{a}-{center}-{b}-{z}", f"{z}-{b}-{center}-{a}-{x}", loc)
        require(
            adb[key]["active"] == "1" and adb[key]["angle_status"] == "ok",
            loc + ": inactive angle " + key,
        )
        bind(angles, t, key, loc)
    if expected:
        raise ValueError(f"Missing {len(expected)} angles, including {min(expected)}")
    for i, j in combinations_with_replacement(el, 2):
        x, y = el[i], el[j]
        pairs[i, j] = lookup(pdb, x + "~" + y, y + "~" + x, f"Pair {i},{j}")
    # Check only spatial neighbors within the largest lower table bound.
    ids = list(atom)
    xyz = np.array([pos[i] for i in ids])
    limits = {ij: float(pdb[k]["nd1_table_min_A"]) for ij, k in pairs.items()}
    for u, v in cKDTree(xyz).query_pairs(max(limits.values()), output_type="ndarray"):
        i, j = ids[u], ids[v]
        if j in adj[i] or not adj[i].isdisjoint(adj[j]):
            continue
        r = np.linalg.norm(pos[i] - pos[j])
        require(
            r >= limits[edge(atom[i], atom[j])],
            f"Atoms {i},{j}: nonbonded distance {r:.6g} A below table",
        )
    return el, bonds, angles, pairs, hyb, xyz, bdb, adb, pdb


def write_data(path, rows, el, xyz):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        print("ND2 nonperiodic structure | metal units\n", file=f)
        for k in SECTIONS[1:]:
            print(len(rows[k]), k.lower(), file=f)
        for k in SECTIONS[1:]:
            if rows[k]:
                col = 2 if k == "Atoms" else 1
                print(
                    len({int(a[col]) for a, _ in rows[k]}),
                    k[:-1].lower(),
                    "types",
                    file=f,
                )
        for axis, lo, hi in zip("xyz", xyz.min(0) - 15, xyz.max(0) + 15):
            print(f"{lo:.12f} {hi:.12f} {axis}lo {axis}hi", file=f)
        for k in SECTIONS:
            if rows[k]:
                print("\n" + k + (" # full" if k == "Atoms" else "") + "\n", file=f)
                for fields, _ in rows[k]:
                    line = " ".join(fields)
                    if k in ("Masses", "Atoms"):
                        line += " # " + el[int(fields[0 if k == "Masses" else 2])]
                    print(line, file=f)


def build(args, out):
    folder = args.parameters
    db = read_db(folder, "elements", "symbol")
    opts = {}
    if args.overrides:
        raw = json.loads(args.overrides.read_text(encoding="utf-8-sig"))
        require(isinstance(raw, dict), "Overrides must be a JSON object")
        for k, m in raw.items():
            require(
                k in ("elements", "bond_orders", "hybridization")
                and isinstance(m, dict),
                "Invalid override " + k,
            )
            opts[k] = {int(t): v for t, v in m.items()}
    data = args.input.read_bytes()
    lines = data.decode("utf-8-sig").splitlines()
    is_pdb = args.input.suffix.lower() == ".pdb"
    rows = parse_pdb(lines, db) if is_pdb else parse_full(lines)
    el, bonds, angles, pairs, hyb, xyz, bdb, adb, pdb = assign(rows, folder, opts, db)
    report = dict(
        source=args.input.name,
        sha256=hashlib.sha256(data).hexdigest(),
        counts={k: len(rows[k]) for k in SECTIONS[1:]},
        elements=el,
        bonds=bonds,
        angles=angles,
        pairs={str(k): v for k, v in pairs.items()},
        hybridization_counts=dict(Counter(hyb.values())),
        overrides=opts,
        units="metal",
        generated_from_pdb=is_pdb,
        assumptions="Neutral nominal valence; default single bonds; sp3 for saturated C Si N O S P centers. No torsion, improper or electrostatic energy.",
        database_sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(folder.glob("*.csv"))
        },
    )
    print(report["assumptions"])
    print(report["counts"])
    print("Atom types:", el)
    print(f"{len(bonds)} bond, {len(angles)} angle, {len(pairs)} pair types mapped.")
    if is_pdb:
        print("PDB serials retained. Do not mix with jigs from a separate export.")
    if args.check:
        return
    write_data(out / "model.data", rows, el, xyz)
    write_table(
        out / "nd2_bond.table",
        [
            (f"B{t}", *bond_spline(bdb[k]), float(bdb[k]["runtime_R0_A"]))
            for t, k in bonds.items()
        ],
        N,
    )
    write_table(
        out / "nd2_pair.table",
        [(f"P{i}_{j}", *vdw_spline(pdb[k]), None) for (i, j), k in pairs.items()],
        N,
        True,
    )
    s = f"units metal\natom_style full\nboundary f f f\nread_data model.data\nbond_style table spline {N}\n"
    for t, k in bonds.items():
        s += f"bond_coeff {t} nd2_bond.table B{t} # {k}\n"
    if angles:
        s += "angle_style harmonic\n"
        for t, k in angles.items():
            p = adb[k]
            s += f'angle_coeff {t} {p["lammps_harmonic_K_eV_per_rad2"]} {p["theta0_deg"]} # {k}\n'
    for style in ("dihedral", "improper"):
        if rows[style.capitalize() + "s"]:
            s += f"{style}_style zero\n{style}_coeff *\n"
    s += f"special_bonds lj/coul 0 0 1\npair_style table spline {N}\n"
    for (i, j), k in pairs.items():
        s += f'pair_coeff {i} {j} nd2_pair.table P{i}_{j} {pdb[k]["cutoff_end_A"]} # {k}\n'
    s += "neighbor 1.0 bin\nneigh_modify every 1 delay 0 check yes\n"
    (out / "model.nd2").write_text(s, encoding="ascii")
    (out / "parameter_mapping.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="SAMSON full-style data or PDB with CONECT"
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="new folder (default INPUTSTEM_nd2 beside input)",
    )
    parser.add_argument("--parameters", type=Path, default=(ROOT / "parameters" if (ROOT / "parameters").is_dir() else ROOT.parent))
    parser.add_argument(
        "--overrides", type=Path, help="JSON with elements, bond_orders, hybridization"
    )
    parser.add_argument(
        "--check", action="store_true", help="validate without writing files"
    )
    args = parser.parse_args()
    target = args.output or args.input.with_name(args.input.stem + "_nd2")
    try:
        if args.check:
            build(args, None)
            return
        require(
            not target.exists(),
            f"{target} exists. Choose a fresh output directory with -o.",
        )
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
            out = Path(tmp) / "result"
            out.mkdir()
            build(args, out)
            out.rename(target)
        print("Created", target.resolve())
    except (ValueError, OSError, KeyError, TypeError, OverflowError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
