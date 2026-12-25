#!/usr/bin/env python3
"""Reproduce ND1 base force-field conversions to LAMMPS metal units.

Derived from NanoEngineer-1 source and data, copyright 2005-2007 Nanorex, Inc.
Distributed under GPL-2.0-or-later; see LICENSE. No external dependencies.
"""
import argparse
import csv
import hashlib
import json
import math
import re
from itertools import combinations_with_replacement
from pathlib import Path

REV = "874e4c9f8a9190f093625b267f9767e19f82e6c4"
ROOT = Path(__file__).resolve().parent
AJ = 1e-18 / 1.602176634e-19
ZJ = AJ / 1000
KS = AJ / 100
YG = 0.602214076
PM = 0.01
ORDERS = {"-":"1", "=":"2", "+":"3", "@":"a", "#":"g"}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def jwrite(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def csvwrite(path, rows):
    require(bool(rows), f"No data for {path}")
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".15g") if isinstance(v, float) else v for k, v in row.items()})


def extract_static(upstream):
    """Read the actual ND1 source; fail if any expected fields are missing."""
    src = {name: (upstream/name).read_text(encoding="utf-8") for name in (
        "newtables.c", "part.c", "globals.c", "interpolate.c", "potential.c",
        "newtables.h", "stretch.py", "bend.py", "stretch.parms", "bending.parms")}
    entries = []
    for line, text in enumerate(src["newtables.c"].splitlines(), 1):
        m = re.match(r"\s*setElement\(\s*(\d+,.*?)\);", text)
        if not m:
            continue
        a = next(csv.reader([m.group(1)], skipinitialspace=True))
        require(len(a) == 13, f"element source line {line}")
        z, group, period, parent, symbol, name, mass, radius, eps, bonds, rcov, q, virt = [v.strip() for v in a]
        entries.append(dict(source_line=line, atomic_number=int(z), group=int(group), period=int(period),
            parent=None if parent=="NULL" else parent, symbol=symbol, name=name, mass_yg=mass,
            vdw_radius_A=radius, vdw_energy_input_zJ=eps, nominal_bond_count=int(bonds),
            covalent_radius_pm=rcov, charge_e=q, virtual=int(virt)))
    require(len(entries)==43, "Expected 43 static element/type entries")
    ntab=src["newtables.c"]
    d_entries = [dict(key=m.group(1), De_aJ=m.group(2), source_line=ntab[:m.start()].count("\n")+1)
                 for m in re.finditer(r'addDeTableEntry\("([^"]+)",\s*([\d.]+)\);',ntab)]
    require(len(d_entries)==9, "Expected 9 special fallback De entries")
    def constant(name, file, regex):
        m = re.search(regex,src[file])
        require(m is not None, f"Missing {name}")
        return dict(value=m.group(1), source=file, source_line=src[file][:m.start()].count("\n")+1)
    c = {
        "coulomb": constant("coulomb","globals.c",r"const double COULOMB = ([\d.]+);"),
        "sensitivity": constant("sensitivity","globals.c",r"const double MinElectrostaticSensitivity = ([\d.]+);"),
        "dielectric": constant("dielectric","globals.c",r"const double DielectricConstant = ([\d.]+);"),
        "vdw_cutoff_factor": constant("vdw_cutoff_factor","globals.c",r"VanDerWaalsCutoffFactor = ([\d.]+);"),
        "excessive_energy": constant("excessive_energy","globals.c",r"ExcessiveEnergyLevel = ([\d.]+);"),
        "double_torsion": constant("double_torsion","part.c",r"t->A = ([\d.]+); // XXX need to get actual value"),
        "aromatic_graphitic_torsion": constant("aromatic_graphitic_torsion","part.c",r"\n\s*t->A = (0\.04);"),
        "cumulene_amplitude_numerator": constant("cumulene","part.c",r"t->A = ([\d.]+) / \(\(double\)n\)"),
        "out_of_plane": constant("oop","part.c",r"\n\s*o->A = ([\d.]+); // This is for carbon"),
        "fallback_De": constant("fallback_De","newtables.c",r"return (0\.58);"),
    }
    return dict(upstream_revision=REV, elements=entries, constants=c, fallback_De_entries=d_entries,
        source_sha256={name:hashlib.sha256((upstream/name).read_bytes()).hexdigest() for name in src})


def parameter_rows(path):
    for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        label, rest = line.strip().split(None,1)
        params = dict(re.findall(r"(\w+)\s*=\s*(\S+)",rest))
        require(params and not re.sub(r"\w+\s*=\s*\S+","",rest).strip(), f"Malformed {path}:{i}")
        yield i,label,params


def inflection_pm(ks,r0,de):
    # stretch.py generator performs an increment after the threshold is met.
    r=r0
    while True:
        a=r*r-r0*r0
        f=a*a/r - 4e6*de*r0/ks
        r+=0.01
        if f>=0:
            return r


def make_bonds(path,z):
    rows=[]
    for line,label,p in parameter_rows(path):
        require(set(p)<= {"Ks","R0","De","Quality","Quadratic"} and {"Ks","R0","De"}<=set(p),f"Invalid bond {line}")
        a,b,c=re.fullmatch(r"(\w+)([-=+@#])(\w+)",label).groups()
        a,c=sorted((a,c),key=z.get)
        key=f"{a}-{ORDERS[b]}-{c}"
        ks,r0,de=map(float,(p["Ks"],p["R0"],p["De"]))
        beta=math.sqrt(ks/(2*de))/10
        require(min(ks,r0,de)>0, f"Nonpositive bond {line}")
        # Format exactly as ND1 stretch.py writes the generated C coefficients.
        rks=float(f"{ks:.2f}"); rr0=float(f"{r0*100:.2f}"); rde=float(f"{de:.4f}")
        rb=float(f"{beta:.4f}"); inf=float(f"{inflection_pm(ks,r0*100,de):.2f}")
        rows.append(dict(key=key,source_label=label,source_line=line,element1=a,bond_order=ORDERS[b],element2=c,
            quality=int(p.get("Quality",9)),quadratic=int(p.get("Quadratic",0)),
            source_Ks_N_per_m=p["Ks"],source_R0_A=p["R0"],source_De_aJ=p["De"],
            source_Ks_eV_per_A2=ks*KS,source_R0_metal_A=r0,source_De_eV=de*AJ,source_beta_per_A=beta,
            runtime_Ks_N_per_m=rks,runtime_R0_pm=rr0,runtime_De_aJ=rde,runtime_beta_per_pm=rb/100,
            runtime_Ks_eV_per_A2=rks*KS,runtime_R0_A=rr0/100,runtime_De_eV=rde*AJ,runtime_beta_per_A=rb,
            runtime_minimize_inflection_A=inf/100, runtime_table_min_A=rr0/200,
            runtime_dynamics_table_max_A=rr0*3/100))
    require(len(rows)==84 and len({r["key"] for r in rows})==84,"Unexpected bond coverage")
    return rows


def make_angles(path,z):
    rows=[]; seen=set()
    for line,label,p in parameter_rows(path):
        require(set(p)<= {"Ktheta","theta0","Quality","CenterHybridization"} and {"Ktheta","theta0"}<=set(p),f"Invalid bend {line}")
        a,b,c,d,e=re.fullmatch(r"(\w+)([-=+@#])(\w+)([-=+@#])(\w+)",label).groups()
        (a,b),(e,d)=sorted(((a,ORDERS[b]),(e,ORDERS[d])),key=lambda x:(z[x[0]],x[1]))
        h=p.get("CenterHybridization","sp3")
        key=f"{a}-{b}-{c}.{h}-{d}-{e}"
        k,t=float(p["Ktheta"]),float(p["theta0"])
        require(k>0 and t>0, f"Invalid angular value {line}")
        deg=math.degrees(t)
        # ND1 bend.py emits the first canonical row; retain all rows with active flag.
        active=key not in seen
        seen.add(key)
        status="review_above_180" if t>math.pi+1e-10 else ("roundoff_above_180" if t>math.pi else "ok")
        rows.append(dict(key=key,source_label=label,source_line=line,active=int(active),element1=a,
            bond_order1=b,center=c,center_hybridization=h,bond_order2=d,element2=e,quality=int(p.get("Quality",9)),
            source_Ktheta_aJ_per_rad2=p["Ktheta"],source_theta0_rad=p["theta0"],
            runtime_Ktheta_yJ_per_rad2=k*1e6,ND2_Ktheta_eV_per_rad2=k*AJ,
            lammps_harmonic_K_eV_per_rad2=k*AJ/2,theta0_rad=t,theta0_deg=deg,
            angle_status=status))
    require(len(rows)==1720 and len(seen)==1720, "Unexpected bend coverage")
    return rows


def make_elements(static):
    rows=[]
    for e in static["elements"]:
        z=e["atomic_number"]
        inp=float(e["vdw_energy_input_zJ"])
        eps=0.3+z*z/190 if inp<0 else inp
        # Negative values are a sentinel, not a negative physical epsilon.
        rows.append(dict(symbol=e["symbol"],name=e["name"],atomic_number=z,group=e["group"],period=e["period"],
            parent=e["parent"] or "",type_class="element" if 1<=z<=54 else ("singlet" if z==0 else "category"),
            source_line=e["source_line"],virtual=e["virtual"],source_mass_yg=e["mass_yg"],
            mass_g_per_mol=float(e["mass_yg"])*YG,source_vdw_radius_A=e["vdw_radius_A"],
            vdw_radius_A=float(e["vdw_radius_A"]),source_vdw_energy_input_zJ=e["vdw_energy_input_zJ"],
            runtime_vdw_energy_zJ=eps,vdw_energy_eV=eps*ZJ,
            vdw_energy_origin="ND1_generated_Z_formula" if inp<0 else "ND1_explicit",
            nominal_bond_count=e["nominal_bond_count"],source_covalent_radius_pm=e["covalent_radius_pm"],
            covalent_radius_A=float(e["covalent_radius_pm"])*PM,source_charge_e=e["charge_e"],charge_e=float(e["charge_e"])))
    return rows


def make_vdw(elements, static):
    s=float(static["constants"]["vdw_cutoff_factor"]["value"])
    rows=[]
    # All nonzero-radius types, including the X construction singlet separately flagged.
    real=sorted((r for r in elements if r["vdw_radius_A"]>0),key=lambda r:r["atomic_number"])
    for x,y in combinations_with_replacement(real,2):
        radius=x["vdw_radius_A"]+y["vdw_radius_A"]
        eps=(x["runtime_vdw_energy_zJ"]+y["runtime_vdw_energy_zJ"])/2
        metal=eps*ZJ
        rows.append(dict(key=f'{x["symbol"]}~{y["symbol"]}',element1=x["symbol"],element2=y["symbol"],
           pair_class="physical_elements" if x["type_class"]==y["type_class"]=="element" else "contains_singlet",
           parameter_origin="ND1_generated_arithmetic_mix",
           includes_generated_epsilon=int("generated" in x["vdw_energy_origin"] or "generated" in y["vdw_energy_origin"]),
           source_pair_radius_pm=radius*100,source_pair_epsilon_zJ=eps,
           radius_A=radius,epsilon_eV=metal,cutoff_start_A=radius,cutoff_end_A=s*radius,
           nd1_table_min_A=0.4*radius,buckingham_A_eV=2.48e5*metal,
           buckingham_rho_A=radius/12.5,buckingham_C_eV_A6=1.924*metal*radius**6))
    require(len(rows)==861,"Unexpected nonbonded coverage")
    return rows


def make_constants(static):
    c=static["constants"]
    v=lambda key:float(c[key]["value"])
    return {
      "units":"metal", "upstream_revision":REV,
      "conversion_factors":{"aJ_to_eV":AJ,"zJ_to_eV":ZJ,"yJ_to_eV":AJ/1e6,
        "pm_to_A":PM,"N_per_m_to_eV_per_A2":KS,"pN_to_eV_per_A":AJ/1e4,
        "aJ_per_pm2_to_eV_per_A2":AJ/PM**2,"aJ_pm_to_eV_A":AJ*PM,
        "yg_to_g_per_mol":YG,"s_to_ps":1e12,"rad_to_deg":180/math.pi},
      "torsion":{"equation":"E = A*(1-cos(2*theta))","source":"part.c:480-512; potential.c:433-470",
        "double":{"A_aJ":v("double_torsion"),"A_eV":v("double_torsion")*AJ},
        "aromatic_graphitic":{"A_aJ":v("aromatic_graphitic_torsion"),"A_eV":v("aromatic_graphitic_torsion")*AJ},
        "other":{"A_aJ":0,"A_eV":0},"qualification":"hardcoded carbon-based approximation, per generated torsion; no standard single-bond torsion"},
      "cumulene":{"amplitude_numerator_aJ":v("cumulene_amplitude_numerator"),
        "amplitude_numerator_eV":v("cumulene_amplitude_numerator")*AJ,"divide_by":"number_of_double_bonds",
        "status":"allocated by part.c but not evaluated in calculatePotential or calculateGradient; do not activate"},
      "out_of_plane":{"A_aJ_per_pm2":v("out_of_plane"),"A_eV_per_A2":v("out_of_plane")*AJ/PM**2,
        "equation":"E = 0.5*A*d^2, d is signed distance of central atom from plane of three neighbors",
        "source":"part.c:615-666; potential.c:701-858",
        "qualification":"sp2/sp2_g with three bonds; graphene-derived approximation; ND1 energy and force scaling appear inconsistent (factor 1000). Converted from energy equation; requires gradient qualification."},
      "vdw":{"equation":"epsilon*(2.48e5*exp(-12.5*r/R) - 1.924*(r/R)^(-6))",
        "switch":"S=(1-((r-r_start)/(r_end-r_start))^4)^4 in transition; 1 below start, 0 above end",
        "cutoff_factor":v("vdw_cutoff_factor"),"radius_mixing":"sum of atomic radii",
        "epsilon_mixing":"arithmetic mean","epsilon_fallback_zJ":"0.3 + Z^2/190",
        "source":"newtables.c:455-514,581-583; interpolate.c:378-522"},
      "electrostatics":{"coulomb_aJ_pm_per_e2":v("coulomb"),"coulomb_eV_A_per_e2":v("coulomb")*AJ*PM,
        "dielectric":v("dielectric"),"effective_coulomb_eV_A_per_e2":v("coulomb")*AJ*PM/v("dielectric"),
        "minimum_sensitivity_aJ":v("sensitivity"),"minimum_sensitivity_eV":v("sensitivity")*AJ,
        "cutoff_start_fraction":0.9,"equation":"E=k/r, k=Coulomb*q1*q2/dielectric, then ND1 smooth switch",
        "status":"all base element charges zero; no active electrostatic pairs. Source uses signed k for default cutoff, but neighbor search uses absolute value; qualify nonzero charges/overrides before implementation.",
        "source":"globals.c:125-129; newtables.c:518-559; part.c:1156-1157,1248-1250"},
      "fallback_dissociation":{"default_aJ":v("fallback_De"),"default_eV":v("fallback_De")*AJ,
        "special_entries":[dict(**r,De_eV=float(r["De_aJ"])*AJ) for r in static["fallback_De_entries"]],
        "status":"fallback inputs only, not measured bond coefficients; do not silently generate missing bonds"},
      "interpolation":{"ND1_intervals":150,"excessive_energy_aJ":v("excessive_energy"),
        "excessive_energy_eV":v("excessive_energy")*AJ,"bond_finite_diff_step_A":0.0001,
        "status":"ND1 cubic interpolation and minimization tail not yet implemented in LAMMPS"},
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract-from",type=Path,help="Optional pinned ND1 sim/src folder; regenerate static original metadata")
    parser.add_argument("--root",type=Path,default=ROOT)
    opts=parser.parse_args()
    root=opts.root; source=root; out=root
    out.mkdir(parents=True,exist_ok=True)
    if opts.extract_from:
        s=extract_static(opts.extract_from)
        jwrite(source/"static.json",s)
    else:
        s=json.loads((source/"static.json").read_text())
    for name in ("stretch.parms","bending.parms"):
        require(hashlib.sha256((source/name).read_bytes()).hexdigest()==s["source_sha256"][name], f"Source hash mismatch: {name}")
    z={e["symbol"]:e["atomic_number"] for e in s["elements"]}
    bonds=make_bonds(source/"stretch.parms",z)
    angles=make_angles(source/"bending.parms",z)
    elements=make_elements(s)
    vdw=make_vdw(elements,s)
    for name,rows in (("bonds",bonds),("angles",angles),("elements",elements),("vdw_pairs",vdw)):
        csvwrite(out/(name+".csv"),rows)
    jwrite(out/"constants.json",make_constants(s))
    print(f"Converted {len(bonds)} bonds, {len(angles)} angles, {len(elements)} element/type entries, {len(vdw)} vdW pairs.")

if __name__=="__main__":
    main()
