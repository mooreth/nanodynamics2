#!/usr/bin/env python3
"""Build the C/H all-sp3 ND2 diamond validation case from the SAMSON export.
Source: NanoEngineer-1 (ND1), Nanorex, Inc., revision 874e4c9.
ND1-derived parameters and interpolation method under GPL-2.0-or-later.
"""
import argparse, csv, json, math, re
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
ROOT=Path(__file__).resolve().parent
SECTIONS=("Masses","Atoms","Bonds","Angles","Dihedrals","Impropers")
BKEY={1:"C-1-C",2:"H-1-C"}
AKEY={1:"C-1-C.sp3-1-C",2:"H-1-C.sp3-1-C",3:"H-1-C.sp3-1-H"}
PKEY={(1,1):"C~C",(1,2):"H~C",(2,2):"H~H"}
BLABEL={1:"CC",2:"CH"}
PLABEL={(1,1):"CC",(1,2):"CH",(2,2):"HH"}
def load_csv(name):
    with (ROOT/"parameters"/(name+".csv")).open() as f:
        return {r["key"]:r for r in csv.DictReader(f)}
def parse_data(path):
    lines=path.read_text().splitlines()
    sections={s:[] for s in SECTIONS}
    cur=None
    for l in lines:
        s=l.split("#")[0].strip()
        if s in sections:
            cur=s
        elif cur and s:
            sections[cur].append(s.split())
    return lines,sections
def topology(sections):
    atoms=sorted(sections["Atoms"],key=lambda x:int(x[0]))
    ids=np.array([int(x[0]) for x in atoms])
    assert np.array_equal(ids,np.arange(1,len(ids)+1))
    types=np.array([int(x[2]) for x in atoms])
    X=np.array([list(map(float,x[4:7])) for x in atoms])
    assert set(types)=={1,2}
    assert all(float(a[3])==0 for a in atoms)
    adj=[set() for a in atoms]
    bonds=np.array([[int(r[1]),int(r[2])-1,int(r[3])-1] for r in sections["Bonds"]])
    angles=np.array([[int(r[1]),int(r[2])-1,int(r[3])-1,int(r[4])-1] for r in sections["Angles"]])
    for typ,i,j in bonds:
        assert i!=j and j not in adj[i]
        assert typ==(1 if types[i]==types[j]==1 else 2)
        adj[i].add(j);adj[j].add(i)
    assert all(len(adj[i])==(4 if t==1 else 1) for i,t in enumerate(types))
    assert len(bonds)==715 and len(angles)==1872
    expected={(min(i,k),j,max(i,k)) for j,ns in enumerate(adj) for i,k in combinations(ns,2)}
    present={(min(i,k),j,max(i,k)) for t,i,j,k in angles}
    assert len(present)==len(angles) and expected==present
    for t,i,j,k in angles:
        assert types[j]==1 and t==int(types[i]+types[k]-1)
    excluded={tuple(sorted((i,j))) for i,neighbors in enumerate(adj) for j in neighbors}
    excluded|={tuple(sorted((i,k))) for ns in adj for i,k in combinations(ns,2)}
    pairs=np.array([(i,j) for i,j in combinations(range(len(X)),2) if (i,j) not in excluded])
    return X,types,bonds,angles,pairs
def bond_parameters():
    db=load_csv("bonds")
    return {t:db[k] for t,k in BKEY.items()}
def pair_parameters():
    db=load_csv("vdw_pairs")
    return {t:db[k] for t,k in PKEY.items()}
def angle_parameters():
    db=load_csv("angles")
    return {t:db[k] for t,k in AKEY.items()}
def bond_energy(r,p):
    R=float(p["runtime_R0_A"]); K=float(p["runtime_Ks_eV_per_A2"]); D=float(p["runtime_De_eV"]); B=float(p["runtime_beta_per_A"])
    r=np.asarray(r)
    return np.where(r<R,D*np.expm1(-B*(r-R))**2,-D*np.expm1(-K*R*(r-R)**2/(2*D*r)))
def bond_spline(p):
    # ND1 uses 150 uniform r intervals, with finite difference endpoint derivatives.
    # Limit to ND1 minimization interval; do not implement suspect out-of-range cubic.
    lo=float(p["runtime_table_min_A"]); hi=float(p["runtime_minimize_inflection_A"])
    r=np.linspace(lo,hi,151); h=.0001
    return CubicHermiteSpline(r,bond_energy(r,p),(bond_energy(r+h/2,p)-bond_energy(r-h/2,p))/h,extrapolate=False),lo,hi
def vdw_energy_gradient(r,p):
    R=float(p["radius_A"]); e=float(p["epsilon_eV"]); s=float(p["cutoff_start_A"]); t=float(p["cutoff_end_A"])
    r=np.asarray(r); q=r/R; base=e*(2.48e5*np.exp(-12.5*q)-1.924*q**-6)
    der=e*(-2.48e5*12.5*np.exp(-12.5*q)+6*1.924*q**-7)/R
    u=np.clip((r-s)/(t-s),0,1); S=(1-u**4)**4
    Sp=-16*u**3*(1-u**4)**3/(t-s)
    return base*S, der*S+base*Sp
def vdw_spline(p):
    lo=float(p["nd1_table_min_A"]);hi=float(p["cutoff_end_A"])
    r=np.linspace(lo,hi,151); E,G=vdw_energy_gradient(r,p)
    return CubicHermiteSpline(r,E,G,extrapolate=False),lo,hi
def write_table(path,sections,n,rsq=False):
    with path.open("w") as f:
        f.write("# DATE: 2026-12-25 UNITS: metal\n# ND2 resampling of ND1's 150-interval cubic Hermite interpolation. E=eV, F=-dE/dr=eV/Angstrom.\n")
        for name,spl,lo,hi,eq in sections:
            r=np.sqrt(np.linspace(lo*lo,hi*hi,n)) if rsq else np.linspace(lo,hi,n)
            # Set endpoints exactly to avoid floating-point extrapolation outside interval.
            r[0]=lo;r[-1]=hi
            E=spl(r);F=-spl(r,1)
            assert np.all(np.isfinite(E)) and np.all(np.isfinite(F))
            header=f"N {n} RSQ {lo:.15g} {hi:.15g}" if rsq else f"N {n} EQ {eq:.15g}"
            f.write(f"\n{name}\n{header}\n\n")
            for j,(x,u,v) in enumerate(zip(r,E,F),1):
                f.write(f"{j} {x:.15g} {u:.15g} {v:.15g}\n")
def prepare(n):
    lines,sec=parse_data(ROOT/"diamond_chunk_SAMSON.lmp")
    X,types,bonds,angles,pairs=topology(sec)
    lo=X.min(axis=0)-15;hi=X.max(axis=0)+15
    # Preserve coordinates and all topology; change only invalid exported box.
    out=[]
    for l in lines:
        m=re.search(r"\b([xyz])lo\s+\1hi\s*$",l)
        if m:
            i="xyz".index(m.group(1)); l=f"{lo[i]:.12f} {hi[i]:.12f} {m.group(1)}lo {m.group(1)}hi"
        out.append(l)
    # Keep SAMSON atom masses unchanged in ND2 and AIREBO.
    # Identical masses in both inputs for fair frozen-coordinate/minimization comparisons.
    (ROOT/"diamond_nd2.data").write_text("\n".join(out)+"\n")
    # Explicit bond topology is incompatible with AIREBO neighbor exclusions, so create atomic-only file.
    with (ROOT/"diamond_airebo.data").open("w") as f:
        f.write("SAMSON diamond chunk -- atomic copy for AIREBO, identical coordinates and IDs\n\n")
        f.write(f"{len(X)} atoms\n2 atom types\n\n")
        for i,d in enumerate("xyz"): f.write(f"{lo[i]:.12f} {hi[i]:.12f} {d}lo {d}hi\n")
        f.write("\nMasses\n\n1 12.011\n2 1.008\n\nAtoms # atomic\n\n")
        for a in sec["Atoms"]: f.write(" ".join([a[0],a[2],*a[4:7]])+"\n")
    bp=bond_parameters();pp=pair_parameters();ap=angle_parameters()
    write_table(ROOT/"nd2_bond.table",[(BLABEL[t],*bond_spline(p),float(p["runtime_R0_A"])) for t,p in bp.items()],n)
    write_table(ROOT/"nd2_pair.table",[(PLABEL[t],*vdw_spline(p),None) for t,p in pp.items()],n,True)
    s=f'''units metal
atom_style full
boundary f f f
read_data diamond_nd2.data
bond_style table spline {n}
bond_coeff 1 nd2_bond.table CC
bond_coeff 2 nd2_bond.table CH
angle_style harmonic
'''
    for t,p in ap.items(): s+=f'angle_coeff {t} {p["lammps_harmonic_K_eV_per_rad2"]} {p["theta0_deg"]}\n'
    s+=f'''dihedral_style zero
dihedral_coeff *
improper_style zero
improper_coeff *
special_bonds lj/coul 0.0 0.0 1.0
pair_style table spline {n}
'''
    for (i,j),p in pp.items(): s+=f'pair_coeff {i} {j} nd2_pair.table {PLABEL[i,j]} {p["cutoff_end_A"]}\n'
    s+='neighbor 1.0 bin\nneigh_modify every 1 delay 0 check yes\n'
    (ROOT/"model.nd2").write_text(s)
    (ROOT/"model.airebo").write_text('''units metal
atom_style atomic
boundary f f f
read_data diamond_airebo.data
pair_style airebo 3.0 1 0
pair_coeff * * ${potential} C H
neighbor 1.0 bin
neigh_modify every 1 delay 0 check yes
''')
    for name in ("nd2","airebo"):
        (ROOT/f"in.{name}").write_text(f'''# Run from this directory; for AIREBO use -var potential /path/to/CH.airebo
include model.{name}
thermo 100
thermo_style custom step atoms pe ebond eangle edihed eimp evdwl ecoul fmax fnorm
thermo_modify norm no flush yes
run 0
write_dump all custom {name}_initial.dump id type x y z fx fy fz modify sort id format float %.15g
min_style cg
min_modify dmax 0.05
minimize 0.0 1.0e-6 5000 25000
write_dump all custom {name}_relaxed.dump id type x y z fx fy fz modify sort id format float %.15g
write_data {name}_relaxed.data nocoeff
''')
        (ROOT/f"in.bench_{name}").write_text(f'''# Fixed-coordinate force evaluation throughput (no time integration).
include model.{name}
thermo 1000
thermo_style custom step pe
run 100
run 1000
run 1000
run 1000
''')
    print("Validated topology:",len(X),"atoms",len(bonds),"bonds",len(angles),"angles;",len(sec["Dihedrals"]),"dihedrals;",len(sec["Impropers"]),"impropers")
    print("Type counts:",Counter(types)); print("Box:",lo,hi);print("Eligible nonbonded pairs:",len(pairs))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--n",type=int,default=24001);a=p.parse_args();prepare(a.n)
