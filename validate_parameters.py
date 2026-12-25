#!/usr/bin/env python3
"""Numerical checks for the ND2 parameter dataset (standard library only)."""
import csv, json, math, sys
from collections import Counter
from pathlib import Path
import convert_nd1 as conv
ROOT=Path(__file__).resolve().parent
P=ROOT
def read(name):
    with (P/(name+".csv")).open() as f:
        return list(csv.DictReader(f))
def close(a,b,rel=2e-11,abs_tol=2e-11):
    assert math.isclose(a,b,rel_tol=rel,abs_tol=abs_tol),(a,b)
def val(r,k): return float(r[k])
def e1(r,ks,r0,de,beta):
    if r<r0:
        return de*math.expm1(-beta*(r-r0))**2
    return -de*math.expm1(-1e-6*ks*r0*(r-r0)**2/(2*de*r))
def e2(r,k,r0,de,beta):
    if r<r0:
        return de*math.expm1(-beta*(r-r0))**2
    return -de*math.expm1(-k*r0*(r-r0)**2/(2*de*r))
def force2(r,k,r0,de,beta):
    if r<r0:
        u=math.exp(-beta*(r-r0))
        return 2*de*beta*u*(u-1)
    x=k*r0/(2*de)
    return -de*math.exp(-x*(r-r0)**2/r)*x*(1-(r0/r)**2)
def switch(r,s,t):
    if r<=s: return 1
    if r>=t: return 0
    return (1-((r-s)/(t-s))**4)**4
def fd(f,x,h=1e-6): return (f(x+h)-f(x-h))/(2*h)
def main():
    b,a,el,vdw=[read(n) for n in ("bonds","angles","elements","vdw_pairs")]
    assert len(b)==84 and len(a)==1720 and len(el)==43 and len(vdw)==861
    assert len({r["key"] for r in b})==84 and len({r["key"] for r in a})==1720
    assert all(r["active"]=="1" for r in a)
    for row in b:
        ks,r0,de,beta=[val(row,k) for k in ("runtime_Ks_N_per_m","runtime_R0_pm","runtime_De_aJ","runtime_beta_per_pm")]
        k,R,D,B=[val(row,k) for k in ("runtime_Ks_eV_per_A2","runtime_R0_A","runtime_De_eV","runtime_beta_per_A")]
        close(k,ks*conv.KS); close(R,r0*conv.PM); close(D,de*conv.AJ); close(B,beta/conv.PM)
        E=lambda x:e2(x,k,R,D,B)
        for factor in (.65,.8,.95,1,1.05,1.25,1.5,2):
            x=R*factor
            close(E(x),e1(100*x,ks,r0,de,beta)*conv.AJ)
            close(force2(x,k,R,D,B),-fd(E,x),rel=3e-6,abs_tol=2e-7)
        close(E(R),0)
    for row in a:
        t=val(row,"source_theta0_rad"); k=val(row,"source_Ktheta_aJ_per_rad2")
        K=val(row,"lammps_harmonic_K_eV_per_rad2")
        close(val(row,"theta0_deg"),math.degrees(t))
        for d in (-.2,-.01,0,.01,.2):
            close(K*d*d,.5*k*d*d*conv.AJ)
    for row in el:
        close(val(row,"mass_g_per_mol"),val(row,"source_mass_yg")*conv.YG)
        close(val(row,"covalent_radius_A"),val(row,"source_covalent_radius_pm")/100)
        assert val(row,"charge_e")==0
    for row in vdw:
        R,eps,s,t=[val(row,k) for k in ("radius_A","epsilon_eV","cutoff_start_A","cutoff_end_A")]
        A,rho,C=[val(row,k) for k in ("buckingham_A_eV","buckingham_rho_A","buckingham_C_eV_A6")]
        for f in (.6,.9,1,1.2,1.5,1.7,1.8):
            x=R*f; q=x/R
            close(switch(x,s,t)*(A*math.exp(-x/rho)-C/x**6),
                  switch(x,s,t)*eps*(2.48e5*math.exp(-12.5*q)-1.924*q**-6))
    constants=json.loads((P/"constants.json").read_text())
    close(constants["torsion"]["double"]["A_eV"],.22*conv.AJ)
    close(constants["torsion"]["aromatic_graphitic"]["A_eV"],.04*conv.AJ)
    close(constants["out_of_plane"]["A_eV_per_A2"],.00025380636*conv.AJ/(.01**2))
    close(constants["electrostatics"]["coulomb_eV_A_per_e2"],230.711374295*conv.AJ*.01)
    flag=Counter(r["angle_status"] for r in a)
    cc=next(r for r in b if r["key"]=="C-1-C")
    print("PASS — all record counts and canonical uniqueness")
    print("PASS — 672 bond energy and analytical/finite-difference force comparisons")
    print("PASS — 8600 angular energy conversion comparisons")
    print("PASS — all 43 mass, radius, charge conversions")
    print("PASS — 6027 switched Buckingham energy comparisons")
    print("PASS — torsion, out-of-plane, Coulomb constants")
    print("Angle flags:",dict(flag))
    print("Pair classes:",dict(Counter(r["pair_class"] for r in vdw)))
    print("C-C runtime:",{k:cc[k] for k in ("runtime_Ks_eV_per_A2","runtime_R0_A","runtime_De_eV","runtime_beta_per_A","runtime_minimize_inflection_A")})
    print("Scope: converted parameter and analytical energy checks only; no ND1/LAMMPS executable run.")
if __name__=="__main__":
    main()
