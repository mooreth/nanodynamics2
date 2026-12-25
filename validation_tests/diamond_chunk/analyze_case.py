#!/usr/bin/env python3
"""Assess both relaxations and compare LAMMPS ND2 to native ND1 table equations."""
import json,re,hashlib
from pathlib import Path
import numpy as np
from prepare_case import *
def read_dump(name):
    a=np.loadtxt(ROOT/name,skiprows=9)
    a=a[np.argsort(a[:,0])]
    return a[:,2:5],a[:,5:8]
def angle_geom(X,angles):
    _,i,j,k=angles.T
    u=X[i]-X[j];v=X[k]-X[j]
    r=np.linalg.norm(u,axis=1);s=np.linalg.norm(v,axis=1)
    u=u/r[:,None];v=v/s[:,None]
    c=np.clip(np.einsum("ij,ij->i",u,v),-1,1)
    return np.arccos(c),u,v,r,s,c
def reference(X,types,bonds,angles,pairs):
    F=np.zeros_like(X);E={}
    for t,p in bond_parameters().items():
        _,i,j=bonds[bonds[:,0]==t].T
        d=X[j]-X[i];r=np.linalg.norm(d,axis=1)
        spl,lo,hi=bond_spline(p)
        assert np.all((r>=lo)&(r<=hi))
        E["bond_"+BLABEL[t]]=float(spl(r).sum())
        f=(spl(r,1)/r)[:,None]*d
        np.add.at(F,i,f);np.add.at(F,j,-f)
    for t,p in angle_parameters().items():
        a=angles[angles[:,0]==t]
        _,i,j,k=a.T
        th,u,v,r,s,c=angle_geom(X,a)
        K=float(p["lammps_harmonic_K_eV_per_rad2"]);th0=np.deg2rad(float(p["theta0_deg"]))
        E["angle_"+str(t)]=float((K*(th-th0)**2).sum())
        g=2*K*(th-th0)/np.sqrt(1-c*c)
        fi=(g/r)[:,None]*(v-c[:,None]*u)
        fk=(g/s)[:,None]*(u-c[:,None]*v)
        np.add.at(F,i,fi);np.add.at(F,k,fk);np.add.at(F,j,-fi-fk)
    i,j=pairs.T;ts=np.sort(np.column_stack((types[i],types[j])),axis=1)
    d=X[j]-X[i];r=np.linalg.norm(d,axis=1)
    for t,p in pair_parameters().items():
        spl,lo,hi=vdw_spline(p)
        mask=np.all(ts==t,axis=1)&(r<hi)
        assert np.all(r[mask]>=lo)
        E["vdw_"+PLABEL[t]]=float(spl(r[mask]).sum())
        f=(spl(r[mask],1)/r[mask])[:,None]*d[mask]
        np.add.at(F,i[mask],f);np.add.at(F,j[mask],-f)
    return E,F
def stats(x):
    return dict(mean=float(x.mean()),std=float(x.std()),min=float(x.min()),max=float(x.max()))
def geom(X,bonds,angles):
    bt,i,j=bonds.T;r=np.linalg.norm(X[j]-X[i],axis=1)
    th=np.rad2deg(angle_geom(X,angles)[0])
    return dict(bonds={BLABEL[t]:stats(r[bt==t]) for t in BKEY},angles_deg={AKEY[t]:stats(th[angles[:,0]==t]) for t in AKEY})
def rmsd(A,B,typ):
    a=A-A.mean(axis=0);b=B-B.mean(axis=0)
    u,_,vt=np.linalg.svd(b.T@a);rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    d=np.linalg.norm(b@rot-a,axis=1)
    return dict(all=float(np.sqrt(np.mean(d*d))),C=float(np.sqrt(np.mean(d[typ==1]**2))),H=float(np.sqrt(np.mean(d[typ==2]**2))),max=float(d.max()))
def logstats(name):
    s=(ROOT/name).read_text()
    stop=re.search(r"Stopping criterion = (.*)",s)[1]
    e=list(map(float,re.search(r"Energy initial, next-to-last, final =\s*([^\n]+)",s)[1].split()))
    fn=list(map(float,re.search(r"Force two-norm initial, final = ([^\n]+)",s)[1].split()))
    fm=list(map(float,re.search(r"Force max component initial, final = ([^\n]+)",s)[1].split()))
    it,ev=map(int,re.search(r"Iterations, force evaluations = (\d+) (\d+)",s).groups())
    time=float(re.search(r"Loop time of (\S+) on 1 procs for "+str(it)+r" steps",s)[1])
    return dict(stop=stop,energy_initial=e[0],energy_final=e[-1],energy_change=e[-1]-e[0],fnorm_initial=fn[0],fnorm_final=fn[-1],fmax_initial=fm[0],fmax_final=fm[-1],iterations=it,evaluations=ev,min_time_sec=time)
def main():
    _,sec=parse_data(ROOT/"diamond_chunk_SAMSON.lmp")
    X,types,bonds,angles,pairs=topology(sec)
    result=dict(atoms=len(X),bonds=len(bonds),angles=len(angles),dihedrals=len(sec["Dihedrals"]),impropers=len(sec["Impropers"]),initial_geometry=geom(X,bonds,angles))
    relaxed={}
    for name in ("nd2","airebo"):
        init,Fi=read_dump(f"{name}_initial.dump")
        Y,F=read_dump(f"{name}_relaxed.dump");relaxed[name]=Y
        assert np.allclose(X,init,rtol=0,atol=1e-12)
        v=logstats("log."+name)
        assert v["stop"]=="force tolerance"
        v.update(geometry=geom(Y,bonds,angles),rmsd_from_initial_A=rmsd(X,Y,types))
        if name=="nd2":
            ref={}
            for label,Z,Fm,energy in [("initial",init,Fi,v["energy_initial"]),("relaxed",Y,F,v["energy_final"])]:
                components,Fr=reference(Z,types,bonds,angles,pairs)
                d=Fm-Fr;err=sum(components.values())-energy
                ref[label]=dict(energy_components_eV=components,energy_eV=sum(components.values()),energy_error_eV=err,force_component_max_error_eV_A=float(np.abs(d).max()),force_component_rms_error_eV_A=float(np.sqrt(np.mean(d*d))))
                assert abs(err)<1e-5 and np.abs(d).max()<1e-5
            v["reference"]=ref
        result[name]=v
    result["rmsd_nd2_vs_airebo_A"]=rmsd(relaxed["nd2"],relaxed["airebo"],types)
    for name in ("nd2","airebo"):
        path=ROOT/f"log.bench_{name}"
        if path.exists():
            times=[float(t) for t in re.findall(r"Loop time of (\S+) on 1 procs for 1000 steps",path.read_text())]
            if len(times)==3:
                result[name]["benchmark"]=dict(times_sec=times,median_sec=float(np.median(times)),evaluations_per_sec=float(1000/np.median(times)))
    if all("benchmark" in result[n] for n in ("nd2","airebo")):
        result["force_eval_speedup_nd2_vs_airebo"]=result["airebo"]["benchmark"]["median_sec"]/result["nd2"]["benchmark"]["median_sec"]
    (ROOT/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
if __name__=="__main__":main()
