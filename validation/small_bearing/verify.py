"""Check saved coordinates and convert the trajectory to XYZ. Requires NumPy."""
import numpy as np, json, hashlib
from pathlib import Path
from itertools import islice
raw=Path('small_bearing_groups.lmp').read_bytes()
assert hashlib.sha256(raw).hexdigest() in Path('jigs.in').read_text().splitlines()[0]
anchors=np.array([94,95,118,119,148,149])-1
motor=np.r_[37:43,49:55]-1
origin=np.array([-2.35016666666667,-0.178666666666667])
names=['','C','H','O','S','Si']
poses=[]
with open('bearing.lammpstrj') as f:
    for k in range(2001):
        assert next(f).strip()=='ITEM: TIMESTEP'
        assert int(next(f))==k*1000
        assert 'NUMBER OF ATOMS' in next(f) and int(next(f))==206
        for _ in range(5):next(f)
        a=np.loadtxt(list(islice(f,206)))
        assert np.array_equal(a[:,0],np.arange(1,207))
        if k==0: types=a[:,1].astype(int)
        assert np.array_equal(a[:,1],types)
        poses.append(a[:,2:])
    assert not f.read().strip()
X=np.stack(poses)
assert np.isfinite(X).all()
def xy(indices):
    p=X[:,indices,:2]-origin
    return p[:,:,0]+1j*p[:,:,1]
z=xy(motor)
theta=np.arange(len(X))*2*np.pi/1000
err=np.abs(z-z[0]*np.exp(1j*theta[:,None])).max()
angle=np.degrees(np.unwrap(np.angle(z/z[0]),axis=0))
anchor_err=np.abs(X[:,anchors]-X[0,anchors]).max()
z_err=np.abs(X[:,motor,2]-X[0,motor,2]).max()
assert max(err,z_err,anchor_err)<1e-7
lines=raw.decode().splitlines()
start=next(i for i,l in enumerate(lines) if l.strip()=='Bonds')
b=np.array([list(map(int,l.split('#')[0].split())) for l in lines[start+1:lines.index("Angles")] if l.strip()][:278])
edges=b[:,2:]-1
shaft={int(motor[0])}
while True:
    expanded=shaft|{i for edge in edges if shaft.intersection(edge) for i in edge}
    if expanded==shaft:break
    shaft=expanded
assert len(shaft)==66 and shaft.issuperset(motor) and not shaft.intersection(anchors)
outer=sorted(set(range(206))-shaft)
free=sorted(shaft-set(motor))
def rotation(ids):
    p=xy(ids)
    return np.degrees(np.unwrap(np.angle((p*np.conj(p[0])).sum(axis=1))))
s=rotation(free);o=rotation(outer)
np.savetxt('rotation.csv',np.c_[np.arange(len(X)),angle.mean(axis=1),s,o],delimiter=',',header='time_ps,motor_deg,undriven_shaft_deg,outer_deg',comments='',fmt='%.10f')
results=dict(frames=len(X),duration_ps=2000,motor_final_deg=float(angle[-1].mean()),max_motor_xy_error_A=float(err),max_motor_z_error_A=float(z_err),max_anchor_component_error_A=float(anchor_err),undriven_shaft_final_deg=float(s[-1]),max_abs_shaft_lag_deg=float(abs(s-angle.mean(axis=1)).max()),max_abs_outer_rotation_deg=float(abs(o).max()))
print(results)
Path('checks.json').write_text(json.dumps(results,indent=2))
with open('bearing.xyz','w') as out:
    for k,frame in enumerate(X):
        out.write('206\ntime_ps=%d motor_deg=%.4f\n'%(k,k*.36))
        for t,(x,y,z) in zip(types,frame):
            out.write(f'{names[t]} {x:.8f} {y:.8f} {z:.8f}\n')
