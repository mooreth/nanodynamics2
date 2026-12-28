"""Run in SAMSON's Python console with the exported structure still open.

1. Select individual atoms in the SAMSON UI and save named atom groups.
   Default names: anchor (selected outer atoms) and motor (both driven rings).
2. Export the same document as a SAMSON/chemfiles full-style LAMMPS file.
   Configure JIGS below. Run the script in SAMSON and choose the export.
   On Windows, a file dialog opens; on Linux/macOS, paste the full path
   into the console. If console input is unavailable, set DATA_FILE below.
   Cancel or submit a blank path to leave any previous jigs.in unchanged.
3. After loading that model in LAMMPS, use: include jigs.in
   The default holds both groups fixed during minimization. It does not
   advance a motor. Set MODE to "md" for prescribed continuous rotation.
   For MD use a separate time integrator on jig_mobile ONLY.
   Include once in a fresh simulation. Existing jigs.in is replaced only
   after successful validation. On error do not reuse a stale jigs.in.

Only named groups listed in JIGS are exported. Group membership must be
direct (select atoms, not parent structures). Coordinates in angstroms.
No external Python packages, atom retyping or intermediate JSON needed.
"""
from pathlib import Path
from itertools import product
import hashlib
import math
import os
import re
import tempfile

# ------------------- USER SETTINGS -------------------
DATA_FILE = None  # Prompt each run. Optional fixed path: r"D:\models\example.lmp"
MODE = "minimize"                # "minimize" or "md"
TOLERANCE_A = 0.002             # maximum 3D match distance in angstroms
# Each key is an exact SAMSON group name and becomes the LAMMPS group ID.
# Any nonempty selection works. Optionally add "count": 6 to require six. Add rows for more groups.
# "origin": None means arithmetic centroid of the selected motor atoms.
# For an off-center selection specify the physical axis point explicitly.
JIGS = {
    "anchor": {"role": "anchor"},
    "motor": {"role": "rotate", "axis": (0, 0, 1), "origin": None,
              "period_ps": None},  # set a positive period for MD
    # "plunger": {"role": "hold"},    # held in place, no motion
    # "probe": {"role": "group"},     # membership only, overlap allowed
}
# Optional for files missing element labels, e.g. {1:"C",2:"H"}.
TYPE_SYMBOLS = {}
# -----------------------------------------------------

def read_atoms(path):
    symbols = dict(TYPE_SYMBOLS)
    section = None
    records = {}
    count = None
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        line, _, comment = raw.partition("#")
        fields = line.split()
        if not fields:
            continue
        if len(fields)==2 and fields[1]=="atoms":
            count = int(fields[0])
            continue
        if fields[0][0].isalpha():
            section = line.strip()
            if section=="Atoms" and comment.strip() and comment.split()[0]!="full":
                raise ValueError("Expected Atoms # full")
            continue
        label = comment.strip()
        label = label if re.fullmatch(r"[A-Z][a-z]?",label) else None
        if section=="Masses" and label:
            t = int(fields[0])
            if symbols.setdefault(t,label)!=label:
                raise ValueError("Conflicting element labels for type %d" % t)
        if section!="Atoms":
            continue
        if len(fields) not in (7,10):
            raise ValueError("Expected full-style atom record: "+raw)
        i,t = int(fields[0]),int(fields[2])
        if i<=0 or i in records:
            raise ValueError("Invalid or duplicate atom ID %d" % i)
        if label and symbols.setdefault(t,label)!=label:
            raise ValueError("Element mismatch for atom %d" % i)
        records[i] = (t,tuple(map(float,fields[4:7])))
    if not records or len(records)!=count:
        raise ValueError("Missing or incomplete Atoms section")
    missing = {t for t,p in records.values()}-set(symbols)
    if missing:
        raise ValueError("Set TYPE_SYMBOLS for atom types "+str(sorted(missing)))
    return {i:(symbols[t],p) for i,(t,p) in records.items()}

def vector(v):
    v = tuple(map(float,v))
    if len(v)!=3 or not all(map(math.isfinite,v)):
        raise ValueError("Expected three finite vector components")
    return v

def match_groups(api,quantity,records,specs):
    tol = float(TOLERANCE_A)
    if not math.isfinite(tol) or tol<=0:
        raise ValueError("Invalid matching tolerance")
    def cell(p):
        return tuple(math.floor(x/tol) for x in p)
    bins = {}
    for i,(symbol,p) in records.items():
        bins.setdefault((symbol,cell(p)),[]).append(i)
    members = {name:[] for name in specs}
    groups = {}
    for name in specs:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*",name) or name in ("all","jig_mobile"):
            raise ValueError("Invalid or reserved group name: "+name)
        hits = list(api.getNodes('"'+name+'"'))
        if len(hits)!=1 or not hasattr(hits[0],"getGroupNodes"):
            raise ValueError("Expected exactly one SAMSON atom group named "+name)
        groups[name] = hits[0].getGroupNodes()
    used = set()
    for atom in api.getNodes("node.type atom"):
        symbol = str(atom.elementSymbol)
        p = vector(quantity.angstrom(x).value for x in
                   (atom.getX(),atom.getY(),atom.getZ()))
        key = cell(p)
        matches = []
        for delta in product((-1,0,1),repeat=3):
            nearby = tuple(a+b for a,b in zip(key,delta))
            for i in bins.get((symbol,nearby),()):
                if sum((x-y)**2 for x,y in zip(p,records[i][1]))<=tol*tol:
                    matches.append(i)
        if len(matches)!=1 or matches[0] in used:
            raise ValueError("No unique ID for %s at %s. Export the unchanged full document again."%(symbol,p))
        i = matches[0]
        used.add(i)
        for name,nodes in groups.items():
            if nodes.hasNode(atom):
                members[name].append(i)
    if len(used)!=len(records):
        raise ValueError("SAMSON document and data file have different atom counts")
    return members

def render(records,members,specs,mode):
    if mode not in ("minimize","md") or not specs:
        raise ValueError("Choose minimize or md and define at least one jig")
    out = ["# SAMSON jig groups | units metal | "+mode,
           "# Include after read_data, once, with fresh group names."]
    occupied = set()
    constrained = []
    for name,spec in specs.items():
        ids = sorted(members[name])
        role = spec["role"]
        if role not in ("anchor","hold","rotate","group"):
            raise ValueError("Unknown role for "+name)
        if not ids:
            raise ValueError("Group %s is empty. Select individual atoms in SAMSON." % name)
        if "count" in spec and len(ids)!=spec["count"]:
            raise ValueError("%s contains %d atoms. Expected %s per JIGS count setting."%(name,len(ids),spec["count"]))
        if role!="group":
            overlap = occupied.intersection(ids)
            if overlap:
                raise ValueError("Conflicting jig assignments: "+str(sorted(overlap)))
            occupied.update(ids)
            constrained.append(name)
        center = tuple(math.fsum(records[i][1][d] for i in ids)/len(ids) for d in range(3))
        out += ["", "# %s | %s | %d atoms | centroid (A) %s"%(name,role,len(ids),center)]
        for start in range(0,len(ids),40):
            out.append("group %s id %s"%(name," ".join(map(str,ids[start:start+40]))))
        if role=="group":
            continue
        if role=="rotate":
            origin = center if spec.get("origin") is None else vector(spec["origin"])
            axis = vector(spec["axis"])
            norm = math.sqrt(sum(x*x for x in axis))
            if not norm or not math.isfinite(norm):
                raise ValueError("Invalid axis for "+name)
            axis = tuple(x/norm for x in axis)
            def radial2(i):
                r = [x-y for x,y in zip(records[i][1],origin)]
                return sum(x*x for x in r)-sum(x*y for x,y in zip(r,axis))**2
            if max(map(radial2,ids))<1e-12:
                raise ValueError("No motor atoms off the axis in "+name)
            for suffix,x in zip(("x","y","z","ax","ay","az"),origin+axis):
                out.append("variable %s_%s equal %.15g"%(name,suffix,x))
            args = " ".join("${%s_%s}"%(name,k) for k in ("x","y","z","ax","ay","az"))
            if mode=="md":
                period = float(spec.get("period_ps") or 0)
                if period<=0 or not math.isfinite(period):
                    raise ValueError("Set a positive period_ps for "+name)
                out.append("fix jig_%s %s move rotate %s %.15g units box"%(name,name,args,period))
                continue
            out.append("# Example only: displace_atoms %s rotate %s 1.0 units box"%(name,args))
        out.append("fix jig_%s %s setforce 0.0 0.0 0.0"%(name,name))
        if mode=="md":
            out.append("velocity %s set 0.0 0.0 0.0 units box"%name)
    if len(specs)+1+bool(constrained)>32:
        raise ValueError("Too many LAMMPS groups")
    if constrained:
        out += ["","group jig_mobile subtract all "+" ".join(constrained)]
    return "\n".join(out)+"\n"

def export_jigs(api,quantity,path,specs,mode):
    path = Path(path)
    target = path.with_name("jigs.in")
    if target.resolve()==path.resolve():
        raise ValueError("Input cannot be jigs.in")
    records = read_atoms(path)
    members = match_groups(api,quantity,records,specs)
    text = "# Source SHA256 "+hashlib.sha256(path.read_bytes()).hexdigest()+"\n"
    text += render(records,members,specs,mode)
    with tempfile.NamedTemporaryFile(mode="w",dir=str(path.parent),delete=False,
                                     encoding="ascii",newline="\n") as f:
        f.write(text)
    try:
        os.replace(f.name,str(target))
    finally:
        if os.path.exists(f.name):
            os.remove(f.name)
    print("Verified %d atom IDs. Wrote %s"%(len(records),target))
    for name,ids in members.items():
        print(name,len(ids),"atoms",sorted(ids)[:20])
    return target

def choose_export():
    # Avoid starting another GUI event loop inside SAMSON on Windows.
    if os.name == "nt":
        import subprocess
        command = """
Add-Type -AssemblyName System.Windows.Forms -ErrorAction Stop
$d = New-Object System.Windows.Forms.OpenFileDialog
$d.Title = 'Select the LAMMPS export for this SAMSON document'
$d.Filter = 'LAMMPS files (*.lmp;*.data;*.lammps)|*.lmp;*.data;*.lammps|All files (*.*)|*.*'
$d.CheckFileExists = $true
if ($d.ShowDialog() -eq 'OK') {
    [Console]::OutputEncoding = [System.Text.Encoding]::UTF8
    [Console]::WriteLine($d.FileName)
}
$d.Dispose()
"""
        result = subprocess.run(["powershell.exe", "-NoProfile", "-STA", "-NonInteractive",
                                 "-Command", command], stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, check=True,
                                creationflags=subprocess.CREATE_NO_WINDOW)
        return result.stdout.decode("utf-8-sig").strip()
    return prompt_export_path()

def prompt_export_path():
    try:
        return input("Paste the full LAMMPS file path (blank cancels): ")
    except Exception as exc:
        raise RuntimeError(
            "Console input unavailable. Set DATA_FILE at the top of this "
            "script to the full path of your LAMMPS export and run it again."
        ) from exc

def run_export(api, quantity):
    selection = DATA_FILE
    if selection is None:
        if os.name == "nt":
            try:
                selection = choose_export()
            except Exception as exc:
                print("File picker unavailable:", exc)
                selection = prompt_export_path()
        else:
            selection = prompt_export_path()
    if not selection:
        print("Cancelled. No files changed.")
        return
    while True:
        name = str(selection).strip().strip(chr(34)).strip(chr(39))
        if not name:
            print("Cancelled. No files changed.")
            return
        path = Path(name).expanduser()
        if path.is_file():
            print("Matching SAMSON groups against", path)
            return export_jigs(api, quantity, path, JIGS, MODE)
        print("File not found:", path)
        selection = prompt_export_path()

if "SAMSON" in globals():
    run_export(SAMSON, SBQuantity)
elif __name__=="__main__":
    raise RuntimeError("Run this script inside SAMSON with the structure open.")
