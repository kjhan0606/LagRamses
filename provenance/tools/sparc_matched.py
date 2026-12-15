"""Screen SPARC baryon maps for disjoint, acceleration-matched six-ring contrasts."""
import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from rar_pilot_equal_gbar import DIGEST, PILOTS, candidates, BULGE_ML, DISK_ML
from sparc_baryon_feature_screen import catalog_rows
from ddo133_maps import write_csv

TAUS = (.01,.02,.03,.05,.10)


def coefficients(r):
    x = np.log10(r).reshape(2,3)
    l,h = np.diff(x,axis=1).T
    p = l*h
    w = np.stack([-h/(l+h),np.ones(2),-l/(l+h)],axis=1)
    return (w*np.array([-p[1],p[0]])[:,None]*2/p.sum()).ravel()


def interval(v,w):
    """Bound every log contrast by independent monotone endpoint bounds per subinterval."""
    t = np.linspace(0.,1.,129)
    y = np.log10(v[0]+t[:,None]*(v[1]-v[0]))*w
    lo = np.minimum(y[1:],y[:-1]).sum(axis=1).min()
    hi = np.maximum(y[1:],y[:-1]).sum(axis=1).max()
    return lo,hi,max(0.,lo,-hi)


def screen(name,table,distance,inc,quality,*,all_pairs=None):
    r,gas,disk,bulge = table.T
    v2 = gas*abs(gas)+BULGE_ML*bulge*abs(bulge)+DISK_ML[[0,2],None]*disk*abs(disk)
    local = distance<=15 and 30<=inc<70 and quality in (1,2)
    key = dict(galaxy=name,pilot=name in PILOTS,nearby=local,distance=distance,inc=inc,quality=quality)
    _,pairs = candidates(table)
    filtered = []
    for pair in pairs:
        if pair["robust_dex"]>max(TAUS):
            continue
        radii = np.array(pair["inner_kpc"]+pair["outer_kpc"])
        weights = coefficients(radii)
        v = v2[:,np.searchsorted(r,radii)]/radii
        lo,hi,floor = interval(v,weights)
        filtered.append(dict(**key,stride=pair["stride"],mismatch=pair["robust_dex"],
                             low=lo,high=hi,floor=floor,min_spacing_arcsec=np.diff(radii).min()*206.264806/distance,
                             **{f"r{j+1}":x for j,x in enumerate(radii)}))
    if all_pairs is not None:
        all_pairs.extend(filtered)
    for tau in TAUS:
        use = [p for p in filtered if p["mismatch"]<=tau]
        best = max(use,key=lambda p:(p["floor"],-p["mismatch"])) if use else {}
        yield dict(**key,tau=tau,eligible=len(pairs),matched=len(use),stable=sum(p["floor"]>0 for p in use),
                   **{k:best.get(k) for k in ("stride","mismatch","low","high","floor","min_spacing_arcsec",
                                               "r1","r2","r3","r4","r5","r6")})


def run(path,out):
    cat = catalog_rows((path/"SPARC_Lelli2016c.mrt").read_text())
    archive = path/"Rotmod_LTG_official.zip"
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("Wrong mass models")
    rows = []
    with ZipFile(archive) as z:
        files = {Path(f).name.removesuffix("_rotmod.dat"):f for f in z.namelist() if f.endswith("_rotmod.dat")}
        if set(files)!=set(cat) or len(cat)!=175:
            raise ValueError("Catalogue mismatch")
        for name in sorted(cat):
            with z.open(files[name]) as f:
                table = np.loadtxt(f,usecols=(0,3,4,5),ndmin=2)
            rows.extend(screen(name,table,*cat[name][:3]))
    out.mkdir()
    write_csv(out/"inventory.csv",rows)
    summary = []
    chosen = []
    for tau in TAUS:
        for group in ("all","nearby","nearby_nonpilot"):
            sample = [r for r in rows if r["tau"]==tau and (group=="all" or
                      (r["nearby"] and (group=="nearby" or not r["pilot"])))]
            valid = [r for r in sample if r["stable"]]
            summary.append(dict(tau=tau,group=group,total=len(sample),possible=sum(r["eligible"]>0 for r in sample),
                                matched=sum(r["matched"]>0 for r in sample),stable=len(valid)))
            if group=="nearby_nonpilot":
                chosen.extend(sorted(valid,key=lambda r:-r["floor"]))
    write_csv(out/"summary.csv",summary)
    if chosen:
        write_csv(out/"shortlist.csv",chosen)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
