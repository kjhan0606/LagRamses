"""Three-radius gas fraction contrasts between distinct SPARC galaxies."""
import csv
import sys
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256

import numpy as np
from scipy.spatial import cKDTree
from rar_pilot_equal_gbar import DIGEST,PILOTS,KPC_M,STRIDES,contrast_weights,DISK_ML,BULGE_ML,candidates
from sparc_baryon_feature_screen import catalog_rows
from ddo133_maps import write_csv


def collect(path):
    cat=catalog_rows((path/"SPARC_Lelli2016c.mrt").read_text())
    archive=path/"Rotmod_LTG_official.zip"
    assert sha256(archive.read_bytes()).hexdigest()==DIGEST
    with (path.parents[1]/"reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv").open() as f:
        used={row["omitted_galaxy"] for row in csv.DictReader(f)}
    assert len(used)==99 and used<=set(cat)
    windows=[]
    with ZipFile(archive) as z:
        files={Path(m).name.removesuffix("_rotmod.dat"):m for m in z.namelist() if m.endswith("_rotmod.dat")}
        assert set(files)==set(cat) and len(cat)==175
        for name in sorted(cat):
            dist,inc,quality,_=cat[name]
            with z.open(files[name]) as f:
                table=np.loadtxt(f,usecols=(0,3,4,5),ndmin=2)
            r,g,d,b=table.T
            expected,_=candidates(table)
            gas=g*abs(g)
            v2=gas+BULGE_ML*b*abs(b)+DISK_ML[:,None]*d*abs(d)
            for stride in STRIDES:
                idx,_=contrast_weights(np.log10(r),stride)
                span=r[idx[:,2]]-r[idx[:,0]]
                mask=(r[idx[:,0]]>=1)&(span>=.5)&(span<=4)&(v2[:,idx]>=100).all((0,2))
                assert mask.sum()==expected[str(stride)]
                for ids in idx[mask]:
                    acc=v2[:,ids]*1e6/(r[ids]*KPC_M)
                    frac=gas[ids[1]]/v2[:,ids[1]]
                    gap=min(np.diff(r[ids]))*206.264806/dist
                    windows.append(dict(name=name,radii="_".join(map(str,r[ids])),stride=stride,
                        used=name in used,pilot=name in PILOTS,near=dist<=15 and 30<=inc<70 and quality in (1,2),
                        quality=quality,inc=inc,distance=dist,minor=gap*np.cos(np.deg2rad(inc)),
                        log=np.log10(acc),frac=frac))
    return windows


def main(path,out):
    windows=collect(path)
    g=np.stack([w["log"] for w in windows])
    f=np.stack([w["frac"] for w in windows])
    tree=cKDTree(g[:,1])
    print("triplets",len(windows),flush=True)
    best={}
    for i,a in enumerate(windows):
        ids=np.asarray(tree.query_ball_point(g[i,1],.20+1e-12,p=np.inf))
        ids=ids[(ids>i)&(abs(f[ids,1]-f[i,1])>=.5)]
        for j in ids:
            b=windows[j]
            if a["name"]==b["name"]:
                continue
            gap=abs(g[i]-g[j]).max(axis=1)
            df=abs(f[i]-f[j])
            # Independent disc M/L values fill the Cartesian product of intervals.
            worst=np.maximum(g[i].max(0)-g[j].min(0),g[j].max(0)-g[i].min(0)).max()
            floor=max(0.,f[i].min()-f[j].max(),f[j].min()-f[i].max())
            for mode,x,y in (("nominal",gap[1],df[1]),("shared_grid",gap.max(),df.min()),
                             ("independent",worst,floor)):
                if x>.20 or y<.5:
                    continue
                key=(mode,a["name"],b["name"])
                spacing=min(a["minor"],b["minor"])
                rank=(x,-spacing,-y,i,j)
                if key not in best or rank<best[key][0]:
                    best[key]=(rank,dict(mode=mode,a=a["name"],b=b["name"],gap=x,df=y,
                        minor=spacing,near=a["near"] and b["near"],pilot=a["pilot"] or b["pilot"],
                        prior=int(a["used"])+int(b["used"]),radii_a=a["radii"],radii_b=b["radii"],
                        inc_a=a["inc"],inc_b=b["inc"],quality_a=a["quality"],quality_b=b["quality"],
                        fraction_a=f[i,1],fraction_b=f[j,1],gbar_a=10**g[i,1,1],gbar_b=10**g[j,1,1]))
    pairs=[v[1] for v in sorted(best.values(),key=lambda v:v[0])]
    summary=[]
    for mode in ("nominal","shared_grid","independent"):
        for t in (.1,.15,.2):
            block=[s for s in pairs if s["mode"]==mode and s["gap"]<=t]
            near=[s for s in block if s["near"] and not s["pilot"]]
            summary.append(dict(mode=mode,tolerance=t,all_pairs=len(block),neither_in_99=sum(s["prior"]==0 for s in block),
                                nearby_nonpilot=len(near),nearby_neither_in_99=sum(s["prior"]==0 for s in near)))
    out.mkdir()
    write_csv(out/"summary.csv",summary)
    write_csv(out/"pairs.csv",pairs)
    write_csv(out/"windows.csv",[{k:v for k,v in w.items() if k not in ("log","frac")} for w in windows])


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
