"""Compact FIRE-2 Core apertures for kinematic and force comparisons at z=0."""
import csv
import json
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
sys.path.insert(0,".")
from remote import BASE, Remote

class Snapshot(Remote):
    block = 8*1024**2

with open("probe.tsv") as f:
    pins = {a:(b,int(c)) for a,b,c,*_ in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE)}

def read(label):
    ref = json.loads(Path(label+"_host.json").read_text())
    run = ref["run"]
    assert run==label+("_res2100" if label=="m11b" else "_res7100") and ref["last_clean_kpc"]>=20.
    old = np.load(label+"_enclosed.npz",allow_pickle=False)
    assert not old["coarse_count"][:2000].any() and old["radius"][1999]==20
    centre = np.array(ref["center_ckpc"])
    store,info = {},{"run":run}
    with open(label+"_ranges.tsv","x") as ledger:
        url = BASE+run+"/track/host_coordinates.hdf5"
        with Remote(url,ledger,16*1024**2) as s,h5py.File(s,"r") as t:
            assert pins[url]==(s.etag,s.size)
            np.testing.assert_array_equal(t["host.position"][600,0],centre)
            systemic = t["host.velocity"][600,0].astype(float)
            info["bulk_kms"] = systemic.tolist()
        url = BASE+run+"/output/snapshot_600.hdf5"
        with Snapshot(url,ledger,3*1024**3) as s,h5py.File(s,"r") as f:
            assert pins[url]==(s.etag,s.size)
            hdr = f["Header"].attrs
            h,a = float(hdr["HubbleParam"]),float(hdr["Time"])
            assert h==ref["h"] and abs(a-1)<1.e-7
            box = hdr["BoxSize"]/h
            for p,key in [(4,"star"),(0,"gas"),(1,"dm")]:
                g = f["PartType"+str(p)]
                n = len(g["Masses"])
                assert n==ref["particles"][key]["snapshot_n"]
                print(label,key,n,list(g.keys()),flush=True)
                parts = []
                for j in range(0,n,524288):
                    sl = slice(j,j+524288)
                    x = g["Coordinates"][sl].astype(float)/h-centre
                    x = (x-box*np.rint(x/box))*a
                    take = np.linalg.norm(x,axis=1)<=20.
                    if not take.any():
                        continue
                    m = g["Masses"][sl][take].astype(float)*(1.e10/h)
                    values = [x[take],m]
                    if p!=1:
                        values.append(np.sqrt(a)*g["Velocities"][sl][take].astype(float)-systemic)
                    if p==0:
                        neutral = g["NeutralHydrogenAbundance"][sl][take].astype(float)
                        assert neutral.min()>=0 and neutral.max()<=1.00001
                        values.append(neutral)
                    parts.append(np.column_stack(values))
                z = np.concatenate(parts)
                assert len(z)==old[key+"_count"][1999] and (z[:,3]>0).all() and np.isfinite(z).all()
                # Cross-check the full spherical run of enclosed mass at 10 pc spacing.
                ix = np.searchsorted(old["radius"][:2000],np.linalg.norm(z[:,:3],axis=1))
                calc = np.cumsum(np.bincount(ix,weights=z[:,3],minlength=2000))
                np.testing.assert_allclose(calc,old[key+"_mass"][:2000],rtol=1.e-10)
                store[key] = z
                info[key] = dict(count=len(z),mass_Msun=calc[-1])
                if p==4:
                    sel = np.linalg.norm(z[:,:3],axis=1)<8.
                    info["star_bulk_offset_kms"] = np.average(z[sel,4:7],axis=0,weights=z[sel,3]).tolist()
                if p==0:
                    info["gas_times_neutral_fraction_Msun"] = float(z[:,3]@z[:,7])
                print(label,key,info[key],flush=True)
            info["bytes_read"] = sum(map(len,s.cache.values()))
    np.savez_compressed(label+"_native.npz",**store)
    Path(label+"_summary.json").write_text(json.dumps(info,allow_nan=False,indent=2)+"\n")
    return label

if __name__=="__main__":
    if len(sys.argv)==1:
        with ThreadPoolExecutor(max_workers=2) as pool:
            assert list(pool.map(read,("m11i","m11e")))==["m11i","m11e"]
    else:
        assert len(sys.argv)==2 and sys.argv[1] in ("m11h","m11d","m11b")
        read(sys.argv[1])
    print("NATIVE_APERTURES_VERIFIED")
