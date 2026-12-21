"""Verify the common GRAFIC mask and audit both passive densities in an initial step."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.io import FortranFile

def compare_masks():
    meta=json.loads(Path("registration.json").read_text())
    levels={}
    for level in range(8,15):
        path=Path(f"ic{level}")
        with FortranFile(path/"ic_pvar_00014") as q, FortranFile(Path("lcdm")/path/"ic_pvar_00013") as l, \
                FortranFile(path/"ic_pvar_00013") as tag, FortranFile(path/"ic_deltab") as gas:
            files=[q,l,tag,gas]
            h=[f.read_record(np.uint8) for f in files]
            assert all(len(x)==48 for x in h)
            np.testing.assert_array_equal(h[0],h[2])
            np.testing.assert_array_equal(h[0],h[3])
            np.testing.assert_array_equal(h[0][:32],h[1][:32])
            nx,ny,nz=h[0][:12].view("<i4")
            marked=0
            tagged_mass=0.
            for _ in range(nz):
                a,b,t,d=[f.read_reals("<f4") for f in files]
                assert len(a)==nx*ny and len(t)==len(a) and len(d)==len(a)
                assert np.all((a==0)|(a==1)) and np.all(t==level/128)
                np.testing.assert_array_equal(a,b)
                marked+=int(a.sum(dtype=np.float64))
                tagged_mass+=np.sum(a*(1.+d.astype(float)))/8**level
            assert marked==meta["levels"][str(level)]["marked_cells"]
            levels[level]=dict(marked=marked,mass=tagged_mass)
    print(json.dumps(levels,indent=2,allow_nan=False))

def audit(cross=False, deep=False, finest=14):
    assert finest in (11,14) and (not deep or finest==14)
    from check_qumond_cosmo_step import records
    log=Path("rank_0.log").read_text()
    assert "Run completed" in log and "RAR_QUMOND_FRESH_V1" in log
    birth_level = 22 if deep else finest
    assert re.search(rf"RAR_BIRTH_MASK slot=19 min_level=\s*{birth_level}\s+cut=\s*0\.500",log)
    for lev in range(8,finest+1):
        for k in (13,14):
            assert f"Reading file ic{lev}/ic_pvar_000{k}" in log
    assert log.count("IC/namelist omega_b consistent:")>=finest-7
    registered=cross and sys.argv[1] in ("registered","deep","wide")
    if registered:
        # A new site has its own AMR hierarchy. Count octs independently
        # of the gravity publication and compare with the tagged IC mask.
        initial=log.split("Initial mesh structure")[1].split("Starting time integration")[0]
        grids={int(k):int(v) for k,v in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",initial)}
        if deep:
            assert all(lev<=22 and count==0 for lev,count in grids.items() if lev>14)
            grids={lev:count for lev,count in grids.items() if lev<=14}
        assert set(grids)==set(range(1,finest+1))
        assert all(grids[k]==8**(k-1) for k in range(1,9))
        reg=json.loads(Path("registration.json").read_text())
        assert reg["finest_ic"]==finest and grids[finest]*8==reg["levels"][str(finest)]["marked_cells"]
        assert reg["physical_oct_estimate"]<=sum(grids.values())<20000000
        old=dict(leaves=1+7*sum(grids.values()),final_scale_factor=.01000222816632185)
    else:
        old=json.loads(Path("baseline.json").read_text())
    expected=json.loads(Path("masks.json").read_text())[str(finest)]["mass"]
    pub=records(log,"RAR_QUMOND_PUBLICATION_V1",10)
    assert pub.shape==(3,10) and np.all(pub[:,2]==old["leaves"])
    assert np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
    if cross:
        mode=sys.argv[2] if len(sys.argv)>2 else "qumond"
        assert mode in ("qumond","newton")
        assert np.all(pub[:,4]==0) if mode=="newton" else pub[0,4]>0
        assert np.isfinite(pub).all() and np.all(pub[:,-1]>0)
        for lev in range(8,finest+1):
            for field in ("deltab","velbx","velby","velbz"):
                assert f"Reading file ic{lev}/ic_{field}" in log
    else:
        np.testing.assert_allclose(pub[:,-1],old["rms_force"],rtol=5e-8,atol=0)
    inv=re.sub(r"RAR_GLOBAL_INVENTORY_V([12])\s*",r"RAR_GLOBAL_INVENTORY_V\1",log)
    data=[]
    for label in ("before_native_return","after_native_return","before_native_seed","after_native_seed",
                  "before_native_birth","after_native_birth"):
        r,=records(inv,"RAR_GLOBAL_INVENTORY_V1"+label,34)
        assert r[2]==19 and r[22]==old["leaves"] and not np.any(r[23:])
        data.append(r)
    heat=records(inv,"RAR_GLOBAL_INVENTORY_V2after_cooling",36)
    np.testing.assert_array_equal(np.sort(heat[:,3]),np.arange(8,23 if deep else finest+1))
    if deep:
        # The cooling loop reports the global totals even on empty levels.
        before=records(inv,"RAR_GLOBAL_INVENTORY_V2before_cooling",36)
        np.testing.assert_array_equal(before[:,:5],heat[:,:5])
        assert np.isfinite(before).all()
        np.testing.assert_array_equal(heat[:,24],old["leaves"])
        empty=heat[:,3]>14
        np.testing.assert_allclose(before[empty,5:],heat[empty,5:],rtol=1e-12,atol=0)
    assert np.all(heat[:,4]==19)
    data=np.array(data)
    np.testing.assert_allclose(data[:,1],old["final_scale_factor"],rtol=1e-12)
    if cross:
        assert np.isfinite(data).all() and np.isfinite(heat).all()
        np.testing.assert_allclose(data[:,3],1.,rtol=1e-5,atol=0)
        np.testing.assert_allclose(data[:,3],data[0,3],rtol=1e-10,atol=0)
        assert np.all(data[:,7]>0) and np.all(heat[:,9]>0)
        np.testing.assert_allclose(data[:,9]/data[:,3],.76,rtol=1e-6)
        np.testing.assert_allclose(data[:,10]/data[:,3],.24,rtol=1e-6)
    else:
        np.testing.assert_allclose(data[:,3],old["gas_mass"],rtol=1e-8)
        np.testing.assert_allclose(data[-1,7],old["final_gas_energy"],rtol=1e-6,atol=0)
    np.testing.assert_allclose(data[:,21],expected,rtol=1e-5,atol=0)
    assert 8/128<=data[0,20]/data[0,3]<=finest/128
    for j in (20,21):
        np.testing.assert_allclose(np.r_[data[:,j],heat[:,j+2]],data[0,j],rtol=1e-10,atol=0)
    extra={}
    if registered:
        end=records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
        assert end.shape==(1,5) and end[0,0]==0 and np.isfinite(end).all()
        np.testing.assert_allclose([end[0,2]-end[0,1],end[0,3]],.01,rtol=0,atol=1e-12)
        extra=dict(final_a=float(data[-1,1]),initial_grids=grids,dt=float(end[0,3]),
                   max_relative_residual=float(np.max(abs(pub[:,5:7]))))
    print(json.dumps(dict(**extra,mask_mass=data[-1,21],initial_mask_mass=expected,level_tag_mass=data[-1,20],
                          leaves=int(data[-1,22]),gas_mass=data[-1,3],energy=data[-1,7],
                          rms_force=pub[:,-1].tolist(),iterations=pub[:,3:5].astype(int).tolist()),indent=2))

if __name__=="__main__":
    {"inputs":compare_masks,"audit":audit,"cross":lambda:audit(True),
     "wide":lambda:audit(True,finest=11),"registered":lambda:audit(True),"deep":lambda:audit(True,True)}[sys.argv[1]]()
