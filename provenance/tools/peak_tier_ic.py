"""Generate matched MUSIC inputs and check absolute parent/child coordinates."""
from pathlib import Path
from filecmp import cmp
import json
import sys

import numpy as np
from peak_reference_zoom import config
from lcdm_g434_trace_density import grid


def prepare(mode):
    for name in (["old","base","tier","q"] if mode=="trial" else ["l","q"]):
        b = "q" if name=="q" else "l"
        cfg = config(f"wide/{b}/work/music.conf")
        root = Path(name)
        (root/"work").mkdir(parents=True)
        (root/"transfer_z99.dat").symlink_to(Path(f"wide/{b}/transfer_z99.dat").resolve(strict=True))
        setup, rng = cfg["setup"],cfg["random"]
        radius = 2.
        if mode=="trial":
            setup["levelmin"] = setup["levelmin_TF"] = "6"
            setup["levelmax"] = "9"
            setup["region_ellipsoid_center"] = "0.5078125, 0.5078125, 0.5078125"
            if name in ("tier","q"):
                setup["ellipsoid_padding[8]"] = "20"
            for lev in range(6,10):
                rng[f"seed[{lev}]"] = str(320130+lev)
            del rng["seed[10]"],rng["seed[11]"]
        else:
            assert mode=="pilot"
            setup["levelmax"] = "14"
            setup["ellipsoid_padding[11]"] = "92"
            assert rng["seed[8]"]=="../../parent/wnoise_0008.bin"
            for lev in range(12,15):
                rng[f"seed[{lev}]"] = str(20261155+lev)
        for axis in range(3):
            row = [0.,0.,0.]
            row[axis] = (2**int(setup["levelmin"])/radius)**2
            setup[f"region_ellipsoid_matrix[{axis}]"] = ", ".join(map(str,row))
        with (root/"work/music.conf").open("x") as out:
            cfg.write(out)


def inspect(root, lo, hi):
    rows = {}
    om = .0493017 if root=="q" else .315
    for lev in range(lo,hi+1):
        d = Path(root,"ics",f"level_{lev:03d}")
        fields = {p.name for p in d.glob("ic_*")}
        assert {"ic_refmap","ic_deltab","ic_velbx","ic_velby","ic_velbz"}<=fields
        assert ("ic_poscx" in fields)==(root!="q")
        mask, off = grid(d/"ic_refmap",99,lev,box_mpc_h=100.,omega_m=om)
        assert np.isin(mask,[0,1]).all() and mask.any()
        for field in fields:
            x, other = grid(d/field,99,lev,box_mpc_h=100.,omega_m=om)
            np.testing.assert_array_equal(other,off)
            assert x.shape==mask.shape and np.isfinite(x).all()
            if field=="ic_deltab":
                assert x.min()>-1
        # Mask at lev flags the parent of children on lev+1. All selected
        # fine sites must therefore belong to a flagged parent.
        xyz = np.argwhere(mask.T).astype(np.int32)
        if lev>lo:
            index = (xyz+off)//2-prev_off
            assert index.min()>=0 and (index<prev.shape[::-1]).all()
            assert (prev.T[tuple(index.T)]==1).all()
        if lev==hi:
            assert len(xyz)==8*rows[lev-1]["count"]
        margin = int(min(xyz.min(),(np.array(mask.shape[::-1])-1-xyz.max(axis=0)).min()))
        assert margin>=1, (lev,margin)
        rows[lev] = dict(count=len(xyz), offset=off.tolist(), shape=list(mask.shape[::-1]),
                         margin=margin, files=len(fields))
        prev,prev_off = mask,off
    return rows


def linear(root, lev):
    mask, off = grid(Path(root,"ics",f"level_{lev:03d}","ic_refmap"),99,lev,box_mpc_h=100.)
    return np.ravel_multi_index((np.argwhere(mask.T)+off).T,(2**lev,)*3)


def check(mode):
    lo,hi,b = (6,9,"tier") if mode=="trial" else (8,14,"l")
    report = {k:inspect(k,lo,hi) for k in (b,"q")}
    for lev in range(lo,hi+1):
        left,right = [Path(k,"ics",f"level_{lev:03d}","ic_refmap") for k in (b,"q")]
        lm,li = grid(left,99,lev,box_mpc_h=100.)
        qm,qi = grid(right,99,lev,box_mpc_h=100.,omega_m=.0493017)
        np.testing.assert_array_equal(li,qi)
        np.testing.assert_array_equal(lm,qm)
        assert cmp(f"{b}/work/wnoise_{lev:04d}.bin", f"q/work/wnoise_{lev:04d}.bin",shallow=False)
    if mode=="trial":
        report["base"] = inspect("base",lo,hi)
        paths = lambda root: {p.relative_to(root) for p in Path(root,"ics").glob("level_*/ic_*")}
        files = paths("old")
        assert files==paths("base")
        for f in files:
            assert cmp(Path("old")/f,Path("base")/f,shallow=False),f
        report["unchanged_files"] = len(files)
        for lev in (6,7):
            old, extended = linear("base",lev),linear(b,lev)
            assert len(extended)>len(old) and np.isin(old,extended).all()
        for lev in (8,9):
            np.testing.assert_array_equal(linear("base",lev),linear(b,lev))
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    {"prepare":prepare,"check":check}[sys.argv[1]](sys.argv[2])
