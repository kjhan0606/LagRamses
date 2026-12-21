"""Prepare the same wide L8-L11 initial patch in two calibrated MUSIC calculations."""
import hashlib
import json
from pathlib import Path
import numpy as np
from peak_reference_zoom import config
from lcdm_g434_trace_density import grid

tag = json.loads(Path("origin.json").read_text())
source = json.loads(Path("supply.json").read_text())
site, = [x for x in source["centres"] if x["rank"]==2]
assert site["negative_all_perturbations"] and site["xyz"]==tag["centre"]==[15,226,88]
assert tag["radius"]==12 and tag["count"]==7153
target = np.array(tag["centre"])
dx = (np.arange(256)[:,None]-target+128)%256-128
marked = dx[:,0,None,None]**2 + dx[None,:,1,None]**2 + dx[None,None,:,2]**2 <= 12**2
assert int(marked.sum())==7153 and hashlib.sha256(marked.tobytes()).hexdigest()==tag["mask_sha256"]
for b,om in (("q",.0493017),("l",.315)):
    mask,offset = grid(Path("tag_"+b,"ic8/ic_pvar_00013"),99,8,box_mpc_h=100.,omega_m=om)
    assert not offset.any()
    np.testing.assert_array_equal(marked,mask.T)
    cfg = config(f"template/{b}.conf")
    parent = config(f"parent/{b}/work/music.conf")
    assert cfg["cosmology"]==parent["cosmology"] and cfg["output"]==parent["output"]
    setup = cfg["setup"]
    for name in ("levelmin","levelmin_TF","force_pnorm","vfact_scale","boxlength","zstart"):
        assert setup[name]==parent["setup"][name]
    assert setup["region"]=="ellipsoid" and setup["require_transfer_k_coverage"]=="yes"
    assert setup["levelmax"]=="14" and setup["levelmin"]=="8"
    setup["levelmax"] = "11"
    setup["region_ellipsoid_center"] = ", ".join(map(str,(target+.5)/256))
    for i,row in enumerate(np.eye(3)*(256/14)**2):
        setup[f"region_ellipsoid_matrix[{i}]"] = ", ".join(map(str,row))
    rng = cfg["random"]
    assert rng["seed[8]"]=="../../parent/wnoise_0008.bin" and rng["restart"]=="no"
    for level in range(9,15):
        if level<=11:
            rng[f"seed[{level}]"] = str(20261164+level-9)
        else:
            del rng[f"seed[{level}]"]
    with Path(b,"work/music.conf").open("x") as f:
        cfg.write(f)
q,l = [config(f"{b}/work/music.conf") for b in "ql"]
assert q["random"]==l["random"]
assert q["output"]["grafic_gas_only"]=="yes" and l["output"]["grafic_gas_only"]=="no"
