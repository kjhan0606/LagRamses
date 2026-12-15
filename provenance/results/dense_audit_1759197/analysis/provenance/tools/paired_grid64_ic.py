"""Refresh the two AMR levels from the original 256^3 restricted parent."""
import json
from pathlib import Path
import sys

import numpy as np

from paired_parent_ic import average, store, CDM, GAS, support, modes, N, BOX
from paired_parent_cic import staged


def make(archive, previous, medium, root):
    mask, wave, _, weights = support(N, BOX)
    norm = json.loads((previous/"normalization.json").read_text())
    if N!=256 or weights.sum()!=1418 or norm["reference"]["z"]!=49:
        raise ValueError("Wrong epoch or mode support")
    root.mkdir()
    report = {}
    for branch,key,omega in (("lcdm","lcdm",.315),("qumond","qumond_baryon_only_gr",.0493017)):
        cfg = norm[key]
        if cfg["omega_m"]!=omega:
            raise ValueError("Changed cosmology")
        amp = np.sqrt(norm["reference"]["force_pnorm"]/cfg["music_pnorm"])
        v = cfg["vfact_scale"]
        np.testing.assert_allclose(v*cfg["music_vfact_km_s_per_Mpc_h"],cfg["target_vfact_km_s_per_Mpc_h"],rtol=1.e-12)
        report[branch] = result = {}
        folders = {6:root/branch/"ic6",7:root/branch/"ic7"}
        for lev,folder in folders.items():
            folder.mkdir(parents=True)
            ref = np.zeros((2**lev,)*3)
            if lev==6:
                ref[24:40,24:40,24:40] = 1
            result[lev] = {"refmap":store(folder/"ic_refmap",ref,omega)}
        for field in GAS+(CDM if branch=="lcdm" else ()):
            name = "ic_"+field
            coeff = modes(archive/("ics_"+branch)/"level_008"/name,mask,omega)
            coeff *= amp*(v if field.startswith("vel") else 1.)
            cube = {l:average(coeff,wave,N,2**l) for l in folders}
            block = cube[7].reshape(64,2,64,2,64,2).mean(axis=(1,3,5))
            np.testing.assert_allclose(block,cube[6],rtol=0,atol=1.e-12*np.max(abs(cube[7])))
            for lev,folder in folders.items():
                info = store(folder/name,cube[lev],omega)
                if info["rms"]<=0 or (field=="deltab" and info["min"]<=-.9):
                    raise ValueError("Invalid amplitude or density")
                result[lev][field] = info
            if (folders[6]/name).read_bytes()!=(medium/"paired"/branch/"ic6"/name).read_bytes():
                raise ValueError("The overlapping GRAFIC field changed")
        if branch=="lcdm":
            result["uniform_cic"] = {l:staged(f,2**l) for l,f in folders.items()}
    return report


if __name__=="__main__":
    report=make(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),Path("paired"))
    with Path("grids.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")
