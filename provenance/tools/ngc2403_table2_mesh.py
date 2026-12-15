"""Replay the 256 kpc FR02 pilot, then halve the cell width at fixed halo."""
import json
from pathlib import Path
import sys

import numpy as np

from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc
from ngc2403_frozen_bends import M_PER_KPC, frozen_bends


def audit_bends(bends, archived, sigma):
    q = np.asarray(bends["qumond_dex"])
    n = np.asarray(bends["nfw_dex"])
    if (q.shape != (2,) or n.shape != (2,9) or not np.isfinite(q).all()
            or not np.isfinite(n).all() or not 0 < sigma < np.inf):
        raise ValueError("Expected paired grids and nine physical haloes")
    for key in ("inner_kpc", "outer_kpc", "weights", "halo_offsets_dex"):
        np.testing.assert_allclose(bends[key], archived[key], atol=1e-13, rtol=0)
    np.testing.assert_allclose(q[:1], archived["qumond_dex"], atol=1e-9, rtol=0)
    np.testing.assert_allclose(n[:1], archived["nfw_dex"], atol=1e-9, rtol=0)
    gap = q[:,None] - n
    # Independent mesh choice for each model, identical physical halo in both columns.
    crossed = q[:,None,None]-n[None,:,:]
    lo, hi = crossed.min(axis=(0,1)), crossed.max(axis=(0,1))
    return dict(nominal_index=4, matched_gap_dex=gap.tolist(),
                gap_change_dex=(gap[1]-gap[0]).tolist(),
                matched_gap_over_diagonal=(gap/sigma).tolist(),
                crossed_min_dex=lo.tolist(), crossed_max_dex=hi.tolist(),
                same_sign_by_halo=((lo>1e-12)|(hi< -1e-12)).tolist())


def run(root, workers):
    source = root/"rar_ngc2403_fr02_recovery_20261108/gate512"
    contract = json.loads((source/"source_contract.json").read_text())
    units = json.loads((root/"ngc2403_ml_newton_1284238/summary.json").read_text())["newtonian_fields"][0]
    if not np.isclose(contract["unit_length_cm"]/KPC_CM,64) or units["nmesh"] != 512:
        raise ValueError("Unexpected code units")
    stars, gas = [np.loadtxt(source/name,skiprows=1) for name in ("star_profile_code.dat","hi_profile_code.dat")]
    archive = json.loads((root/"ngc2403_bend_data_1749496/bends.json").read_text())
    table = np.genfromtxt(root/"ngc2403_external_halo_1324385/rings.csv",delimiter=",",names=True)
    for ml in (.5,.7):
        ref = table[table["stellar_ml"]==ml]
        r = ref["radius_kpc"]
        if len(r)!=64 or not np.all(np.diff(r)>0) or (r>=10).sum()!=22:
            raise ValueError("Changed ring grid")
        dark = ref["vnfw"]**2-ref["vbar"]**2
        if not np.all(dark>0):
            raise ValueError("Invalid fixed halo")
        archived, = [a["model"] for a in archive["cases"] if a["stellar_ml"]==ml]
        grids = []
        for mesh in (2048,4096):
            dx = 256/mesh
            masses,b,q = solve_disc(stars,gas,contract,ml,mesh//2,r,units["unit_time_s"],workers,dx=dx/64)
            n = np.sqrt(b*b+dark)
            if mesh==2048:
                for key, actual in (("vbar",b),("vqumond",q),("vnfw",n)):
                    np.testing.assert_allclose(actual,ref[key],atol=1e-6,rtol=0)
            factor = 1.e6/(r*M_PER_KPC)
            outer = {name:float(np.mean((v-ref["vobs"])[r>=10])) for name,v in (("qumond",q),("nfw",n))}
            grids.append(dict(mesh=mesh,cell_kpc=dx,stellar_gas_msun=masses,spherical_radii_kpc=r.tolist(),
                              newtonian_midplane_m_s2=(b*b*factor).tolist(),qumond_midplane_m_s2=(q*q*factor).tolist(),
                              nominal_nfw_kms=n.tolist(),outer_mean_residual_kms=outer))
            print(ml,mesh,outer,flush=True)
        bends = frozen_bends(root,r,grids)
        sigma = archive["observation"]["linear_diagonal_dex"]
        report = audit_bends(bends,archived,sigma)
        with Path(f"mesh_{ml:.1f}.json").open("x") as stream:
            json.dump(dict(ml=ml,box_kpc=256,grids=grids,bends=bends,sigma_dex=sigma,comparison=report),
                      stream,indent=2,allow_nan=False)


if __name__=="__main__":
    run(Path("provenance/results"),int(sys.argv[1]))
