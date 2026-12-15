"""DDO 52 quadrupole transfer on the existing 36 to 108 arcsec interval."""
from pathlib import Path
import sys
import numpy as np
from ddo52_force_resolution import source_inputs,mass_map
from ddo52_fixed_field import density_reference,discrete_reference,UNITS_TIME_S,A0_CGS,KPC_CM
from ngc1744_forces import midplane
from ddo133_phase import FACT
from ddo133_map_contrast import measure,read,write_csv,sample


def fields(source,path,ms,mg,n):
    rho=density_reference(path,source,n,[ms,mg])
    a0=A0_CGS*UNITS_TIME_S**2/source["unit_length_cm"]
    return {m+"_plane":midplane(force,source) for m,force in
            zip("gq",discrete_reference(rho,1/n,a0),strict=True)}


def main(base,out):
    prior=read(base/"ddo133_map_contrast_1755337/products/bounds.csv")
    row,=[z for z in prior if (z["task"],z["light"],z["gas"],z["mesh"])==("5","extended","robust","fine")]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        replay,_=measure(data,"extended_robust_fine_",32/512)
        for key in ("lower","upper","gap"):
            np.testing.assert_allclose(replay[key],float(row[key]),rtol=0,atol=1e-10)
    meta,source,light,angles,radii,primary=source_inputs()
    np.testing.assert_array_equal(angles[primary],[36,72,108])
    old=read(Path("provenance/results/ddo52_mean_response_1753906/radial.csv"))
    rows=[]
    archive={}
    out.mkdir()
    for gas in ("natural","robust"):
        path,ms,mg=mass_map(meta,gas)
        for n in (256,512):
            pitch=source["unit_length_cm"]/KPC_CM/n
            planes=fields(source,path,ms,mg,n)
            check=[z for z in old if z["map"]==gas and int(z["n"])==n and z["order"]=="1"]
            np.testing.assert_array_equal([float(z["arcsec"]) for z in check],angles)
            for name,col in (("g_plane","mean_B_si"),("q_plane","mean_Q_si")):
                g,_=sample(planes[name],radii,pitch)
                np.testing.assert_allclose(g/FACT,[float(z[col]) for z in check],rtol=1e-10,atol=1e-23)
            np.savez_compressed(out/f"{gas}_{n}.npz",**planes)
            for step in (1,9):
                a=np.arange(36,109,step,dtype=float)
                r=a*light["kpc_per_arcsec"]
                for tol in (.10,.05,.01):
                    result,cert=measure(planes,"",pitch,tol,r,a)
                    if cert is not None:
                        archive[f"{gas}_{n}_{step}_{round(100*tol)}"]=cert
                    rows.append(dict(gas=gas,n=n,step=step,tol=tol,**result))
                    print(rows[-1],flush=True)
    assert len(rows)==24
    write_csv(out/"bounds.csv",rows)
    np.savez_compressed(out/"witness.npz",**archive)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
