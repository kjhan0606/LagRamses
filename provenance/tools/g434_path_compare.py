"""Compare matched gas fields on a fixed level-eight mesh in the initial zoom mask."""
from pathlib import Path
import json
import sys

import numpy as np
from g434_matched_velocity import snapshot_gas_moments
from g434_matched_thermal import refmap

def project(path, mask, reference):
    # Integrate over all leaves before dividing by cell gas mass. Internal
    # energy comes from leaf pressures and excludes unresolved bulk motion.
    grid,header=snapshot_gas_moments(path,include_forces=True)
    cells=grid[:,mask]
    mean=grid[0].mean()
    del grid
    mass=cells[0]
    velocity=cells[1:4]/mass
    energy=cells[4]/((5/3-1)*mass)
    stats=reference["regions"]["initial_zoom_mask"]
    np.testing.assert_allclose(header["aexp"],reference["aexp"],rtol=1e-12,atol=0)
    np.testing.assert_allclose(mass.sum(),stats["gas_mass_code"],rtol=1e-9,atol=0)
    np.testing.assert_allclose(np.average(velocity,axis=1,weights=mass),stats["bulk_velocity_kms"],rtol=1e-9,atol=1e-10)
    np.testing.assert_allclose(np.average(energy,weights=mass),stats["internal_energy_km2_s2"],rtol=1e-9,atol=0)
    # Each common cell has equal volume. Remove the volume mean when
    # measuring spatial variation to avoid a coherent translation.
    return header,dict(delta=(mass/mean-1)[None,:],velocity_kms=velocity,
                       velocity_residual_kms=velocity-velocity.mean(axis=1,keepdims=True),
                       specific_thermal_km2_s2=energy[None,:])

def rms(x):
    return float(np.sqrt(np.mean(np.sum(x*x,axis=0))))

def compare(q,f,r=None):
    result={}
    for key,x in f.items():
        y=q[key]
        separation=rms(x-y)
        row=dict(fresh_rms=rms(x),qumond_rms=rms(y),fresh_qumond_distance=separation)
        if r is not None:
            z=r[key]
            drift=rms(z-x)
            second=rms(z-y)
            assert abs(second-separation)<=drift+1e-12*max(second,separation)
            row.update(restart_rms=rms(z),restart_qumond_distance=second,
                       restart_fresh_distance=drift,
                       path_over_model_distance=drift/separation if separation else None)
        result[key]=row
    return result

def main(args):
    m1,m2,qpath,fpath,pair,*late=map(Path,args)
    mask,reg=refmap(m1)
    other,reg2=refmap(m2)
    np.testing.assert_array_equal(mask,other)
    np.testing.assert_array_equal(reg,reg2)
    mask=mask.astype(bool)
    ref=json.loads(pair.read_text())
    assert mask.sum()==ref["mask_cells"]==15116
    hq,q=project(qpath,mask,ref["QUMOND"])
    hf,f=project(fpath,mask,ref["LCDM"])
    for field in ("aexp","physical_box_kpc","omega_b","h0"):
        np.testing.assert_allclose(hf[field],hq[field],rtol=1e-9,atol=0)
    assert hf["omega_m"]>hf["omega_b"] and abs(hq["omega_m"]-hq["omega_b"])<1e-8
    headers=dict(qumond=hq,fresh=hf)
    r=None
    if late:
        rpath,pair2=late
        second=json.loads(pair2.read_text())
        assert second["QUMOND"]==ref["QUMOND"]
        hr,r=project(rpath,mask,second["LCDM"])
        for field in ("aexp","physical_box_kpc","omega_m","omega_b","h0"):
            np.testing.assert_allclose(hr[field],hf[field],rtol=1e-9,atol=0)
        headers["restart"]=hr
    else:
        # Synthetic offsets on the actual fields exercise the third path.
        check=compare(q,f,{k:x+.25*(q[k]-x) for k,x in f.items()})
        for row in check.values():
            np.testing.assert_allclose(row["path_over_model_distance"],.25,rtol=1e-10,atol=0)
    print(json.dumps(dict(mask_cells=int(mask.sum()),headers=headers,redshift=1/hq["aexp"]-1,
                          restart_measured=r is not None,fields=compare(q,f,r)),indent=2,allow_nan=False))

if __name__=="__main__":
    main(sys.argv[1:])
