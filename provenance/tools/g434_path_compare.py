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
                       specific_thermal_km2_s2=energy[None,:])

def rms(x):
    return float(np.sqrt(np.mean(np.sum(x*x,axis=0))))

def compare(q,f):
    result={}
    for key,x in f.items():
        y=q[key]
        # Center each component separately. A large uniform mode can
        # otherwise obscure a mismatch of the spatial patterns.
        xs=x-x.mean(axis=1,keepdims=True)
        ys=y-y.mean(axis=1,keepdims=True)
        sx,sy=rms(xs),rms(ys)
        cross=float(np.mean(np.sum(xs*ys,axis=0)))
        corr=cross/(sx*sy) if sx and sy else None
        if corr is not None:
            assert abs(corr)<=1+1e-12
        np.testing.assert_allclose(rms(xs-ys)**2,sx*sx+sy*sy-2*cross,atol=1e-12*(sx*sx+sy*sy),rtol=1e-12)
        result[key]=dict(lcdm_rms=rms(x),qumond_rms=rms(y),distance=rms(x-y),
                         lcdm_scatter=sx,qumond_scatter=sy,centered_distance=rms(xs-ys),
                         centered_correlation=corr)
    return result

def test():
    x=np.array([[1.,2.,3.],[3.,1.,2.],[0.,0.,0.]])
    y=4-2*x
    test=compare({"v":y},{"v":x})["v"]
    np.testing.assert_allclose(test["centered_correlation"],-1)
    np.testing.assert_allclose(test["centered_distance"],3*test["lcdm_scatter"])
    assert compare({"v":x},{"v":x})["v"]["distance"]==0

def initial(path,mask,reg,reference):
    from g434_initial_velocity import velocity
    from g434_matched_density import grafic_density
    delta,header=grafic_density(path/"ic_deltab")
    density=delta[mask]
    v=np.stack([velocity(path/f"ic_velb{axis}",reg,header)[mask] for axis in "xyz"]).astype(float)
    assert (density>-1).all()
    np.testing.assert_allclose(np.average(v,weights=1+density,axis=1),
                               reference["initial_zoom_mask"]["bulk_kms"],rtol=1e-10,atol=1e-12)
    return header,dict(delta=density[None,:],velocity_kms=v)

def main(args):
    test()
    m1,m2,qpath,fpath,pair=map(Path,args)
    mask,reg=refmap(m1)
    other,reg2=refmap(m2)
    np.testing.assert_array_equal(mask,other)
    np.testing.assert_array_equal(reg,reg2)
    mask=mask.astype(bool)
    ref=json.loads(pair.read_text())
    assert mask.sum()==ref["mask_cells"]==15116
    if qpath.is_dir() and fpath.is_dir():
        hq,q=initial(qpath,mask,reg,ref["QUMOND"])
        hf,f=initial(fpath,mask,reg,ref["LCDM"])
        np.testing.assert_allclose(hq["aexp"],.01,rtol=1e-7,atol=0)
        for key in ("aexp","cell_mpc","origin_mpc","h0"):
            np.testing.assert_array_equal(hq[key],hf[key])
        print(json.dumps(dict(mask_cells=int(mask.sum()),headers=dict(qumond=hq,lcdm=hf),
                              redshift=1/hq["aexp"]-1,fields=compare(q,f)),indent=2,allow_nan=False))
        return
    hq,q=project(qpath,mask,ref["QUMOND"])
    hf,f=project(fpath,mask,ref["LCDM"])
    for field in ("aexp","physical_box_kpc","h0"):
        np.testing.assert_allclose(hf[field],hq[field],rtol=1e-9,atol=0)
    # The standard deck uses the GRAFIC binary32 value. The baryon-only
    # deck gives omega_b in decimal but reads omega_m from GRAFIC.
    ob=0.0493017
    grafic_ob=float(np.float32(ob))
    assert hf["omega_b"]==hq["omega_m"]==grafic_ob and hq["omega_b"]==ob
    assert hf["omega_m"]==float(np.float32(.315))
    headers=dict(qumond=hq,lcdm=hf)
    print(json.dumps(dict(mask_cells=int(mask.sum()),headers=headers,redshift=1/hq["aexp"]-1,
                          fields=compare(q,f)),indent=2,allow_nan=False))

if __name__=="__main__":
    main(sys.argv[1:])
