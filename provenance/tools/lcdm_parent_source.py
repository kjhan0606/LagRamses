"""Linear LCDM source and baryon-only Newtonian input on the shared parent modes."""
import json
from pathlib import Path
import sys

import numpy as np

from qumond_noise_replay import noise
from qumond_parent_spectra import BOX, N, correlations, modes, spline


def support(n, box):
    if n<16 or n%2 or not np.isfinite(box) or box<=0:
        raise ValueError("Invalid parent mesh")
    m = np.rint(np.fft.fftfreq(n)*n).astype(int)
    r2 = m[:,None,None]**2 + m[None,:,None]**2 + np.arange(n//2+1)[None,None,:]**2
    mask = (r2>0)&(r2<=49)
    z,y,x = np.where(mask)
    wave = np.array([x,m[y],m[z]])*(2*np.pi/box)
    return mask,wave,np.linalg.norm(wave,axis=0),np.where(x==0,1.,2.)


def compare(archive,norm,n=N):
    mask,wave,k,w = support(n,BOX)
    cfg = norm["lcdm"]
    q = norm["qumond_baryon_only_gr"]
    ref = norm["reference"]
    if (ref["z"],ref["h"],cfg["omega_m"],q["omega_m"])!=(49,.6736,.315,.0493017):
        raise ValueError("Different parent cosmology")
    fb = q["omega_m"]/cfg["omega_m"]
    white = noise(archive/"work_lcdm/wnoise_0008.bin",mask,n)
    amplitude = white*np.sqrt(ref["force_pnorm"]*(2*np.pi/BOX)**3*k**ref["n_s"])
    def field(name,branch="lcdm"):
        settings = cfg if branch=="lcdm" else q
        raw = modes(archive/("ics_"+branch)/"level_008"/("ic_"+name),mask,settings["omega_m"])
        return raw*np.sqrt(ref["force_pnorm"]/settings["music_pnorm"])

    def divergence(prefix):
        return sum(-1j*axis*field(prefix+label) for label,axis in zip("xyz",wave,strict=True))

    c = divergence("posc")
    b = field("deltab")
    total = fb*b+(1-fb)*c
    vc,vb = [divergence(prefix)/cfg["music_vfact_km_s_per_Mpc_h"] for prefix in ("velc","velb")]
    table = np.loadtxt(archive/"lcdm_control_transfer_out_z49.dat")
    def target(column):
        return amplitude*spline(table,column,k)

    # Proper peculiar acceleration in m/s². k is in h/Mpc and H0 in km/s/Mpc.
    factor = 1.5*(100*ref["h"])**2*(1+ref["z"])**2/(ref["h"]*k)*1.e6/3.085677581491367e22
    gas = factor*q["omega_m"]*b
    dark = factor*(cfg["omega_m"]-q["omega_m"])*c
    baryon_seed = factor*q["omega_m"]*field("deltab","qumond")
    def rms(a):
        return float(np.sqrt(w@abs(a)**2))

    result = []
    for lo,hi in ((0,2),(2,4),(4,7),(0,7)):
        length = np.rint((k*BOX/(2*np.pi))**2)
        select = (length>lo**2)&(length<=hi**2)
        def check(a,b):
            return correlations(a[select],b[select],w[select])
        tests = dict(cdm_density=check(c,target(1)),gas_density=check(b,target(2)),
                     cdm_convergence=check(vc,target(10)),gas_convergence=check(vb,target(11)),
                     total_density=check(total,target(6)),
                     total_convergence=check(fb*vb+(1-fb)*vc,fb*target(11)+(1-fb)*target(10)))
        forces = {key:rms(np.where(select,value,0.)) for key,value in
                  (("lcdm_gas",gas),("lcdm_cdm",dark),("lcdm_total",gas+dark),("qumond_newtonian_input",baryon_seed))}
        result.append(dict(mode_radius_open_closed=[lo,hi],modes=int(w[select].sum()),transfer_checks=tests,
                           acceleration_rms_m_s2=forces,gas_cdm=check(gas,dark),
                           baryon_seed_vs_lcdm=check(baryon_seed,gas+dark)))
    return dict(bands=result,baryon_fraction_lcdm=fb,redshift=49,box_Mpc_h=BOX,
                scope="Linear GR seeds before restriction. No particle deposition, QUMOND boost or evolution.")


if __name__=="__main__":
    result = compare(Path(sys.argv[1]),json.loads(Path("normalization.json").read_text()))
    with Path("linear_source.json").open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
