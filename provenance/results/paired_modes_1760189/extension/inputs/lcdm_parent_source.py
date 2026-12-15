"""Linear LCDM source and baryon-only Newtonian input on the shared parent modes."""
import json
from pathlib import Path
import sys

import numpy as np

from qumond_noise_replay import noise
from qumond_parent_spectra import BOX, N, correlations, modes, spline


def support(n, box, *, cutoff=7):
    if cutoff not in (7,15) or 2*cutoff>=n or n<16 or n%2 or not np.isfinite(box) or box<=0:
        raise ValueError("Invalid parent mesh")
    m = np.rint(np.fft.fftfreq(n)*n).astype(int)
    r2 = m[:,None,None]**2 + m[None,:,None]**2 + np.arange(n//2+1)[None,None,:]**2
    mask = (r2>0)&(r2<=cutoff**2)
    z,y,x = np.where(mask)
    wave = np.array([x,m[y],m[z]])*(2*np.pi/box)
    return mask,wave,np.linalg.norm(wave,axis=0),np.where(x==0,1.,2.)


def velocity_check(relative,wave,expected,direct,weights):
    """Physical gas minus CDM velocity in km/s. Both references are signed longitudinal amplitudes."""
    if (relative.shape!=wave.shape or wave.shape!=(3,len(weights))
            or expected.shape!=direct.shape or direct.shape!=weights.shape
            or not all(np.isfinite(v).all() for v in (relative,wave,expected,direct,weights))
            or min(weights)<=0 or np.any(np.linalg.norm(wave,axis=0)==0)):
        raise ValueError("Invalid velocity modes")
    direction = wave/np.linalg.norm(wave,axis=0)
    longitudinal = -1j*np.sum(direction*relative,axis=0)
    transverse = relative-1j*direction*longitudinal
    def rms(v):
        return float(np.sqrt(np.sum(weights*abs(v)**2)))
    measured = rms(relative)
    linear = rms(longitudinal)
    curl = rms(transverse)
    np.testing.assert_allclose(measured,np.hypot(linear,curl),rtol=1.e-12,atol=0)
    replay = longitudinal-expected
    conversion = expected-direct
    cross = 2*float(weights@(replay*conversion.conj()).real)
    error = rms(relative-1j*direction*direct)
    terms = [curl**2,rms(replay)**2,rms(conversion)**2,cross]
    # Cancellation in the vector subtraction costs O(eps * speed) in amplitude.
    # Propagate that absolute error to the squared norm, even for exact replay.
    rounding = 32*np.finfo(float).eps*(measured+rms(direct)+rms(expected))
    np.testing.assert_allclose(error**2,sum(terms),rtol=1.e-12,
                               atol=1.e-13*sum(map(abs,terms))+rounding*(2*error+rounding))
    return dict(vector_rms=measured,longitudinal_rms=linear,transverse_rms=curl,
                transfer_difference_rms=rms(expected),direct_transfer_rms=rms(direct),
                longitudinal_replay_error_rms=rms(replay),transfer_disagreement_rms=rms(conversion),
                twice_error_cross_km2_s2=cross,vector_error_vs_direct_rms=error)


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
    music = cfg["music_vfact_km_s_per_Mpc_h"]
    target_rate = cfg["target_vfact_km_s_per_Mpc_h"]
    scale = cfg["vfact_scale"]
    if not np.isfinite([music,target_rate,scale]).all() or min(music,target_rate,scale)<=0:
        raise ValueError("Invalid velocity conversion")
    np.testing.assert_allclose(music*scale,target_rate,rtol=1.e-12,atol=0.)
    cold,gas_velocity = [np.stack([field(prefix+axis) for axis in "xyz"]) for prefix in ("velc","velb")]
    vc,vb = [-1j*np.sum(wave*v,axis=0)/music for v in (cold,gas_velocity)]
    relative = (gas_velocity-cold)*scale
    table = np.loadtxt(archive/"lcdm_control_transfer_out_z49.dat")
    def target(column):
        return amplitude*spline(table,column,k)

    # CAMB columns 10,11 use -k v / H_conformal while 12 stores v_b-v_c in units of c.
    expected = target_rate*(target(11)-target(10))/k
    direct = -299792.458*target(12)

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
                           gas_minus_cdm_km_s=velocity_check(relative[:,select],wave[:,select],
                                                            expected[select],direct[select],w[select]),
                           acceleration_rms_m_s2=forces,gas_cdm=check(gas,dark),
                           baryon_seed_vs_lcdm=check(baryon_seed,gas+dark)))
    return dict(bands=result,baryon_fraction_lcdm=fb,redshift=49,box_Mpc_h=BOX,
                scope="Linear GR seeds before restriction. No particle deposition, QUMOND boost or evolution.")


if __name__=="__main__":
    result = compare(Path(sys.argv[1]),json.loads(Path("normalization.json").read_text()))
    with Path("linear_source.json").open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
