"""Project the z49 QUMOND gravity of two alternative baryon seeds on the same periodic modes."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn

from lcdm_parent_source import support
from qumond_parent_spectra import N, BOX, modes
from qumond_parent_force import spectral_gap

A0 = 1.2e-10  # m/s^2
UNITS = 3.085677581491367e22  # m per Mpc


def ceiling(newton_rms, a0=A0):
    """L2 bound for a zero-external-field periodic simple-nu solution."""
    if min(newton_rms, a0)<0 or not np.isfinite([newton_rms,a0]).all():
        raise ValueError("Invalid acceleration")
    return newton_rms/2 + np.sqrt(newton_rms*(newton_rms/4+a0))


def rms(vector):
    return float(np.sqrt(np.sum(vector*vector)/np.prod(vector.shape[:-1])))


def sources(archive, reader):
    norm=json.loads((reader/"normalization.json").read_text())
    ref=norm["reference"]
    q=norm["qumond_baryon_only_gr"]
    l=norm["lcdm"]
    if (ref["z"],ref["h"],l["omega_m"],q["omega_m"])!=(49,.6736,.315,.0493017):
        raise ValueError("Unexpected epoch or background")
    mask,kvec,k,weight=support(N,BOX)
    assert weight.sum()==1418
    def read(branch,name):
        cfg=q if branch=="qumond" else l
        f=archive/("ics_"+branch)/"level_008"/("ic_"+name)
        return modes(f,mask,cfg["omega_m"])*np.sqrt(ref["force_pnorm"]/cfg["music_pnorm"])
    cold=sum(-1j*ki*read("lcdm","posc"+axis) for axis,ki in zip("xyz",kvec,strict=True))
    gas=read("lcdm","deltab")
    baryon=read("qumond","deltab")
    scale=1.5*(100*ref["h"])**2*(1+ref["z"])**2*1.e6/(ref["h"]*k*UNITS)
    coefficients=dict(lcdm_gas=scale*q["omega_m"]*gas,
                      lcdm_cdm=scale*(l["omega_m"]-q["omega_m"])*cold,
                      qumond_newtonian_input=scale*q["omega_m"]*baryon)
    coefficients["lcdm_total"]=coefficients["lcdm_gas"]+coefficients["lcdm_cdm"]
    expected=json.loads((reader/"linear_source.json").read_text())["bands"][-1]
    assert expected["modes"]==1418 and expected["mode_radius_open_closed"]==[0,7]
    for key,c in coefficients.items():
        np.testing.assert_allclose(np.sqrt(weight@abs(c)**2),expected["acceleration_rms_m_s2"][key],
                                   rtol=1.e-12,atol=0)
    j=np.rint(kvec*BOX/(2*np.pi)).astype(int)
    return j,{key:1j*kvec/k*c for key,c in coefficients.items()},weight


def synthesize(j,coef,n):
    """Sample the same periodic field at target cell centres. No new small-scale power."""
    if n%2 or np.max(abs(j))>=n//2 or j.shape!=coef.shape or j.shape[0]!=3:
        raise ValueError("Invalid spectral support")
    phase=np.exp(1j*np.pi*np.sum(j,axis=0)*(1/n-1/N))
    spec=np.zeros((n,n,n//2+1),complex)
    parts=[]
    for component in coef:
        spec[tuple(j[::-1])]=component*phase
        parts.append(irfftn(spec,workers=1,norm="forward"))
    return np.stack(parts,axis=-1)


def recover(j,grid):
    n=len(grid)
    phase=np.exp(-1j*np.pi*np.sum(j,axis=0)*(1/n-1/N))
    return phase*np.array([rfftn(grid[...,i],workers=1,norm="forward")[tuple(j[::-1])] for i in range(3)])


def measure(newton,target,j,weight,a0=A0):
    """Compare full fields including nonlinear harmonics and coefficients on the input support."""
    total=newton+spectral_gap(newton,a0)
    r,x,y=rms(newton),rms(total),rms(target)
    if min(r,y)<=0 or not np.isfinite([r,x,y]).all():
        raise ValueError("Degenerate gravity comparison")
    m=np.linalg.norm(newton,axis=-1)
    pre=float(np.sqrt(np.mean((m/2+np.sqrt(m*(m/4+a0)))**2)))
    limit=ceiling(r,a0)
    if x>pre*(1+2.e-12) or pre>limit*(1+2.e-12):
        raise ValueError("Projection or norm inequality failed")
    keep=recover(j,total)
    same=float(np.sqrt(weight@np.sum(abs(keep)**2,axis=0)))
    gap=rms(total-target)
    dot=float(np.sum(total*target)/np.prod(total.shape[:-1]))
    alignment=dot/(x*y)
    np.testing.assert_allclose(gap**2,x*x+y*y-2*dot,atol=2.e-13*(x*x+y*y),rtol=2.e-12)
    if same>x*(1+2.e-12) or gap/y+2.e-12<max(0.,1-limit/y):
        raise ValueError("Invalid common-mode or gap norm")
    return dict(newton_rms=r,algebraic_rms=pre,upper_bound=limit,qumond_rms=x,
                retained_rms=same,outside_input_power_fraction=max(0.,1-(same/x)**2),
                upper_bound_over_lcdm=limit/y,qumond_over_lcdm=x/y,
                alignment=alignment,gap_over_lcdm=gap/y),keep


def run(archive,reader):
    j,terms,w=sources(archive,reader)
    cases={"baryon_only_gr":"qumond_newtonian_input","lcdm_baryon_control":"lcdm_gas"}
    last={}
    out={}
    for n in (32,64,128):
        row=out[n]={}
        def reconstruct(key):
            g=synthesize(j,terms[key],n)
            np.testing.assert_allclose(recover(j,g),terms[key],atol=np.max(abs(terms[key]))*2.e-13,rtol=0)
            np.testing.assert_allclose(rms(g)**2,w@np.sum(abs(terms[key])**2,axis=0),rtol=2.e-12,atol=0)
            return g
        target=reconstruct("lcdm_total")
        row["lcdm_rms"]=rms(target)
        for name,key in cases.items():
            field=reconstruct(key)
            val,coef=measure(field,target,j,w)
            if name in last:
                diff=np.sqrt(w@np.sum(abs(coef-last[name])**2,axis=0))
                val["retained_relative_change"]=float(diff/val["retained_rms"])
            row[name]=val
            last[name]=coef
    return dict(redshift=49,units="m/s^2",a0=A0,mode_count=int(w.sum()),k_max_h_Mpc=7*2*np.pi/BOX,
                grids=out,scope="Periodic zero external field. Common primordial normalization. Linear LCDM density, before CIC or evolution.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(run(Path(sys.argv[1]),Path(sys.argv[2])),indent=2,allow_nan=False))
