"""Finite-volume sensitivity of the periodic z49 seed comparison."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn

from paired_seed_force import A0, BOX, N, UNITS, ceiling, measure, sources, synthesize
from qumond_parent_spectra import spline
from qumond_noise_replay import noise
from lcdm_parent_source import support


def shells(r):
    """Multiplicity of each squared integer radius in the sphere of radius r."""
    if not isinstance(r,int) or not 1<=r<=224:
        raise ValueError("Invalid cutoff")
    one=np.zeros(1+r*r,dtype=np.int64)
    one[np.arange(1,r+1)**2]=2
    one[0]=1
    # Add only occupied squares to avoid FFT roundoff in the exact counts.
    cnt=one.copy()
    for _ in range(2):
        old=cnt
        cnt=old.copy()
        for j in range(1,r+1):
            cnt[j*j:]+=2*old[:-j*j]
    if r<=14:
        z,y,x=np.ogrid[-r:r+1,-r:r+1,-r:r+1]
        np.testing.assert_array_equal(cnt,np.bincount((z*z+y*y+x*x).ravel())[:r*r+1])
    occupied=np.flatnonzero(cnt)[1:]
    return occupied,cnt[occupied]


def amplitudes(length,k,tables,ref):
    """Scalar coefficients along i k-hat per unit-variance complex Gaussian mode."""
    l,q=tables
    primordial=np.sqrt(ref["force_pnorm"]*(2*np.pi/length)**3*k**ref["n_s"])
    force=1.5*(100*ref["h"])**2*(1+ref["z"])**2*1.e6/(ref["h"]*k*UNITS)
    gas=.0493017*spline(l,2,k)
    cold=(.315-.0493017)*spline(l,1,k)
    return {name:force*primordial*t for name,t in
            (("lcdm_total",cold+gas),("lcdm_gas",gas),("qumond_newtonian_input",.0493017*spline(q,2,k)))}


def expected(mult,tables,ref):
    j2,w=shells(7*mult)
    k=2*np.pi/(BOX*mult)*np.sqrt(j2)
    terms=amplitudes(BOX*mult,k,tables,ref)
    rows={}
    for label,keep in (("full",j2>0),("original_band",j2>=mult*mult)):
        def dot(a,b):
            return float(w[keep]@(a[keep]*b[keep]))
        target=terms["lcdm_total"]
        target_rms=np.sqrt(dot(target,target))
        row=rows[label]=dict(modes=int(w[keep].sum()),lcdm_total=target_rms)
        for key in ("lcdm_gas","qumond_newtonian_input"):
            g=terms[key]
            value=np.sqrt(dot(g,g))
            row[key]=dict(newton_rms=value,upper_bound_over_lcdm=ceiling(value)/target_rms,
                          linear_alignment=dot(g,target)/(value*target_rms))
    rows["long_wave_share_of_newtonian_power"]={}
    for key,g in terms.items():
        use=j2<mult*mult
        rows["long_wave_share_of_newtonian_power"][key]=float((w[use]@g[use]**2)/(w@g**2))
    return rows


def ensemble(archive,reader):
    ref=json.loads((reader/"normalization.json").read_text())["reference"]
    tables=[np.loadtxt(archive/(name+"_transfer_out_z49.dat")) for name in ("lcdm_control","qumond_baryon")]
    j,recorded,w=sources(archive,reader)
    mask,vec,k,w2=support(N,BOX)
    np.testing.assert_array_equal(w,w2)
    white=noise(archive/"work_lcdm/wnoise_0008.bin",mask,N)
    terms=amplitudes(BOX,k,tables,ref)
    vectors={name:1j*vec/k*coef for name,coef in terms.items()}
    def norm(x):
        return float(np.sqrt(w@np.sum(abs(x)**2,axis=0)))
    errors={key:norm(vector*white-recorded[key])/norm(recorded[key]) for key,vector in vectors.items()}
    if not all(x<1.e-7 for x in errors.values()):
        raise ValueError(f"Failed signed replay {errors}")
    sizes={int(BOX*m):expected(m,tables,ref) for m in (1,2,4,8,16,32)}
    base=sizes[25]["full"]
    assert base["modes"]==1418
    np.testing.assert_allclose(base["lcdm_total"],norm(vectors["lcdm_total"]),rtol=1.e-12,atol=0)
    for name in ("lcdm_gas","qumond_newtonian_input"):
        np.testing.assert_allclose(base[name]["newton_rms"],norm(vectors[name]),rtol=1.e-12,atol=0)
    # Draw phases and amplitudes jointly from one real unit-variance field per pair.
    rng=np.random.Generator(np.random.PCG64(20261216))
    samples=[]
    for i in range(64):
        z=rfftn(rng.standard_normal((32,)*3),norm="ortho",workers=1)[tuple(j[::-1])]
        item={}
        for n in ((32,64) if i<8 else (32,)):
            target=synthesize(j,vectors["lcdm_total"]*z,n)
            row=item[n]={}
            for name in ("qumond_newtonian_input","lcdm_gas"):
                source=synthesize(j,vectors[name]*z,n)
                row[name]=measure(source,target,j,w,A0)[0]
        samples.append(item)
    summary={}
    for name in ("qumond_newtonian_input","lcdm_gas"):
        summary[name]={}
        for key in ("qumond_over_lcdm","alignment","gap_over_lcdm"):
            x=np.array([s[32][name][key] for s in samples])
            y=np.array([s[64][name][key] for s in samples[:8]])
            summary[name][key]=dict(p05_p50_p95=np.quantile(x,[.05,.5,.95]).tolist(),
                                     max_abs_resolution_change_first_eight=float(max(abs(y-x[:8]))))
    Path("draws.json").write_text(json.dumps(samples,indent=2,allow_nan=False)+"\n")
    return dict(replay_relative_errors=errors,expected_rms_by_box=sizes,gaussian_25=summary,
                scope="Fixed upper k at z49. Larger boxes give bounds on joint volume and ensemble RMS. No evolved systems.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(ensemble(Path(sys.argv[1]),Path(sys.argv[2])),indent=2,allow_nan=False))
