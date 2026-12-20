"""Split the initial nonlinear QUMOND source into long, short and mixed contributions."""
import csv
import gc
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn, set_workers
from scipy.io import FortranFile

sys.path.insert(0, ".")
from peak_uniform_force import forces

# Use signed indices on the two complex axes. No selected mode is Nyquist.
axis = np.arange(-31,32)
index = np.ix_(axis,axis,np.arange(32))
k2 = sum(a*a for a in index)
weights = np.broadcast_to(np.where(index[2]==0,1.,2.),k2.shape)
long = (k2>0)&(k2<16)
short = (k2>=16)&(k2<32**2)
assert weights[long].sum()==250
bands = [(4,8),(8,16),(16,32),(4,32)]


def norm(a,mask=short):
    return np.sqrt(np.dot(weights[mask],abs(a[mask])**2))


def inner(a,b,mask):
    return np.dot(weights[mask],(a[mask]*b[mask].conj()).real)


def corr(a,b,mask):
    return inner(a,b,mask)/(norm(a,mask)*norm(b,mask))


def read(path):
    with FortranFile(path,'r') as f:
        h=f.read_record(np.uint8)
        assert h.size==48 and tuple(h[:12].view("<i4"))==(256,256,256)
        vals=h[12:].view("<f4")
        np.testing.assert_allclose(vals,[100/.6736/256,0,0,0,.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6)
        x=np.stack([f.read_reals("<f4").reshape(256,256) for _ in range(256)]).astype(float)
    assert np.isfinite(x).all()
    return x,vals


def sample(coef,n):
    # Evaluate one band-limited trigonometric polynomial at x_j = j/N.
    # The common arbitrary origin is the first stored sample.
    ft=np.zeros((n,n,n//2+1),complex)
    ft[index]=coef
    x=irfftn(ft,norm="forward")
    del ft
    np.testing.assert_allclose(rfftn(x,norm='forward')[index],coef,rtol=1e-10,atol=1e-18)
    return x


def evaluate(name,density,meta,info,expected=None):
    n=len(density)
    a,om,h0=map(float,meta[[4,5,7]])
    unit=(a*100/(h0/100)*3.08e22)/(a*a*3.08e22/(h0*1000))**2
    source=1.5*om*a*(density-density.mean())
    gn,gq,en,eq,extra=forces(source,1.2e-10/unit,return_extra=True)
    del source
    rms=np.array([np.linalg.norm(v)/n**1.5 for v in (gn,gq)])
    del gn,gq
    info[name]=dict(mesh=n,force_rms_code=rms.tolist(),poisson_residual=[en,eq])
    print(name,info[name],flush=True)
    if expected is not None:
        info[name]['relative_to_run']=(rms/expected-1).tolist()
        np.testing.assert_allclose(rms,expected,rtol=3.e-6,atol=0)
    phi=rfftn(extra,norm="forward")[index]
    # For the same discretization this is the divergence source of g_Q - g_N.
    return phi/(1.5*om*a)


def describe(label,f,s,l,rows):
    mix=f-s-l
    for lo,hi in bands:
        mask=(k2>=lo**2)&(k2<hi**2)
        nf,ns,nl,nm=[norm(t,mask) for t in (f,s,l,mix)]
        projections=[inner(t,f,mask)/nf**2 for t in (s,l,mix)]
        np.testing.assert_allclose(sum(projections),1.,rtol=0,atol=1.e-10)
        rows.append(dict(case=label,start=lo,stop=hi,full=nf,short_only=ns,long_only=nl,
                         mixed=nm,short_full_corr=corr(s,f,mask),long_full_corr=corr(l,f,mask),
                         mixed_over_short=nm/ns,full_minus_long_over_short=norm(f-l,mask)/ns,
                         full_minus_long_corr=corr(f-l,s,mask),projection_short=projections[0],
                         projection_long=projections[1],projection_mix=projections[2]))


def write(path,rows):
    with open(path,"x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for row in rows:
            assert all(np.isfinite(v) for v in row.values() if not isinstance(v,str))
            writer.writerow(row)


def main():
    audit=json.loads(Path('audit.json').read_text())
    checks,infos,rows,conv={},{},[],[]
    with open('reference.csv') as stream:
        ref={r["seed"]:np.array([float(r["n"]),float(r["q"])]) for r in csv.DictReader(stream)}
    for name in ('ic_velbx','ic_velby','ic_velbz','ic_deltab'):
        full,meta=read(Path('full',name))
        cut,h=read(Path('cut',name))
        np.testing.assert_array_equal(h,meta)
        ft=rfftn(full,norm="forward")
        modes=ft[index]
        ft[index]=np.where(long,0,modes)
        exact=irfftn(ft,norm="forward")
        del ft
        # The original writer transforms without normalization and divides
        # on inversion. 256**3 is a power of two.
        np.testing.assert_array_equal(cut,exact.astype('<f4'))
        error=np.linalg.norm(exact-cut)/np.linalg.norm(exact)
        np.testing.assert_allclose(error,audit['q/'+name]['rounding_over_remaining'],rtol=1.e-6)
        ct=rfftn(cut,norm="forward")[index]
        checks[name]=dict(rounding=error,relative_short_error=norm(modes-ct)/norm(modes),
                          short_correlation=corr(modes,ct,short),bands=[])
        for lo,hi in bands:
            m=(k2>=lo**2)&(k2<hi**2)
            checks[name]['bands'].append([lo,hi,norm(modes-ct,m)/norm(modes,m),corr(modes,ct,m)])
        print(name,checks[name],flush=True)
    # This is the density alone. Velocities have not entered the field solve.
    long_modes=np.where(long,modes,0)
    short_modes=np.where(short,modes,0)
    raw_long=sample(long_modes,256)
    np.testing.assert_allclose(full,raw_long+exact,rtol=0,atol=1e-16)
    f=evaluate('native_full',full,meta,infos,ref['full'])
    rounded=evaluate('native_cut',cut,meta,infos,ref['cut'])
    s=evaluate('native_exact',exact,meta,infos)
    l=evaluate('native_long',raw_long,meta,infos)
    describe("native",f,s,l,rows)
    err=norm(s-rounded)/norm(s)
    checks["relative_source_rounding_4_32"]=err
    assert err<1.e-5
    del full,cut,exact,raw_long
    mesh={}
    for n in (128,256,512):
        gc.collect()
        parts={}
        for label,coef in [('full',short_modes+long_modes),('short',short_modes),('long',long_modes)]:
            parts[label]=l if label=='long' and n==256 else evaluate(f'{label}_{n}',sample(coef,n),meta,infos)
        x,y,z=parts['full'],parts['short'],parts['long']
        describe(str(n),x,y,z,rows)
        mesh[n]=dict(**parts,mixed=x-y-z)
    for n in (128,256):
        for label,original in mesh[n].items():
            fine=mesh[2*n][label]
            for lo,hi in bands:
                m=(k2>=lo**2)&(k2<hi**2)
                conv.append(dict(component=label,coarse=n,fine=2*n,start=lo,stop=hi,
                                 relative_change=norm(fine-original,m)/norm(fine,m),
                                 correlation=corr(original,fine,m)))
    write("response.csv",rows)
    write("convergence.csv",conv)
    Path("checks.json").write_text(json.dumps(dict(inputs=checks,solves=infos),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    with set_workers(int(os.environ['SLURM_CPUS_PER_TASK'])):
        main()
