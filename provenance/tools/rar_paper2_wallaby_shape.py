"""Ideal discrimination from the full and detrended DR1 synthetic spectra."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular, toeplitz
from scipy.special import ndtr
import rar_paper2_wallaby_mock_velocity as m

def spectral_projection(response,field,radii,cov,dispersion,systemic,slope):
    velocity,edges,grid,tables=response
    centres=np.arange(15.,116.,20.)
    width=15.
    basis=np.exp(-.5*((velocity[:,None]-centres)/width)**2)
    basis-=basis[::-1].copy()
    np.testing.assert_allclose(basis,-basis[::-1],atol=1e-12)
    n=len(centres)
    # Each spatial dipole has n odd spectral components. Use exactly the
    # channel correlation used for the original first-moment noise calculation.
    joint={}
    for mode in m.NOISE_MODELS:
        col=np.zeros(len(velocity))
        col[0]=1.
        if mode==m.NOISE_MODELS[1]:
            col[1:3]=[2/3,1/6]
        channel=toeplitz(col)
        spectral=basis.T@channel@basis
        joint[mode]=np.kron(cov[mode]/(velocity@channel@velocity),spectral)
        np.linalg.cholesky(joint[mode])
    lookup={}
    for sigma in m.SIGMAS:
        prob=np.diff(ndtr((edges[None,:]-grid[:,None])/sigma),axis=1)
        hann=.25*prob[:,:-2]+.5*prob[:,1:-1]+.25*prob[:,2:]
        lookup[sigma]=hann@np.column_stack((velocity,basis))
        np.testing.assert_allclose(lookup[sigma][:,0],tables[sigma]["first"],atol=1e-10)
    def compress(curve,i,field=field):
        sigma=dispersion[i]
        stream,_=m.streaming_curve(curve,radii,field,sigma,slope[i])
        los=stream*field["cosine"]*np.sqrt(1-field["q"]**2)+systemic[i]
        # Deposit each centroid on the two adjacent response grid points.
        x=los-grid[0]
        left=x.astype(int)
        assert x.min()>=0 and left.max()+1<len(grid)
        frac=x-left
        weighted=np.array([np.bincount(left,w*(1-frac),minlength=len(grid))+
                           np.bincount(left+1,w*frac,minlength=len(grid)) for w in field["adjoint"]])
        spectra=weighted@lookup[sigma]
        if i == m.REFERENCE_COUNT:
            for j in range(n):
                direct=field['convolve_emission'](np.interp(los,grid,lookup[sigma][:,j+1]))
                np.testing.assert_allclose(np.sum(direct*field['weights'],axis=(1,2)),spectra[:,j+1],atol=1e-10)
        return spectra


    return compress,np.linalg.cholesky(joint["autocorrelation_hanning"])


def main(args,experiment=None):
    previous=np.load("dipole_predictions.npz")
    rows=[]
    pool={}
    signals={}
    alt={}
    if args.mismatch:
        import rar_paper2_wallaby_mismatch as cross
    names=[]
    sources=m.read(args.candidates);quality={r['name']:r for r in m.read(args.quality)}
    gas=m.read(args.hi_profiles);geometries={r['name']:r for r in m.read(args.geometries) if r['variant']=='r_outer'}
    mom={r['name']:r for r in m.read(args.mom_manifest)};chan={r['name']:r for r in m.read(args.chan_manifest)}
    calibration={r['name']:r for r in m.read(args.flux)}
    groups={r['name']:r['group_pgc'] for r in m.read(args.groups)}
    arrays=np.load(args.draws);rng=np.random.default_rng(20261219)
    # The joint reference and evaluation draws retain the same index
    # across galaxies (including the two objects sharing a group distance).
    draw_order=rng.permutation(4096)
    _=[rng.integers(m.REFERENCE_COUNT,2*m.REFERENCE_COUNT,size=m.MOCK_COUNT) for _ in range(2)]
    used=draw_order[:2*m.REFERENCE_COUNT]

    for i,source in enumerate(sources):
        if float(source['qflag'])!=0:continue
        name=source['name'];fit=geometries[name]
        data=m.read_maps(source,mom,chan,args.mom_dir,args.chan_dir)
        profile=[r for r in gas if r['name']==name and r['variant']=='nominal']
        field=m.spatial_setup(source,data,fit,profile)
        curves={p:{m:arrays[f'candidate{i}_{p}_{m}_kms'][used] for m in ('qumond','nfw')} for p in m.PRIORS}
        maximum=max(float(np.quantile(c,.999)) for p in curves.values() for c in p.values())
        window=maximum*np.sqrt(1-field['q']**2)*1.35+5*max(m.SIGMAS)+25.
        dv=m.C*m.CHANNEL_HZ/float(calibration[name]['freq'])
        response=m.channel_response(dv,window)
        rms=float(quality[name]['rms'])*float(calibration[name]['f_sum_corr'])/float(calibration[name]['f_sum'])
        cov={mode:m.noise_covariance(data,field,rms,response[0],mode) for mode in m.NOISE_MODELS}
        radii=(np.arange(int(source['full_stellar_annuli']))+.5)*field['beam']
        # Shared nuisance draws between gravity prescriptions. The outer
        # streaming slope bracket tests extrapolation beyond the last ring.
        dispersion=rng.choice(m.SIGMAS,len(used));systemic=rng.normal(0.,5.,len(used));outer_slope=rng.uniform(-.2,.2,len(used))
        names.append(name)
        for mode in m.NOISE_MODELS:
            np.testing.assert_allclose(cov[mode],previous[f"candidate{i}_{mode}_covariance"],rtol=1e-10,atol=1e-12)
        compress,chol=spectral_projection(response,field,radii,cov,dispersion,systemic,outer_slope)
        if experiment is not None:
            experiment.add(name,i,groups[name],curves,radii,field,dispersion,outer_slope,compress,chol,previous)
            continue
        ids=np.arange(len(used))
        x=(radii-radii.mean())/field["beam"]
        for p in m.PRIORS:
            q,h=[curves[p][model][ids] for model in ("qumond","nfw")]
            if args.mismatch:
                alt.update(cross.alternatives(name,i,p,arrays,used,h,q,x,radii,compress,field,dispersion,outer_slope))
            d=q-h
            residual=d-d.mean(axis=1)[:,None]-np.outer(d@x,x)/(x@x)
            np.testing.assert_allclose(np.diff(residual,n=2),np.diff(d,n=2),atol=1e-10)
            np.testing.assert_allclose(residual@x,0,atol=1e-10)
            for method,contrast in (("full",d),("affine",residual)):
                predictions=[]
                unsupported=[]
                for model,sign in (("qumond",1),("nfw",-1)):
                    speeds=(q+h+sign*contrast)/2
                    assert speeds.min()>0
                    obs=np.stack([compress(v,j) for v,j in zip(speeds,ids)])
                    if method=="full":
                        np.testing.assert_allclose(obs[:,:,0],previous[f"candidate{i}_{p}_{model}"][ids],atol=1e-9)
                    predictions.append(obs[:,:,1:].reshape(len(ids),-1))
                    unsupported.extend(m.streaming_curve(v,radii,field,dispersion[j],outer_slope[j])[1]
                                       for v,j in zip(speeds,ids))
                signals[name,p,method]=(predictions,chol@chol.T)
                white=solve_triangular(chol,(predictions[0]-predictions[1]).T,lower=True)
                d2=np.sum(white**2,axis=0)[m.REFERENCE_COUNT:]
                assert np.isfinite(d2).all()
                pool.setdefault((p,method),[]).append(d2)
                rows.append(dict(name=name,group=groups[name],prior=p,rings=len(x),method=method,
                    draws=len(d2),accuracy=ndtr(np.sqrt(d2)/2).mean(),
                    rms_kms_median=np.median(np.sqrt(np.mean(contrast[m.REFERENCE_COUNT:]**2,axis=1))),
                    max_unsupported_flux=np.max(np.reshape(unsupported,(2,-1))[:,m.REFERENCE_COUNT:])))
        print(name,"archived first moments checked",flush=True)
    assert len(names)==6 and names==json.loads(Path("contract.json").read_text())["sample"]
    if experiment is not None:
        return experiment.finish()
    summary=[]
    for (p,method),values in pool.items():
        for skip in ["all"]+sorted(set(groups[k] for k in names)):
            keep=[k for k,name in enumerate(names) if groups[name]!=skip]
            total=np.sqrt(np.sum(np.array(values)[keep],axis=0))
            summary.append(dict(prior=p,method=method,omit_group=skip,galaxies=len(keep),
                                draws=len(total),accuracy=ndtr(total/2).mean(),median_distance=np.median(total)))
    m.write("individual.csv",rows)
    m.write("joint.csv",summary)
    evaluate(signals,names,groups)
    if args.mismatch:
        cross.evaluate(signals,alt,names,groups)

def evaluate(signals,names,groups):
    """Use disjoint libraries and average likelihoods within each distance group."""
    from scipy.special import logsumexp
    result=[]
    n=m.REFERENCE_COUNT
    assert n==768
    labels=sorted(set(groups[g] for g in names))
    assert len(labels)==5
    for p in m.PRIORS:
        for method in ("full","affine"):
            for size in (384,768):
                rng=np.random.default_rng(20261221)
                scores=np.zeros((2,n))
                for label in labels:
                    # Common draw for galaxies sharing distance, independent between groups.
                    draw=n+rng.permutation(n)
                    joint=np.zeros((2,2,n,size))
                    for name in names:
                        if groups[name]!=label:
                            continue
                        means,cov=signals[name,p,method]
                        for truth in range(2):
                            y=means[truth][draw]*rng.choice([-1,1],size=(n,1))
                            y+=rng.standard_normal(y.shape)@np.linalg.cholesky(cov).T
                            for model in range(2):
                                joint[truth,model]+=m.loglikelihood(y,means[model][:size],cov)
                    scores+=logsumexp(joint[:,0],axis=-1)-logsumexp(joint[:,1],axis=-1)
                assert np.isfinite(scores).all()
                for j,true in enumerate(("qumond","nfw")):
                    signed=scores[j]*(1-2*j)
                    result.append(dict(prior=p,method=method,library=size,truth=true,draws=n,
                        correct=int(sum(signed>0)),median_signed_log_ratio=np.median(signed),
                        forced_accuracy=np.mean(signed>0)))
    m.write("unknown.csv",result)


def arguments():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('candidates','quality','hi_profiles','geometries','mom_manifest','chan_manifest','flux','groups','draws','mom_dir','chan_dir'):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--mismatch",action="store_true")
    return parser.parse_args()

if __name__=="__main__":
    main(arguments())
