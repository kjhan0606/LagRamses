"""Compare odd spectral projections with the same six fixed spatial dipoles."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from scipy.linalg import toeplitz
from rar_paper2_dr2h_mock import setup,m

name,field,radii,curves,response,cov,dispersion,systemic,slope,order,reference,truth,rng,window=setup(
    *map(Path,sys.argv[1:3]))
baseline=np.load(sys.argv[3])
for key,value in dict(order=order,dispersion=dispersion,systemic=systemic,outer_slope=slope,**cov).items():
    np.testing.assert_allclose(value,baseline[key],rtol=1e-12,atol=1.e-13)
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
    if i in (0,2048):
        for j in range(n):
            direct=field['convolve_emission'](np.interp(los,grid,lookup[sigma][:,j+1]))
            np.testing.assert_allclose(np.sum(direct*field['weights'],axis=(1,2)),spectra[:,j+1],atol=1e-10)
    return spectra

record=dict(covariance=joint)
store=dict(**joint,order=order,centres=centres,width=width)
scores=[]
for prior in m.PRIORS:
    record[prior]={}
    for model in ("qumond","nfw"):
        values=np.array([compress(curve,i) for i,curve in enumerate(curves[prior,model])])
        key=prior+"_"+model
        np.testing.assert_allclose(values[:,:,0],baseline[key],atol=1e-9,rtol=1e-10)
        store[key]=record[prior][model]=values[:,:,1:].reshape(len(order),-1)
        print(prior,model,"first moments reproduced",flush=True)
# Equal weights for the two stellar priors, shared within a galaxy.
record["mixed"]={}
for model in ("qumond","nfw"):
    record["mixed"][model]=np.where((np.arange(len(order))%2==0)[:,None],
        record[m.PRIORS[0]][model],record[m.PRIORS[1]][model])
for prior in (*m.PRIORS,"mixed"):
    for mode in m.NOISE_MODELS:
        if prior=="mixed" and mode=="autocorrelation_hanning":
            fixed_state=rng.bit_generator.state
        scores.extend(m.mock_scores({name:record},{name:"45146"},prior,mode,reference,truth,rng,per_ring=n))
assert len(scores)==24 and all(r["n_rings"] in (5,6) and
    r["q_selected"]+r["nfw_selected"]+r["inconclusive"]==1024 for r in scores)
m.write("scores.csv",scores)
np.savez_compressed("spectra.npz",**store)

if len(sys.argv)>4:
    # Replay the exact experiment, changing only the final 1024 simulated truths.
    saved=m.read(sys.argv[4])
    assert len(saved)==len(scores)
    for before,now in zip(saved,scores):
        for key in ("prior","design","noise_model","truth_model","q_selected","nfw_selected","inconclusive"):
            assert before[key]==str(now[key])
    efe=[r for r in m.read("efe_rings.csv") if r["name"]==name and r["orientation"]=="normal"]
    def radial(prior,strength):
        group=sorted((r for r in efe if r["prior"]==prior and float(r["external_newton_a0"])==strength),
                     key=lambda r:float(r["radius_arcsec"]))
        np.testing.assert_allclose([float(r["radius_arcsec"]) for r in group],radii)
        values=np.array([float(r["g_qumond_mean_m_s2"]) for r in group])
        assert np.min(values)>0
        return values
    outcomes=[]
    for case,projection,strength in (("nominal",None,0.),("g",("g_outer","g_geometry"),0.),
                                     ("z",("z_outer","z_geometry"),0.),("normal_0003",None,.003),("normal_003",None,.03),
                                     ("normal_010",None,.1)):
        testfield=setup(*map(Path,sys.argv[1:3]),projection=projection) if projection else field
        np.testing.assert_array_equal(testfield["weights"],field["weights"])
        test={"mixed":{}, "covariance":joint}
        for model in ("qumond","nfw"):
            samples=record["mixed"][model].copy()
            if projection or (strength and model=="qumond"):
                factors={p:np.sqrt(radial(p,strength)/radial(p,0.)) for p in m.PRIORS}
                for i in range(2048,3072):
                    p=m.PRIORS[i%2]
                    samples[i]=compress(curves[p,model][i]*factors[p],i,testfield)[:,1:].ravel()
            test["mixed"][model]=samples
        rng.bit_generator.state=fixed_state
        result=m.mock_scores({name:test},{name:"45146"},"mixed","autocorrelation_hanning",
                             reference,truth,rng,per_ring=n)
        for original,trial in zip(scores[-4:],result,strict=True):
            for k in ("lower_threshold","upper_threshold"):
                assert trial[k]==original[k]
            if case=="nominal" or (strength and trial["truth_model"]=="nfw"):
                assert trial==original
            outcomes.append(dict(case=case,**trial))
        print(case,"verified",flush=True)
    m.write("stress.csv",outcomes)
