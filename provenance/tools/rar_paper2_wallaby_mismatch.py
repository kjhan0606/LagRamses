"""Cross stellar assumptions and perturb the true NFW concentration only."""
import numpy as np
from scipy.special import logsumexp
import rar_paper2_wallaby_mock_velocity as m
from rar_paper2_wallaby_nfw import KPC_M, nfw_speed_squared

SHIFTS=(-.11,.11)

def alternatives(name,i,p,arrays,used,h,q,x,radii,compress,field,dispersion,slope):
    n=m.REFERENCE_COUNT
    def get(suffix):
        return arrays[f"candidate{i}_{p}_{suffix}"][used[n:]]
    mass,c,r=get("halo_mass_msun"),get("concentration"),get("radius_kpc")
    table=m.read("provenance/results/rar_p2_wallaby_force_1769157/accelerations.csv")
    rows=sorted([a for a in table if a["name"]==name and a["prior"]==p and
                 a["full_nmesh"]=="512" and float(a["full_box_beams"])==32.],
                key=lambda a:float(a["radius_arcsec"]))
    np.testing.assert_allclose(radii,[float(a["radius_arcsec"]) for a in rows])
    bar=np.array([float(a["g_baryon_m_s2"]) for a in rows])*r*KPC_M/1e6
    original=nfw_speed_squared(mass,c,r)[0]
    np.testing.assert_allclose(np.sqrt(bar+original),h[n:],rtol=1e-12)
    def resid(d):
        return d-d.mean(axis=1)[:,None]-np.outer(d@x,x)/(x@x)
    q,h=q[n:],h[n:]
    original_mid=(q+h)/2
    result={}
    for shift in SHIFTS:
        new=np.sqrt(bar+nfw_speed_squared(mass,c*10**shift,r)[0])
        # Hold the transformed Q curve fixed. Only the non-linear part
        # of the NFW speed perturbation enters the curvature diagnostic.
        qshape=original_mid+resid(q-h)/2
        hshape=original_mid-resid(q-h)/2+resid(new-h)
        np.testing.assert_allclose(np.diff(qshape-hshape,n=2),np.diff(q-new,n=2),atol=1e-10)
        for key,curves in (("full",new),("affine",hshape)):
            assert np.isfinite(curves).all() and curves.min()>0
            unsupported=max(m.streaming_curve(v,radii,field,dispersion[j],slope[j])[1]
                            for j,v in enumerate(curves,n))
            assert unsupported<.01
            result[name,p,key,shift]=np.stack([compress(v,j)[:,1:].ravel()
                                               for j,v in enumerate(curves,n)])
            print(name,p,key,shift,"max unsupported fraction",unsupported,flush=True)
    return result


def evaluate(signals,alt,names,groups):
    n=m.REFERENCE_COUNT
    reference={(r["prior"],r["method"],r["truth"]):r for r in m.read("unknown.csv") if r["library"]=="768"}
    rows=[]
    for p in m.PRIORS:
        for method in ("full","affine"):
            for shift in (0.,*SHIFTS):
                rng=np.random.default_rng(20261221)
                logs=np.zeros((2,2,2,n))
                for group in sorted({groups[k] for k in names}):
                    draw=rng.permutation(n)
                    likelihood=np.zeros((2,2,2,n,n))
                    for name in names:
                        if groups[name]!=group:
                            continue
                        means,cov=signals[name,p,method]
                        for j in range(2):
                            y=(alt[name,p,method,shift][draw] if shift and j==1 else means[j][n+draw])
                            y=y*rng.choice([-1,1],size=(n,1))
                            y+=rng.standard_normal(y.shape)@np.linalg.cholesky(cov).T
                            for a,assumed in enumerate(m.PRIORS):
                                predictions,matrix=signals[name,assumed,method]
                                np.testing.assert_array_equal(cov,matrix)
                                for b in range(2):
                                    likelihood[a,j,b]+=m.loglikelihood(y,predictions[b][:n],matrix)
                    logs+=logsumexp(likelihood,axis=-1)-np.log(n)
                assert np.isfinite(logs).all()
                # Mix the stellar prescription once for the complete sample.
                for assumed,values in zip((*m.PRIORS,"equal_mixture"),(*logs,logsumexp(logs,axis=0)-np.log(2))):
                    for j,truth in enumerate(("qumond","nfw")):
                        if shift and j==0:
                            continue
                        signed=values[j,j]-values[j,1-j]
                        correct=int(sum(signed>0))
                        if not shift and p==assumed:
                            check=reference[p,method,truth]
                            assert correct==int(check["correct"])
                            np.testing.assert_allclose(np.median(signed),float(check["median_signed_log_ratio"]),atol=1e-8)
                        rows.append(dict(input_prior=p,assumed_prior=assumed,method=method,truth=truth,
                                         log10_c_shift=shift,draws=n,correct=correct,accuracy=correct/n,
                                         median_signed_log_ratio=np.median(signed)))
    assert len(rows)==48
    m.write("mismatch.csv",rows)
