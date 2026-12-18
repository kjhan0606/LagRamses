"""Compare model-specific curvature on identical, independently sampled linear trends."""
import numpy as np
import rar_paper2_wallaby_shape as shape
import rar_paper2_wallaby_mock_velocity as m
from rar_paper2_wallaby_project import evaluate,summarize

N=m.REFERENCE_COUNT
MODE=m.NOISE_MODELS[1]

class Shared:
    def __init__(self,args):
        self.arrays=np.load(args.draws)
        order=np.random.default_rng(20261219).permutation(4096)
        self.used,self.other=order[:2*N],order[2*N:4*N]
        assert len(np.unique(order[:4*N]))==4*N
        self.records={"paired":[],"independent":[],"physical":[]}
        self.checks=[]

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        x=radii-radii.mean()
        def line(v):
            return v.mean(axis=1)[:,None]+np.outer(v@x,x)/(x@x)
        noise={MODE:chol@chol.T}
        transforms={(MODE,"full"):np.linalg.inv(chol)}
        for variant,ix in (("paired",self.used),("independent",self.other),("physical",self.used)):
            templates=[]
            for p in m.PRIORS:
                models=("qumond","nfw")
                # Construct a single trend for both hypotheses. In the
                # independent arm even its parameter draw is disjoint.
                donor=[]
                for key in models:
                    allv=self.arrays[f"candidate{i}_{p}_{key}_kms"]
                    np.testing.assert_array_equal(allv[self.used],curves[p][key])
                    donor.append(allv[ix])
                common=line((donor[0]+donor[1])/2)
                predictions=[]
                for key in models:
                    v=curves[p][key]
                    speeds=v if variant=="physical" else common+(v-line(v))
                    assert speeds.min()>0
                    if variant!="physical":
                        np.testing.assert_allclose(line(speeds),common,atol=1e-10,rtol=0)
                    np.testing.assert_allclose(np.diff(speeds,n=2),np.diff(v,n=2),atol=1e-10,rtol=0)
                    specs=np.stack([compress(vv,j) for j,vv in enumerate(speeds)])
                    if variant=="physical":
                        np.testing.assert_allclose(specs[:,:,0],previous[f"candidate{i}_{p}_{key}"],atol=1e-9)
                    unsupported=[m.streaming_curve(vv,radii,field,dispersion[j],slope[j])[1]
                                 for j,vv in enumerate(speeds)]
                    self.checks.append(dict(name=name,variant=variant,prior=p,model=key,
                                      min_speed=speeds.min(),max_unsupported=max(unsupported),
                                      mean_unsupported=np.mean(unsupported)))
                    predictions.append(specs[:,:,1:].reshape(2*N,-1))
                templates.append(predictions)
            self.records[variant].append((group,np.array(templates),noise,transforms))
            print(name,variant,flush=True)

    def finish(self):
        m.write("checks.csv",self.checks)
        def key(r):
            return r["input_prior"],r["assumed_prior"],r["truth"]
        ref={key(r):r for r in m.read("reference.csv") if r["method"]=="affine" and float(r["log10_c_shift"])==0}
        assert len(ref)==12
        full={key(r):r for r in m.read("reference.csv") if r["method"]=="full" and float(r["log10_c_shift"])==0}
        assert full.keys()==ref.keys()
        rows=[]
        for lib,records in self.records.items():
            for test,truth in self.records.items():
                samples=[]
                for (g,a,c,t),(h,b,d,u) in zip(records,truth,strict=True):
                    assert g==h
                    np.testing.assert_array_equal(c[MODE],d[MODE])
                    samples.append((g,np.concatenate([a[:,:,:N],b[:,:,N:]],axis=2),c,t))
                logs={}
                for r in evaluate(samples,MODE,"full",group_logs=logs):
                    if lib==test and lib in ("paired","physical"):
                        old=(ref if lib=="paired" else full)[key(r)]
                        assert int(old["correct"])==r["correct"]
                        np.testing.assert_allclose(r["median_log_ratio"],float(old["median_signed_log_ratio"]),atol=1e-8,rtol=0)
                    rows.append(dict(library=lib,test=test,omit="none",**r))
                for group in logs:
                    rest=sum(v for g,v in logs.items() if g!=group)
                    for r in summarize(rest,MODE,"full"):
                        rows.append(dict(library=lib,test=test,omit=group,**r))
        assert len(rows)==648
        m.write("scores.csv",rows)

if __name__=="__main__":
    args=shape.arguments()
    shape.main(args,Shared(args))
