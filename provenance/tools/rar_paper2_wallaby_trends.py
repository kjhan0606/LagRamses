"""Stress test smooth offsets in the slopes and levels of circular speeds."""
import numpy as np
import rar_paper2_wallaby_shape as shape
import rar_paper2_wallaby_mock_velocity as m
from rar_paper2_wallaby_project import evaluate

WIDTHS=(0,10,25)
N=m.REFERENCE_COUNT
MODE=m.NOISE_MODELS[1]

class Trends:
    def __init__(self):
        self.records=[]
        self.checks=[]
        self.rng=np.random.default_rng(20261222)

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        t=(radii-radii[0])/(radii[-1]-radii[0])
        # Independent endpoint speeds per galaxy and draw. Common random
        # numbers across hypotheses, disjoint reference and test draws.
        x=t-t.mean()
        def line(v):
            return v.mean(axis=1)[:,None]+np.outer(v@x,x)/(x@x)
        originals=[v for pair in curves.values() for v in pair.values()]
        floor=np.minimum.reduce(originals+[line(v) for v in originals])
        assert floor.min()>0
        # Condition the common endpoint draw on positive speeds under
        # every hypothesis, with and without intrinsic curvature.
        offsets=np.zeros_like(floor)
        bad=np.ones(2*N,dtype=bool)
        attempts=0
        for _ in range(100):
            attempts+=int(bad.sum())
            offsets[bad]=self.rng.uniform(-1.,1.,(bad.sum(),2))@np.stack([1-t,t])
            bad=np.any(floor+max(WIDTHS)*offsets<=0,axis=1)
            if not bad.any():
                break
        assert not bad.any()
        print(name,"rejected",attempts-2*N,flush=True)
        noise={MODE:chol@chol.T}
        transforms={(MODE,"full"):np.linalg.inv(chol)}
        templates={}
        for variant,width in [(v,w) for v in ("original","straight") for w in WIDTHS]:
            values=[]
            for p in m.PRIORS:
                pair=[]
                for key in ("qumond","nfw"):
                    original=curves[p][key]
                    if variant=="straight":
                        original=line(original)
                        np.testing.assert_allclose(np.diff(original,n=2),0.,atol=1e-10)
                    speeds=original+width*offsets
                    np.testing.assert_allclose(np.diff(speeds,n=2),np.diff(original,n=2),atol=1e-10)
                    if speeds.min()<=0:
                        raise ValueError((name,width,p,key,speeds.min()))
                    spectra=np.stack([compress(v,j) for j,v in enumerate(speeds)])
                    if not width and variant=="original":
                        np.testing.assert_allclose(spectra[:,:,0],previous[f"candidate{i}_{p}_{key}"],atol=1e-9)
                    unsupported=[m.streaming_curve(v,radii,field,dispersion[j],slope[j])[1]
                                 for j,v in enumerate(speeds)]
                    self.checks.append(dict(name=name,variant=variant,width=width,prior=p,model=key,
                           min_speed=speeds.min(),max_unsupported=max(unsupported),
                           mean_unsupported=np.mean(unsupported)))
                    pair.append(spectra[:,:,1:].reshape(2*N,-1))
                values.append(pair)
            templates[variant,width]=np.array(values)
            assert np.isfinite(templates[variant,width]).all()
            print(name,variant,width,flush=True)
        self.records.append((group,templates,noise,transforms))

    def finish(self):
        m.write("checks.csv",self.checks)
        rows=[]
        for variant in ("original","straight"):
            for ref,truth in [(a,b) for a in WIDTHS for b in WIDTHS]:
                inputs=[(group,np.concatenate((templates[variant,ref][:,:,:N],templates[variant,truth][:,:,N:]),axis=2),
                         noise,transforms) for group,templates,noise,transforms in self.records]
                for row in evaluate(inputs,MODE,"full"):
                    rows.append(dict(variant=variant,reference_width=ref,input_width=truth,**row))
                print(ref,truth,flush=True)
        assert len(rows)==216
        m.write("scores.csv",rows)

if __name__=="__main__":
    shape.main(shape.arguments(),Trends())
