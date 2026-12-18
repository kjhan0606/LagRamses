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
        offsets=self.rng.uniform(-1.,1.,(2*N,2))@np.stack([1-t,t])
        noise={MODE:chol@chol.T}
        transforms={(MODE,"full"):np.linalg.inv(chol)}
        templates={}
        for width in WIDTHS:
            values=[]
            for p in m.PRIORS:
                pair=[]
                for key in ("qumond","nfw"):
                    original=curves[p][key]
                    speeds=original+width*offsets
                    np.testing.assert_allclose(np.diff(speeds,n=2),np.diff(original,n=2),atol=1e-10)
                    if speeds.min()<=0:
                        raise ValueError((name,width,p,key,speeds.min()))
                    spectra=np.stack([compress(v,j) for j,v in enumerate(speeds)])
                    if not width:
                        np.testing.assert_allclose(spectra[:,:,0],previous[f"candidate{i}_{p}_{key}"],atol=1e-9)
                    unsupported=[m.streaming_curve(v,radii,field,dispersion[j],slope[j])[1]
                                 for j,v in enumerate(speeds)]
                    self.checks.append(dict(name=name,width=width,prior=p,model=key,
                           min_speed=speeds.min(),max_unsupported=max(unsupported),
                           mean_unsupported=np.mean(unsupported)))
                    pair.append(spectra[:,:,1:].reshape(2*N,-1))
                values.append(pair)
            templates[width]=np.array(values)
            assert np.isfinite(templates[width]).all()
            print(name,width,flush=True)
        self.records.append((group,templates,noise,transforms))

    def finish(self):
        m.write("checks.csv",self.checks)
        rows=[]
        for ref in WIDTHS:
            for truth in WIDTHS:
                inputs=[(group,np.concatenate((templates[ref][:,:,:N],templates[truth][:,:,N:]),axis=2),
                         noise,transforms) for group,templates,noise,transforms in self.records]
                for row in evaluate(inputs,MODE,"full"):
                    rows.append(dict(reference_width=ref,input_width=truth,**row))
                print(ref,truth,flush=True)
        assert len(rows)==108
        m.write("scores.csv",rows)

if __name__=="__main__":
    shape.main(shape.arguments(),Trends())
