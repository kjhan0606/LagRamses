"""Known nuisance sensitivity to the third speed difference in the DR1 pilots."""
import numpy as np
from scipy.special import ndtr
import rar_paper2_wallaby_mock_velocity as m
import rar_paper2_wallaby_shape as shape


class Test:
    def __init__(self):
        self.rows=[]

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        n=len(radii)
        assert n in (3,4)
        x=(radii-radii.mean())/field['beam']
        np.testing.assert_allclose(np.diff(x),1.)
        basis=np.stack([x**j for j in range(3)],axis=1)
        u=np.linalg.qr(basis)[0]
        for p in m.PRIORS:
            v=np.stack([curves[p][k] for k in ('qumond','nfw')])
            fit=v@u@u.T
            res=v-fit
            np.testing.assert_allclose(res@basis,0,atol=1e-10)
            if n==3:
                np.testing.assert_allclose(res,0,atol=1.e-10)
                self.rows.append(dict(name=name,prior=p,rings=n,trend='all',accuracy=.5,
                                      median_distance=0.,median_abs_third_difference_kms=''))
                continue
            third=np.diff(v,n=3,axis=-1)
            np.testing.assert_allclose(res,third*np.array([-1.,3.,-3.,1.])/20,atol=1.e-10)
            idx=np.arange(m.REFERENCE_COUNT,2*m.REFERENCE_COUNT)
            for j,base in enumerate([fit[0],fit[1],fit.mean(axis=0)]):
                y=[]
                for b in range(2):
                    speed=base+res[b]
                    assert speed.min()>0
                    np.testing.assert_allclose(np.diff(speed,n=3),third[b],atol=1.e-10)
                    spectrum=np.stack([compress(speed[k],k) for k in idx])
                    if j==b:
                        key=('qumond','nfw')[b]
                        np.testing.assert_allclose(spectrum[:,:,0],previous[f'candidate{i}_{p}_{key}'][idx],atol=1e-9)
                    y.append(spectrum[:,:,1:].reshape(len(idx),-1))
                d=np.linalg.norm(np.linalg.solve(chol,(y[0]-y[1]).T),axis=0)
                assert np.isfinite(d).all()
                self.rows.append(dict(name=name,prior=p,rings=n,trend=('qumond','nfw','midpoint')[j],
                    accuracy=ndtr(d/2).mean(),median_distance=np.median(d),
                    median_abs_third_difference_kms=np.median(abs(third[0,idx]-third[1,idx]))))
        print(name,n,flush=True)

    def finish(self):
        assert len(self.rows)==16
        m.write('quadratic.csv',self.rows)


if __name__=='__main__':
    shape.main(shape.arguments(),Test())
