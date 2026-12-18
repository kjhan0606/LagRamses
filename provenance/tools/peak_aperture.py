"""Compensated vector mean on the common L13 grid."""
import numpy as np

centres=(np.indices((7,)*3).reshape(3,-1).T-3)*16
j=np.indices((16,)*3).reshape(3,-1).T-8
d2=np.sum(((j+.5)*2)**2,axis=1)
def measure(g,r,outer):
    assert 0 < r < outer < 17
    def weight(t):
        w=np.maximum(0,1-d2/t**2)**3
        assert w.sum()>0
        return w/w.sum()
    w=weight(r)-weight(outer)
    np.testing.assert_allclose(w.sum(),0,atol=1e-14)
    np.testing.assert_allclose(w@j,0,atol=1e-13)
    return np.array([g[(slice(None),)+tuple((j+p//2+48).T)]@w for p in centres])
