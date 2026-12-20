"""Bound the projected speed of a spherical halo with nonincreasing acceleration."""
import csv
import numpy as np
from scipy.optimize import brentq

data = np.load("discs.npz",allow_pickle=False)
def bounds(row):
    return data[row.get("frame","response")][[0,-1]]
ind = np.searchsorted(data["angles"],[40.,68.])
with open("grid.csv") as f:
    rows = list(csv.DictReader(f))
assert len(rows)==36

# At any possible crossing index, v-v0 is nonnegative to the left and nonpositive to the right.
# For lambda >= 0, A.(v-v0) <= 0 makes (B-lambda*A).(v-v0) an upper bound.
gap = []
for item in rows:
    A,B = bounds(item)
    positive = np.maximum(A,0.)
    negative = np.minimum(A,0.)
    ratios = B[A>0]/A[A>0]
    lam = np.unique(np.r_[0.,ratios[(ratios>=0)&(ratios<=1.e25)],np.geomspace(1.e-6,1.e6,61)])
    dual = B[None,:]-lam[:,None]*A
    key = item["case"]
    r,b,q,t = [data[name+key] for name in ("radius","vb2","vq2","target")]
    t1,t2 = t[0],t[-1]
    vbar = np.sqrt(b)
    # Bracket g_j from each g_i by positivity of density and nonincreasing acceleration.
    ratio = r[:,None]/r[None,:]
    lower = (np.sqrt(r)*np.minimum(1.,ratio))@positive
    lower += (np.sqrt(r)*np.maximum(1.,ratio))@negative
    assert lower.min()>0.

    def ceiling(e):
        # Any halo matching the first ring within e has v <= vmax at every sampled radius.
        vmax = np.sqrt(b+r*((t1+e-negative@vbar)/lower)**2)
        def inner(c):
            return A@np.sqrt(b+r*c)
        c = brentq(lambda x:inner(x)-t1-e-1.e-9,0.,1.e7)
        v0 = np.sqrt(b+r*c)
        slack = t1+e-A@v0
        assert -1.e-7<slack<0. and np.all(vmax+1.e-8>=v0)
        # At cut k sum possible positive terms before k and negative terms from k on.
        add = np.maximum(dual,0.)*np.maximum(0.,vmax-v0)
        sub = np.maximum(-dual,0.)*(v0-vbar)
        before = np.pad(np.cumsum(add,axis=1),((0,0),(1,0)))
        after = np.pad(np.cumsum(sub[:,::-1],axis=1)[:,::-1],((0,0),(0,1)))
        correction = np.max(np.min(before+after+lam[:,None]*max(slack,0.),axis=0))
        return B@v0+correction+1.e-6,B@v0,correction,c

    upper,flat,cost,c = ceiling(0.)
    # Test the upper bound with admissible fields g ~ R^-a for a in [0,2].
    for slope in np.linspace(0,2,41):
        profile = (r/r[ind[0]])**(-slope)
        k = brentq(lambda x:A@np.sqrt(b+r*x*profile)-t1,0.,1.e7)
        assert B@np.sqrt(b+r*k*profile)<=upper+1.e-7
    # A constant acceleration is itself an admissible profile.
    eps = 0.
    if t2>upper:
        lo,hi = 0.,t2-flat+1.e-4
        for _ in range(32):
            mid = (lo+hi)/2
            if t2-mid>ceiling(mid)[0]:
                lo=mid
            else:
                hi=mid
        eps = lo
        assert t2-eps>ceiling(eps)[0]
    def eq(x):
        v = np.sqrt(b+r*x)
        return A@v+B@v-t1-t2
    x = brentq(eq,0.,1.e7)
    achievable = np.max(np.abs(np.stack([A,B])@np.sqrt(b+r*x)-[t1,t2]))
    assert eps<=achievable+1.e-6
    required = ((q-b)/r)[ind]
    same = required[1]>required[0]
    np.testing.assert_allclose(required[1]/required[0]*(68./40.)**2,float(item["mass_ratio"]),rtol=1.e-10)
    gap.append(dict(**item,force_ratio=required[1]/required[0],rises=int(same),
                    ceiling_at_inner=upper,slack=cost,outer_gap=t2-upper,
                    min_error_lower=eps,constant_upper=achievable))
    if same or eps>0.:
        print(item["D"],item["ml"],item["gas"],item["n"],required[1]/required[0],t2-upper,eps,achievable,cost)
with open("limits.csv","x") as f:
    w = csv.DictWriter(f,fieldnames=list(gap[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(gap)
print("M12_BOUND_VERIFIED")
