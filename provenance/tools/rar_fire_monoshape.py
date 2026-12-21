"""Stress test against any spherical halo with a nonincreasing density."""
from sys import path
path.insert(0,".")
from common import hosts, grids, radii, nodes, shells, sphere, fields, index, np, write
from shape import cover, linear_check


def fit(r,b,v,x,gbar,goal,width,flag):
    # Units are kpc for radii, km/s for speed and (km/s)^2/kpc for accelerations.
    # Hence every bound is on G M in kpc (km/s)^2.
    vol = np.r_[r,x]**3
    def bounds(e):
        low = np.r_[r*(np.maximum(v-e,0)**2-b),x*x*(goal*10**(-width)-gbar)]
        high = np.r_[r*((v+e)**2-b),x*x*(goal*10**width-gbar)]
        return low,high

    def valid(e):
        low,high = bounds(e)
        return np.max(cover(vol,low,flag)-high)<1.e-8

    left,right = 0.,200.
    if not valid(right):
        assert not linear_check(vol,*bounds(right),flag)
        return None,None
    if valid(left):
        right = 0.
    else:
        while right-left>1.e-7:
            mid = (left+right)*.5
            if valid(mid):
                right = mid
            else:
                left = mid
    assert linear_check(vol,*bounds(right+.0001),flag)
    if right>.0001:
        assert not linear_check(vol,*bounds(right-.0001),flag)
    m = cover(vol,bounds(right)[0],flag)
    speed = np.sqrt(b+m[:len(r)]/r)
    assert abs(max(abs(speed-v))-right)<1.e-6
    assert max(abs(np.log10((gbar+m[len(r):]/(x*x))/goal)))<=width+1.e-8
    return right,m


rows,proofs = [],[]
for h in hosts:
    for n in grids:
        b,d,q = fields[h,n]
        a,dm,extra = sphere[h,n]
        for key,total,force in (("native",b+d,a+dm),("Q",q,a+extra)):
            for flag in (True,False):
                for width in (0.,.02,.05):
                    for cut in ("all","12","16","18"):
                        sel = np.array([cut=="all" or str(r)==cut for r in shells])
                        x = np.array(shells)[sel]
                        v = np.sqrt(total[index])
                        e,m = fit(radii,b[index],v,x,a[sel],force[sel],width,flag)
                        tag = dict(host=h,n=n,mode=key,monotone=int(flag),width=width,shell=cut)
                        rows.append(dict(**tag,error=e))
                        if cut=="all" and width==.02 and flag and m is not None:
                            rr = np.r_[radii,x]
                            slope = np.diff(np.r_[0.,m])/np.diff(np.r_[0.,rr**3])
                            assert np.min(slope)>-1.e-8 and max(np.diff(slope))<1.e-8
                            for j,t in enumerate(rr):
                                proofs.append(dict(**tag,r=t,GM=m[j],slope=slope[j]))
    print(h,"verified",flush=True)
write("flexible",rows)
write("profiles",proofs)
print("FLEXIBLE_VERIFIED")
