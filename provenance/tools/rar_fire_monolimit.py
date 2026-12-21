"""Bound the exterior acceleration compatible with the intrinsic speeds."""
from scipy.optimize import linprog
import sys
sys.path.insert(0,".")
from common import hosts, grids, target, angles, shells, write, np, sample


def limits(b,D,y,a,S,g,tol):
    # Divide each force constraint by its own target. The exterior target is 1.
    lo,hi = ((np.maximum(y-tol,0)**2-b)/y**2, ((y+tol)**2-b)/y**2)
    M = D/y[:,None]**2
    A,H = a/g,S/g[:,None]
    p = np.maximum(0,np.max(lo[:,None]/M,axis=0))
    q = np.min(hi[:,None]/M,axis=0)
    good = p<=q
    B = np.vstack([M,-M])
    c = np.r_[hi,-lo]

    def solve(cost,extra=None):
        lhs,rhs = B,c
        if extra is not None:
            lhs = np.vstack([lhs,H,-H])
            rhs = np.r_[rhs,extra-A,A-1/extra]
        res = linprog(cost,A_ub=lhs,b_ub=rhs,method="highs",
                      options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
        if res.status==2:
            return None
        assert res.success,res.message
        x = np.maximum(res.x,0)
        assert max(lhs@x-rhs)<5.e-8
        return x

    def search(test,start):
        x = test(1.)
        if x is not None:
            return 0.,x
        left,right = 0.,max(.001,start+1.e-5)
        x = test(10**right)
        assert x is not None
        while right-left>1.e-6:
            mid = (left+right)/2
            w = test(10**mid)
            if w is None:
                left = mid
            else:
                right,x = mid,w
        return right,x

    def single(beta,k):
        h = np.maximum(p,np.max((1/beta-A[k,None])/H[k],axis=0))
        z = np.minimum(q,np.min((beta-A[k,None])/H[k],axis=0))
        if np.any(h<=z):
            j = np.flatnonzero(h<=z)[0]
            return np.eye(len(p))[j]*h[j]

    x0 = solve(np.zeros_like(p))
    assert not good.any() or x0 is not None
    def score(x,k):
        return np.max(abs(np.log10((A+H@x)[k])))
    for j,label in enumerate((*shells,"all")):
        k = [j] if j<3 else [0,1,2]
        one,mix = (None,None),(None,None)
        if good.any():
            upper = score(np.eye(len(p))[np.flatnonzero(good)[0]]*p[np.flatnonzero(good)[0]],k)
            one = search(lambda beta:single(beta,k),upper)
        if x0 is not None:
            if j==3:
                mix = search(lambda beta:solve(np.zeros_like(p),beta),score(x0,k))
            else:
                xl,xh = solve(H[j]),solve(-H[j])
                low,high = A[j]+H[j]@xl,A[j]+H[j]@xh
                frac = np.clip((1-low)/max(high-low,1.e-14),0,1)
                x = xl*(1-frac)+xh*frac
                mix = score(x,k),x
            if good.any():
                assert mix[0]<=one[0]+2.e-6
        for kind,(width,x) in (("single",one),("mix",mix)):
            if x is not None:
                err = max(abs(np.sqrt(b+D@x)-y))
                assert err<=tol+1.e-5
                assert score(x,k)<=width+1.e-6
            yield label,kind,width,x


# A perfectly represented target must allow all exterior conditions at once.
test = np.array([[1.,3.],[3.,1.],[2.,2.]])
for k,weights in (("single",[.4,0]),("mix",[.2,.3])):
    check = list(limits(np.ones(3),test,np.sqrt(1+test@weights),np.ones(3),test,1+test@weights,.0001))
    assert all(x[2]<1.e-6 for x in check if x[1]==k)
    if k=="mix":
        assert all(x[2] is None for x in check if x[1]=="single")

rows = []
for host in hosts:
    pool = [h for h in hosts if h!=host]
    directions = [-1]+{"m11b":list(angles),"m11c":[45],"m11h":[90]}.get(host,[])
    for angle in directions:
        for n in grids:
            for mode in ("native","Q"):
                args = sample(host,n,angle,mode)
                for tol in (1,2,3):
                    tag = dict(host=host,angle=angle,n=n,mode=mode,tol=tol)
                    for label,kind,w,x in limits(*args,tol):
                        row = dict(**tag,shell=label,kind=kind,feasible=int(x is not None),dex=w)
                        for h in hosts:
                            row[h] = None if x is None else (x[pool.index(h)] if h in pool else 0.)
                        rows.append(row)
    print(host,"verified",flush=True)
assert len(rows)==18*3*2*3*8
write("limits",rows)

summary = []
for angle in (-1,0):
    for tol in (1,2,3):
        for shell in (*shells,"all"):
            for kind in ("single","mix"):
                def select(mode):
                    return {(t["host"],t["angle"],t["n"]):t["dex"] for t in rows
                            if (t["angle"]<0)==(angle<0) and t["tol"]==tol and t["mode"]==mode
                            and t["shell"]==shell and t["kind"]==kind}
                q,d = select("Q"),select("native")
                for width in (.0,.02,.05,.1):
                    def ok(x):
                        return x is not None and x<=width+1.e-6
                    keys = [(h,v) for h,v,n in q if n==512]
                    def count(fn):
                        return sum(fn((h,v,512)) for h,v in keys)
                    summary.append(dict(stars=int(angle>=0),tol=tol,shell=shell,kind=kind,width=width,
                                        count=len(keys),Q=count(lambda k:ok(q[k])),native=count(lambda k:ok(d[k])),
                                        distinct=count(lambda k:ok(d[k]) and not ok(q[k])),
                                        robust=sum(all(ok(d[h,v,n]) and not ok(q[h,v,n]) for n in grids)
                                                   for h,v in keys)))
write("census",summary)
print("EXTERIOR_LIMITS_VERIFIED")
