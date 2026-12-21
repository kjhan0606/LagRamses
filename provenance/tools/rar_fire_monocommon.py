"""Exterior mean gravity and rotation speeds measured in the same periodic volume."""
import sys
import numpy as np
sys.path.insert(0,".")
from previous import hosts, grids, target, radii, nodes, angles, fields, read, write, obs, response, frame, unit

shells = (12,16,18)
index = np.searchsorted(nodes,radii)
np.testing.assert_array_equal(nodes[index],radii)
moments,sphere = {},{}
counts = []
for j,name in enumerate(hosts):
    for t in read(f"resolved{j}"):
        if t["split"]=="metal":
            k = (t["host"],name,int(t["angle"]),int(t["n"]),t["kind"],int(t["side"]))
            assert k not in moments and t["donor"]==name
            moments[k] = float(t["value"])
    a = read(f"shells{j}")
    for n in grids:
        def surface(order,key):
            rows = [t for t in a if int(t["order"])==order and int(t["n"])==n]
            assert all(t["host"]==name for t in rows)
            np.testing.assert_array_equal(shells,[int(t["r"]) for t in rows])
            return np.array([float(t[key]) for t in rows])
        b,d,e = [surface(192,k) for k in ("bar","dm","extra")]
        sphere[name,n] = b,d,e
        counts.append(dict(host=name,n=n,quadrature=max(max(abs(surface(96,k)/surface(192,k)-1))
                                                      for k in ("bar","dm","extra")),
                           **{k:max(abs(surface(192,k))) for k in ("bar_error","dm_error","flux_error")}))
write("accuracy",counts)


def stellar(name,angle,n,kind,donor):
    return np.array([moments[name,donor,angle,0 if kind=="kinetic" else n,kind,i] for i in (0,1)])


def sample(name,n,angle,mode):
    pool = [h for h in hosts if h!=name]
    bar,dm,q = fields[name,n]
    dark = np.stack([fields[h,n][1] for h in pool],axis=1)
    a,d,e = sphere[name,n]
    shell = np.stack([sphere[h,n][1] for h in pool],axis=1)
    g = a+(e if mode=="Q" else d)
    b = bar[index]
    mat = dark[index]
    values = (q if mode=="Q" else bar+dm)[index]
    if angle>=0:
        s = stellar(name,angle,n,"bar",name)
        b = np.r_[b,s]
        mat = np.vstack([mat,np.stack([stellar(name,angle,n,"transfer",h) for h in pool],axis=1)])
        values = np.r_[values,s+stellar(name,angle,n,"Q" if mode=="Q" else "total",name)]
    assert np.all(g>a) and np.all(shell>0) and np.all(mat>0) and np.all(values>0)
    return b,mat,np.sqrt(values),a,shell,g
