"""Additional moments inserted after the original LOS functions, before field evaluation."""
global_record = record
resolved = []
geometry = {}
views = {"m11b":range(0,360,45),"m11c":[45],"m11h":[90]}


def prepare(name,p,mass):
    with np.load(name+"_tags.npz",allow_pickle=False) as f:
        labels = {k:f[k] for k in ("birth","metal")}
    for tag in labels.values():
        assert tag.shape==mass.shape and tag.dtype==bool
    w = mass/mass.sum()
    x = p-w@p
    for angle in views[name]:
        phi = np.deg2rad(angle)
        s = np.sin(np.pi/3)
        l = np.array([-s*np.sin(phi),s*np.cos(phi),np.cos(np.pi/3)])
        z = x@l
        r = x-z[:,None]*l
        R = np.linalg.norm(r,axis=1)
        order = np.argsort(R)
        def radius(a):
            return R[order[np.searchsorted(a[order].cumsum(),a.sum()/2)]]
        half = radius(w)
        alpha = np.log(2)/half**2
        inner = np.exp(-alpha*R**2)
        groups = []
        for split,t in dict(**labels,sky=inner).items():
            for j,weight in enumerate((t,1.-t)):
                a = w*weight
                f = a.sum()
                assert f>0 and f**2/(a@a)>=100
                info = dict(split=split,side=j,fraction=f,rhalf=radius(a),allhalf=half)
                groups.append((info,a/f))
        geometry[name,angle] = (l,z,r,groups,-2*alpha*w*inner*z)


def record(name,n,key,p,mass,field):
    global_record(name,n,key,p,mass,field)
    if (name,views[name][0]) not in geometry:
        prepare(name,p,mass)
    w = mass/mass.sum()
    t = rows[-1]
    assert t["aperture"]==20
    M = np.array([[t[f"a{i}{j}"] for j in range(3)] for i in range(3)])
    kinetic = key=="kinetic"
    if kinetic:
        v = field-w@field
    for angle in views[name]:
        l,z,r,groups,grad = geometry[name,angle]
        if kinetic:
            u = v@l
            y = u*u
            flux = (grad*u)@np.einsum("ij,ij->i",r,v)
        else:
            y = -z*(field@l)
            flux = 0.
        for info,a in groups:
            cross = (1-2*info["side"])*flux/info["fraction"] if info["split"]=="sky" else 0.
            resolved.append(dict(host=name,donor=donor,n=n,kind=key,angle=angle,**info,value=a@y,cross=cross))
            if info["side"]:
                pair = resolved[-2:]
                np.testing.assert_allclose(sum(q["fraction"]*q["value"] for q in pair),l@M@l,
                                           atol=1.e-8,rtol=1.e-10)
                assert abs(sum(q["fraction"]*q["cross"] for q in pair))<1.e-8
