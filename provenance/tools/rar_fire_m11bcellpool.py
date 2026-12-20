"""Use local three-dimensional forces for mock circular speeds in m11b."""
import numpy as np

import transfer as tr
from transfer import obs, write
from native import A0, assign, field_at, phantom, poisson


def make_maps(extra):
    with np.load("m11b.npz", allow_pickle=False) as data:
        stars, dm = data["star"], data["dm"]
    p = tr.pos
    plane = p-(p@tr.normal)[:,None]*tr.normal
    R = np.linalg.norm(plane, axis=1)
    assert np.all(R>0)
    radial = plane/R[:,None]
    dx = .125
    def inward(v):
        return -np.einsum("ij,ij->i", radial, v)
    def sample(phi):
        return (inward(field_at(phi,dx,p)), inward(field_at(phi,dx,plane)))
    bar = poisson(assign([tr.gas,stars],512,dx), dx, .25)
    vec = field_at(bar, dx, p)
    L, Lmid = sample(bar+poisson(assign([dm],512,dx), dx, .25))
    Q, Qmid = sample(bar+poisson(phantom(bar,dx), dx))
    del bar
    B = inward(vec)
    mag = np.linalg.norm(vec,axis=1)
    def local(g):
        return B*(.5+np.sqrt(.25+A0/np.maximum(g,1.e-30)))
    valid = (L>0)&(Q>0)
    audit = valid & (Lmid>0)&(Qmid>0)
    use = valid & (B>0)
    assert sum(~audit)==138 and sum(~valid)==116
    fields = [L, Q, local(mag), local(np.abs(B))]
    assert np.isfinite(fields).all()
    print("excluded", sum(~use), "excluded neutral fraction", tr.weights[~use].sum()/tr.weights.sum(), flush=True)
    # Reproduce the earlier selection before applying the common inward-force cut.
    prior = [t for t in obs.read("local") if t["host"]=="m11b" and int(t["n"])==512]
    assert len(prior)==96
    sky, losses = {}, []
    sky_R, h = obs.disc(obs.x,obs.y,60.,0.)
    for ai, bi in np.ndindex(8,2):
        angle, beam = 45*ai, bi+1
        blur, _, _ = obs.kernel(beam)
        a = np.radians(angle)
        X = np.cos(a)*tr.first + np.sin(a)*np.cross(tr.normal,tr.first)
        Y = np.cross(tr.normal,X)
        u = p@X
        factor = tr.s*u/R
        i,j = [np.floor(t/obs.dx+obs.n/2).astype(int) for t in (u,p@(tr.c*Y-tr.s*tr.normal))]
        def image(moment, mask=use):
            flat = np.bincount(i*obs.n+j,weights=tr.weights*mask*moment,minlength=obs.n**2)
            return blur(flat.reshape(obs.n,obs.n))
        audit_flux = image(1.,audit)
        test = np.stack([image(factor*np.sqrt(np.maximum(v,0.)*R), audit) for v in (L,Q)])
        rows = [t for t in prior if int(t["angle"])==angle and float(t["beam"])==beam]
        assert len(rows)==6
        for t in rows:
            pick = abs(sky_R-float(t["r"])) < .25
            f = h[pick]
            fit = (test[:,pick]@f)/(audit_flux[pick]@(f*f))
            np.testing.assert_allclose(fit, [float(t[x]) for x in ("total_cell","Q_cell")],atol=1.e-7,rtol=0)
        flux = image(1.)
        missing = image(1.,~use)
        for r in np.arange(7.125,14.751,.125):
            pick = (sky_R >= r-.25)&(sky_R < r+.25)
            den = h[pick]**2
            losses.append(dict(beam=beam,angle=angle,r=r,
                               lost=(missing[pick]@den)/((flux[pick]+missing[pick])@den)))
        direction = int(tr.views[angle,beam]["direction"])
        gas = image((tr.gas[:,4:7]@(tr.s*Y+tr.c*tr.normal))*direction)
        mid = [image(factor*np.interp(R,obs.radii,v)) for v in (*tr.curves,*extra)]
        null = image(factor*55.*np.sqrt(R/9.))
        local_maps = [image(factor*np.sqrt(np.maximum(v,0.)*R)) for v in fields]
        sky[angle,beam] = flux, np.stack([gas,*mid[:2],null,null*40/55,null*70/55,*mid[2:],*local_maps])
    write("loss", losses)
    print("192 earlier velocity fits verified, max loss", max(t["lost"] for t in losses), flush=True)
    return sky


def figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1,2,figsize=(9,3.8))
    fig.subplots_adjust(left=.09,right=.985,bottom=.22,top=.98,wspace=0)
    for k, (model,tail,title) in enumerate([("Q_cell","rise","QUMOND rise"),("total_cell","fall","Total decline")]):
        for j, (method,label,color) in enumerate([("chosen","Closest stable pair","#8598aa"),
                                                   ("original","Original pair","#355888"),
                                                   ("combined","Combined","#008372")]):
            rates = [t for t in rows if t["model"]==model and t["null"]=="null55" and
                     t["subset"]=="common" and t["method"]==method]
            assert [(t["beam"],t["snr"]) for t in rates]==[(1,30),(1,100),(2,30),(2,100)]
            ax[k].bar(np.arange(4)+.27*(j-1), [t[tail]*100 for t in rates], .26, color=color, label=label)
        ax[k].set_xticks(np.arange(4), ["1 / 30","1 / 100","2 / 30","2 / 100"])
        ax[k].set_ylim(0,116)
        ax[k].set_yticks([0,25,50,75,100])
        ax[k].tick_params(direction="in", top=True, right=True, labelleft=not k)
        ax[k].text(.05,.92,title,transform=ax[k].transAxes)
        ax[k].set_xlabel("Beam FWHM (kpc) / peak S/N")
    ax[0].set_ylabel("Sign detected (%)")
    ax[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(.02,.86))
    fig.savefig("cells.png",dpi=145)
    fig.savefig("cells.pdf")
