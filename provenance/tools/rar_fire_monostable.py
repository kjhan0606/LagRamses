"""One effective spherical profile shared by the three numerical realizations."""
from sys import path
path.insert(0,".")
import matplotlib.pyplot as plt
from common import hosts, grids, radii, shells, sphere, fields, index, np, write
from shape import cover, linear_check

r = radii
x = np.array(shells)
volume = np.r_[r,x]**3
summary,profiles = [],[]
for host in hosts:
    for mode in ("native","Q"):
        b,d,q = np.stack([fields[host,n] for n in grids],axis=1)[:,:,index]
        a,dm,ex = np.stack([sphere[host,n] for n in grids],axis=1)
        v = np.sqrt(q if mode=="Q" else b+d)
        g = a+(ex if mode=="Q" else dm)

        def bounds(error,width):
            low = np.hstack([r*(np.maximum(v-error,0)**2-b),x*x*(g*10**(-width)-a)])
            high = np.hstack([r*((v+error)**2-b),x*x*(g*10**width-a)])
            return low.max(axis=0),high.min(axis=0)

        def solve(axis,fixed):
            def intervals(t):
                return bounds(t,fixed) if axis=="kms" else bounds(fixed,t)
            def allowed(t):
                l,u = intervals(t)
                return np.max(cover(volume,l,True)-u)<=1.e-8
            left,right = 0.,200. if axis=="kms" else 1.
            if not allowed(right):
                assert not linear_check(volume,*intervals(right),True)
                return None,None
            for _ in range(40):
                mid = .5*(left+right)
                if allowed(mid):
                    right = mid
                else:
                    left = mid
            step = .0001 if axis=="kms" else 1.e-6
            assert linear_check(volume,*intervals(right+step),True)
            if right>step:
                assert not linear_check(volume,*intervals(right-step),True)
            m = cover(volume,intervals(right)[0],True)
            err = np.max(abs(np.sqrt(b+m[:len(r)]/r)-v))
            delta = np.max(abs(np.log10((a+m[len(r):]/(x*x))/g)))
            assert err<=(right if axis=="kms" else fixed)+1.e-6
            assert delta<=(fixed if axis=="kms" else right)+1.e-8
            return right,m

        item = dict(host=host,mode=mode)
        for width in (.02,.05,.1):
            err,m = solve("kms",width)
            item[f"speed_at_{round(width*100)}"] = err
            if m is not None:
                for t,y in zip(np.r_[r,x],m):
                    profiles.append(dict(host=host,mode=mode,width=width,r=t,GM=y))
        for eps in (1,2,3):
            item[f"dex_at_{eps}"] = solve("dex",eps)[0]
        summary.append(item)
write("stable",summary)
write("profiles",profiles)
print("common profiles",summary,flush=True)
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(8,4.7),sharey=True,gridspec_kw={"wspace":0})
for ax,key,title in zip(axes,("speed_at_5","dex_at_1"),("Allowed gravity error ±0.05 dex","Allowed speed error ±1 km/s")):
    values = [t[key] for t in summary]
    assert all(t is not None for t in values)
    for i,h in enumerate(hosts):
        xy = [t[key] for t in summary if t["host"]==h]
        ax.plot(xy,[7-i,7-i],color=".65",lw=1)
        for j,(label,color,m) in enumerate((("Native gravity","#165b8a","o"),("QUMOND","#bd490d","s"))):
            ax.plot(xy[j],7-i,marker=m,color=color,ms=5,markerfacecolor="white" if j==0 else color,
                    label=label if i==0 else None)
    ax.text(.04,.955,title,va="top",transform=ax.transAxes)
    ax.legend(loc="upper left",bbox_to_anchor=(.01,.885),ncol=2,columnspacing=.9,handlelength=.7,frameon=False)
    ax.set_ylim(-.7,9.6)
    ax.set_yticks(range(8),list(reversed(hosts)))
    ax.set_xlim(-.05*max(values),1.12*max(values))
    ax.tick_params(top=True,right=True)
    ax.xaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
axes[0].set_xlabel("Minimum speed error (km/s)")
axes[1].set_xlabel("Minimum gravity error (dex)")
fig.subplots_adjust(left=.09,right=.985,bottom=.135,top=.98)
for ext in ("png","pdf"):
    fig.savefig("stable."+ext,dpi=155)
print("COMMON_PROFILE_VERIFIED")
