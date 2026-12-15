"""Common physical radius tests for DDO 52 and DDO 133 at fixed stellar M/L."""
from pathlib import Path
import sys
import numpy as np
from ddo52_force_resolution import source_inputs
from ddo52_fixed_field import halo_predictions,contrast
from ddo133_phase import FACT
from ddo133_map_contrast import CASES,GASES,LIGHTS,KPC,measure,write_csv,sample

R=np.linspace(1.8,3.55,57)
TRI=np.array([0,28,56])


def sources(base):
    meta,_,_,_,radii,primary=source_inputs()
    assert radii[primary[0]]<=min(R) and radii[primary[-1]]>=max(R)
    assert 64*KPC<=min(R) and 210*KPC>=max(R)
    assert meta["stars"]["mass_to_light"]==.5
    for gas in GASES:
        with np.load(base/f"ddo52_contrast_bound_1755402/products/{gas}_512.npz") as p:
            yield "52_"+gas,gas,meta["stars"]["mass_msun"],p,""
    for i,(origin,pa) in enumerate(CASES):
        with np.load(base/f"ddo133_mass_1753409_{i}/products/planes.npz") as p:
            assert p["ml"]==.5 and p["origin"]==origin and p["pa"]==pa
            for light in LIGHTS:
                for gas in GASES:
                    yield f"133_{origin}_{pa}_{light}_{gas}",gas,float(p[light+"_mass"]),p,light+"_"+gas+"_wide_"


def main(base,out):
    fits,profiles,bends,pairs=[],[],[],[]
    ref={}
    cert={}
    for name,gas,mass,p,key in sources(base):
        for stride in (4,2,1):
            r=R[::stride]
            result,w=measure(p,key,.125,.1,r,r)
            fits.append(dict(name=name,n=len(r),**result))
            if w is not None:
                cert[f"{name}_{len(r)}"]=w
        g,N=sample(p[key+"g_plane"],R,.125)
        q,F=sample(p[key+"q_plane"],R,.125)
        g,q=g/FACT,q/FACT
        assert min(g)>0 and min(q)>0
        amp=np.linalg.norm(F[2]-N[2],axis=0)/FACT
        np.testing.assert_allclose(np.linalg.norm(amp)*FACT,result["target_norm"])
        emp=g/(-np.expm1(-np.sqrt(g/1.2e-10)))
        nom,scenarios,_=halo_predictions(R,TRI,mass,g,gas)
        for i,r in enumerate(R):
            profiles.append(dict(name=name,kpc=r,gbar=g[i],qumond=q[i],empirical=emp[i],m2=amp[i],
                                 nfw=nom["nfw_plus_baryons"][i],dc14=nom["dc14_plus_baryons"][i]))
        def bend(a):
            c=contrast(R[TRI],a[TRI])
            t=np.log(R[28]/R[0])/np.log(R[-1]/R[0])
            np.testing.assert_allclose(c,np.log10(a[28]/a[0])-t*np.log10(a[-1]/a[0]),atol=1e-12)
            return c
        cq=bend(q)
        assert len(scenarios)==9
        for z in scenarios:
            assert z["dc14_primary_within_fit_radius"]
            bends.append(dict(name=name,ds=z["stellar_offset_dex"],dc=z["concentration_offset_dex"],
                              baryon=bend(g),qumond=cq,empirical=bend(emp),nfw=z["primary_contrast_dex"],
                              dc14=z["dc14_primary_contrast_dex"],q_nfw=cq-z["primary_contrast_dex"],
                              q_dc14=cq-z["dc14_primary_contrast_dex"]))
        if name.startswith("52_"):
            ref[gas]=g
        else:
            gap=abs(np.log10(g/ref[gas]))
            pairs.append(dict(name=name,gas=gas,min_dex=min(gap),max_dex=max(gap),mid_dex=gap[28],
                              triplet_max=max(gap[TRI]),within_010=sum(gap<=.10),within_015=sum(gap<=.15)))
        print(name,result["status"],result["lower"],result["upper"],flush=True)
    assert (len(fits),len(bends),len(pairs))==(54,162,16)
    out.mkdir()
    for label,rows in (("fits",fits),("profiles",profiles),("bends",bends),("pairs",pairs)):
        write_csv(out/(label+".csv"),rows)
    np.savez_compressed(out/"witness.npz",**cert)
    summary=[]
    for gal in ("52","133"):
        for n in (15,29,57):
            group=[z for z in fits if z["name"].startswith(gal+"_") and z["n"]==n]
            good=[z for z in group if z["status"]=="fit"]
            summary.append(dict(galaxy=gal,n=n,models=len(group),fits=len(good),
                                lower=min((z["lower"] for z in good),default=""),
                                upper=max((z["upper"] for z in good),default=""),
                                tide_max=max((max(z["core"],z["tail"]) for z in good),default="")))
        for gas in GASES:
            group=[s for s in bends if s["name"].startswith(gal+"_") and s["name"].endswith(gas)]
            for f in ("qumond","q_nfw","q_dc14"):
                vals=[s[f] for s in group]
                print(gal,gas,f,len(vals),min(vals),max(vals),sum(x>0 for x in vals),flush=True)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
