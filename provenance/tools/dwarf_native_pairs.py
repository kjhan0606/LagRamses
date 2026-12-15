"""Compare only the previously selected model triplets at published ring radii."""
from pathlib import Path
import sys
import numpy as np
from analyze_qumond_spherical_reference import periodic_poisson,fourth_order_force
from ddo52_force_resolution import source_inputs,mass_map
from ddo52_fixed_field import density_reference,contrast,halo_predictions
from ngc1744_forces import midplane
from ddo133_joint import selection,GROUPS,R,RADII
from ddo133_phase import sample,FACT
from ddo133_map_contrast import write_csv
from dwarf_common_radii import sources


def d52_stars():
    meta,src,_,angles,r,ids=source_inputs()
    path,ms,mg=mass_map(meta,"natural")
    rho=density_reference(path,src,512,[ms,mg])
    rho-=density_reference(path,src,512,[ms/2,mg],stellar_scale=.5)
    assert rho.min()>=-1e-16
    phi=periodic_poisson(2*rho,1/512)
    del rho
    field=midplane(fourth_order_force(phi,1/512),src)
    return sample(field,r[ids],.125)[0]/FACT


def main(base,out):
    stars=d52_stars()
    meta,src,_,angles,r,ids=source_inputs()
    np.testing.assert_array_equal(angles[ids],[36,72,108])
    groups={k:selection(*v) for k,v in GROUPS.items()}
    assert [len(g) for g in groups.values()]==[20,4]
    refs={}
    pairs=[]
    models=[]
    consistency={}
    for name,gas,mass,p,key in sources(base):
        dwarf=name.startswith("52_")
        x=r[ids] if dwarf else R
        b,q=[sample(p[key+m+"_plane"],x,.125)[0]/FACT for m in "gq"]
        if dwarf:
            star=stars
            coords=[("primary",np.arange(3))]
        else:
            _,centre,pa,light,_=name.split("_")
            i=(2 if centre=="iorio" else 0)+(1 if pa=="20" else 0)
            def variant(n):
                with np.load(base/f"ddo133_mass_1753409_{n}/products/planes.npz") as data:
                    return sample(data[key+"g_plane"],x,.125)[0]/FACT
            lo,hi=variant(i+4),variant(i+8)
            np.testing.assert_allclose((lo+hi)/2,b,atol=1e-23,rtol=1e-11)
            star=(hi-lo)/.8
            ckey=(centre,pa,light)
            if ckey in consistency:
                np.testing.assert_allclose(star,consistency[ckey],atol=1e-23,rtol=1e-11)
            consistency[ckey]=star
            coords=[(k,ind) for k,v in groups.items() for ind in v]
        for label,ind in coords:
            a=x[ind]
            g=b[ind]
            f=q[ind]
            assert min(g)>0 and min(f)>0
            _,cases,_=halo_predictions(a,np.arange(3),mass,g,gas)
            assert len(cases)==9 and all(v["dc14_primary_within_fit_radius"] for v in cases)
            cq=contrast(a,f)
            diffs={k:np.array([cq-c[k] for c in cases]) for k in ("primary_contrast_dex","dc14_primary_contrast_dex")}
            u,v=diffs.values()
            rings="36_72_108" if dwarf else "_".join(str(int(z)) for z in RADII[ind])
            models.append(dict(name=name,group=label,rings=rings,g_mid=g[1],gas_fraction=1-star[ind][1]/g[1],
                               baryon=contrast(a,g),qumond=cq,q_nfw_min=min(u),q_nfw_max=max(u),
                               q_dc14_min=min(v),q_dc14_max=max(v)))
            if dwarf:
                refs[gas]=(g,star)
                continue
            other,ostars=refs[gas]
            for ml52 in (.3,.5,.7):
                for ml133 in (.3,.5,.7):
                    x52=other+(ml52/.5-1)*ostars
                    x133=g+(ml133/.5-1)*star[ind]
                    assert min(x52)>0 and min(x133)>0
                    err=abs(np.log10(x133/x52))
                    frac=abs((other-ostars)[1]/x52[1]-(g-star[ind])[1]/x133[1])
                    pairs.append(dict(name=name,group=label,rings=rings,ml52=ml52,ml133=ml133,
                                      mid=err[1],worst=max(err),gas_difference=frac))
    assert len(models)==386 and len(pairs)==3456
    out.mkdir()
    write_csv(out/"models.csv",models)
    write_csv(out/"pairs.csv",pairs)
    rows=[]
    for group in groups:
        for mode in ("nominal","shared","independent"):
            for t in (.10,.15,.20):
                block=[s for s in pairs if s["group"]==group and
                       (mode=="independent" or (s["ml52"]==s["ml133"] and (mode=="shared" or s["ml52"]==.5)))]
                cases={}
                for s in block:
                    cases.setdefault((s["name"],s["rings"]),[]).append(s)
                assert all(len(z)==dict(nominal=1,shared=3,independent=9)[mode] for z in cases.values())
                rows.append(dict(group=group,mode=mode,tolerance=t,total=len(cases),
                    middle=sum(all(s["mid"]<=t for s in z) for z in cases.values()),
                    full=sum(all(s["worst"]<=t for s in z) for z in cases.values()),
                    middle_gas=sum(all(s["mid"]<=t and s["gas_difference"]>=.5 for s in z) for z in cases.values()),
                    full_gas=sum(all(s["worst"]<=t and s["gas_difference"]>=.5 for s in z) for z in cases.values())))
    write_csv(out/"summary.csv",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
