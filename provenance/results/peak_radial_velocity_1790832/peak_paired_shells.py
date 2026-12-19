"""Growth of the gas excess above the neighbouring shell at fixed comoving radii."""
import json
from pathlib import Path
import numpy as np
from peak_density_growth import analyse, snapshot
from peak_seed_force_audit import read
from peak_mass_weights import weights

sites={"l_PP":[210,232,191],"q_PP":[244,168,81]}
target=.01007596192292711
dx=100000/2**14
radii=(4,8,16,32)

def vertex(site):
    info=json.loads(Path(site,"summary.json").read_text())
    assert info["site"]==site and info["original_xyz"]==sites[site]
    c=((np.array(sites[site])+info["shift_xyz"])%256)*64+32
    np.testing.assert_array_equal(c, np.asarray(info["shifted_box"])*2**14)
    return c

def fields(site):
    c=vertex(site)
    seed={m:read(m,root=site,centre=c).astype(float) for m in "ql"}
    result={m+"_ic":data for m,data in seed.items()}
    extra={}
    if Path(site,"q/output_00001").exists():
        final={}
        for name in ("q","l","n","seq"):
            if not Path(site,name).exists():
                continue
            model="q" if name=="seq" else name
            a,data=snapshot(model,1,8,root=Path(site,name),centre=c)
            np.testing.assert_allclose(a,target,rtol=1.e-10,atol=0)
            result[name]=data
            if name!="seq":
                final[name]=data
        assert set(final)>={"q","l"}
        extra["fit"]=analyse(seed,final)
        if site=="l_PP":
            # Check every published statistic, including Q-minus-Newtonian.
            ref=json.loads(Path("reference.json").read_text())["rows"]
            assert "seq" in result and "n" in result
            for count,row in extra["fit"].items():
                for mode in ("centered","detrended"):
                    for model in ("q","n","l","q_minus_n"):
                        for key,value in row[mode][model].items():
                            np.testing.assert_allclose(value,ref[str(count)][mode][model][key],
                                                       rtol=1e-9,atol=1e-17)
            extra["max_abs_seq_minus_q"]=float(np.max(abs(result["seq"]-result["q"])))
    for data in result.values():
        assert data.shape==(128,)*3 and np.isfinite(data).all() and data.min()>-1
    return result,dict(centre_l14=c.tolist(),**extra)

def measure(data,r,steps):
    n=2*r
    w,e=weights(r,n,steps)
    v,f=weights(n,n,steps)
    # Restore the actual volumes before subtracting the inner ball.
    ratio=(1+e)/(8*(1+f))
    shell=(v-ratio*w)/(1-ratio)
    assert max(abs(e),abs(f))<.001 and shell.min()>-1e-12
    np.testing.assert_allclose([w.sum(),shell.sum()],[1,1],rtol=0,atol=1.e-12)
    line=np.arange(-n,n)+.5
    # A linear gradient and the mean density must cancel.
    np.testing.assert_allclose((w-shell).sum((1,2))@line,0,atol=1.e-12)
    row={}
    for key,a in data.items():
        mid=len(a)//2
        assert mid>=n and a.shape==(2*mid,)*3
        block=a[(slice(mid-n,mid+n),)*3]
        inside=np.sum(block*w)
        around=np.sum(block*shell)
        row[key]=dict(inner=inside,shell=around,excess=inside-around)
    for key in ("q","l","n","seq"):
        if key in data:
            ref=row[("l" if key=="l" else "q")+"_ic"]
            row[key]["change"]=row[key]["excess"]-ref["excess"]
    if "n" in data:
        row["gravity_difference"]=row["q"]["excess"]-row["n"]["excess"]
    if "seq" in data:
        row["source_mode_difference"]=row["seq"]["excess"]-row["q"]["excess"]
    return row

if __name__=="__main__":
    report={}
    for site in sites:
        if not Path(site).exists():
            continue
        data,report[site]=fields(site)
        rows=report[site]["radii"]={}
        for r in radii:
            rows[r]=dict(comoving_kpc_h=r*dx,coarse=measure(data,r,8),fine=measure(data,r,16))
    assert report
    print(json.dumps(report,indent=2,allow_nan=False))
