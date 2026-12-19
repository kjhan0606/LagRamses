"""Test whether the change in gravity reduces the distance to the LCDM gas field."""
import json
from pathlib import Path
import numpy as np
from peak_density_growth import snapshot
from peak_density_resolution import seed13
from peak_seed_force_audit import read
from peak_eint_gate import reject_negative_internal_energy

norm = np.linalg.norm


def rms(x):
    return norm(x)/np.sqrt(x.size)


def triangle(n, l, g):
    # a = displacement from N to L. g = displacement from N to Q.
    # Evaluate the tiny change in distance without subtracting two large norms.
    a = l - n
    d = a - g
    assert norm(a) > 0
    alignment = 2*(g @ a)
    penalty = g @ g
    reduction = (alignment-penalty) / (norm(a)*(norm(a)+norm(d)))
    np.testing.assert_allclose(1-reduction, norm(d)/norm(a), rtol=0, atol=2.e-14)
    return dict(reduction=reduction, gravity_over_distance=norm(g)/norm(a),
                cosine=(g@a)/(norm(g)*norm(a)) if norm(g) else None,
                n_to_l_rms=rms(a), q_to_l_rms=rms(d), gravity_rms=rms(g))


def controls():
    a = np.array([1.,-1.,0.,0.])
    b = np.array([0.,0.,1.,-1.])
    for g,expected in ((a,1.),(-a,-1.),(2*a,0.),(b,1-np.sqrt(2)),(a*1.e-16,1.e-16),(a*0,0.)):
        np.testing.assert_allclose(triangle(0*a,a,g)["reduction"],expected,rtol=1.e-14,atol=0)


def blocks(raw, count):
    """Use the same comoving size at both resolutions and subtract Q-N first."""
    size = len(raw["q0"])
    assert size in (64,128) and size%count==0
    w=size//count
    data={}
    for key,x in raw.items():
        assert x.shape==(size,)*3 and np.isfinite(x).all()
        data[key]=x.reshape(count,w,count,w,count,w).mean((1,3,5)).ravel()
    p=np.indices((count,)*3).reshape(3,-1).T
    basis=np.linalg.qr(np.column_stack((np.ones(len(p)),p-p.mean(0))),mode="reduced")[0]
    for name,k in (("centered",1),("detrended",4)):
        u=basis[:,:k]
        yield name,{key:v-u@(u.T@v) for key,v in data.items()}


def report(f):
    qi,li=f["q0"],f["l0"]
    out={}
    for label in ("early","late","half"):
        if "g_"+label not in f:
            continue
        g,n=f["g_"+label],f["n_"+label]
        l=f["l_"+("early" if label=="half" else label)]
        q=n+g
        gap=q-l
        # For the half-step test only the baryon-only pair changes its time step.
        out[label]=dict(field=triangle(n,l,g),change=triangle(n-qi,l-li,g),
                        q_rms=rms(q),n_rms=rms(n),l_rms=rms(l),q_over_l=norm(q)/norm(l),
                        gap_over_initial=norm(gap)/norm(qi-li),gravity_over_change=norm(g)/norm(q-qi),
                        initial_projection=((qi-li)@gap)/(gap@gap))
    g0,g1=f["g_early"],f["g_late"]
    out["interval"]=dict(gravity_growth=norm(g1)/norm(g0),
                         gravity_cosine=(g1@g0)/(norm(g1)*norm(g0)),
                         q_over_l_growth=out["late"]["q_over_l"]/out["early"]["q_over_l"],
                         gap_growth=out["late"]["field"]["q_to_l_rms"]/out["early"]["field"]["q_to_l_rms"],
                         change=triangle(f["n_late"]-f["n_early"],f["l_late"]-f["l_early"],g1-g0))
    return out


def load_run(level):
    raw={m+"0":seed13(m) if level==13 else read(m,root="seed").astype(float) for m in "ql"}
    epochs={}
    for label,suffix,step in (("early","",8),("late","long",160),("half","half",16)):
        if label=="half" and level!=13:
            continue
        d={}
        for m in ("qn" if label=="half" else "qnl"):
            path=Path(m+str(level)+suffix)
            reject_negative_internal_energy((path/f"rank_{i}.log").read_text() for i in range(8 if m=="l" else 16))
            a,d[m]=snapshot(m,2 if str(path)=="q14long" else 1,step,level,path)
            np.testing.assert_allclose(a,.011699877790578905 if label=="late" else .01007596192292711,
                                       rtol=1.e-10,atol=0)
            epochs[str(path)]=a
        raw["g_"+label]=d["q"]-d["n"]
        raw["n_"+label]=d["n"]
        if "l" in d:
            raw["l_"+label]=d["l"]
    return raw,epochs


def main():
    controls()
    refs={k:json.loads(Path(k+".json").read_text()) for k in ("early","late","terms")}
    result={}
    for level in (13,14):
        raw,epochs=load_run(level)
        rows=[]
        for count in (32,16,8):
            for mode,f in blocks(raw,count):
                measures=report(f)
                for label in ("early","late"):
                    ref=refs[label]["levels"][str(level)][str(count)][mode]
                    for m in "ql":
                        np.testing.assert_allclose(measures[label][m+"_rms"],ref[m]["final_rms"],rtol=1.e-10,atol=0)
                if level==14:
                    ref=refs["terms"]["spatial"][str(count)][mode]
                    row=measures["late"]
                    np.testing.assert_allclose([row["field"]["q_to_l_rms"],row["field"]["gravity_rms"],
                                                row["initial_projection"],row["gravity_over_change"]],
                                               [ref["gap_rms"],ref["term_rms"]["gravity"],
                                                ref["projection"]["seed"],ref["gravity_over_q_change"]],rtol=1.e-9,atol=0)
                rows.append(dict(count=count,block_kpc_h=100000/128/count,mode=mode,**measures))
        result[level]=dict(epochs=epochs,rows=rows)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
