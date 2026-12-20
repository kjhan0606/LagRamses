"""Bound shape-only classification with arbitrary dependence among latent draws."""
import csv
import numpy as np
from scipy.special import ndtr, ndtri


def table(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def axes(design, covariance):
    C = np.linalg.cholesky(covariance)
    q,_ = np.linalg.qr(np.linalg.solve(C,design),mode="complete")
    transform = np.linalg.solve(C.T,q[:,2:]).T
    np.testing.assert_allclose(transform@design,0.,atol=1.e-12)
    np.testing.assert_allclose(transform@covariance@transform.T,np.eye(len(C)-2),atol=1.e-12)
    return transform


def main():
    data = np.load("signals.npz",allow_pickle=False)
    selected = table("selection")
    rates = table("rates")
    groups = table("rar_p2_wallaby_nfw_1769197")+table("rar_p2_dr2h_predict_1773349")
    parts, joint = [], []
    for prior in sorted(set(t["prior"] for t in selected)):
        for model in ("beam_independent_channels","autocorrelation_hanning"):
            for policy in ("cover","fixed360"):
                series = []
                for row in selected:
                    if row["prior"]!=prior:
                        continue
                    name,i = row["name"],int(row["index"])
                    g, = [t for t in groups if t["name"]==name and t["prior"]==prior]
                    tag = row["batch"]
                    src, = [t for t in table(tag+"_targets") if t["name"]==name]
                    flux, = [t for t in table("DR1_flux" if tag=="DR1" else "DR2H_meta")
                             if t["name"]==name and t["team_release"]==src["team_release"]]
                    dv = 299792.458*18518.5185/float(flux["freq"])
                    # Use one envelope per object across both models, both
                    # meshes, both stellar assumptions and every draw.
                    needed = max(float(t["max_needed"]) for t in table("controls") if t["name"]==name)
                    window = 360 if policy=="fixed360" else needed
                    assert window>=needed
                    def multiplier(half):
                        n = int(np.ceil(half/dv))
                        v = np.arange(-n,n+1)*dv
                        value = v@v
                        if model=="autocorrelation_hanning":
                            value += 2*(2/3*(v[:-1]@v[1:])+1/6*(v[:-2]@v[2:]))
                        return value
                    cov = data[f"{i}_{model}_200"]*multiplier(window)/multiplier(200.)
                    check = data[f"{i}_{model}_300"]*multiplier(window)/multiplier(300.)
                    np.testing.assert_allclose(cov,check,rtol=1.e-10,atol=1.e-12)
                    M = axes(data[f"design{i}"],cov)
                    key = f"{i}_{prior}"
                    valid = np.maximum(data[key+"_fine_bad"],data[key+"_base_bad"]).max(axis=0)==0.
                    s = data[key+"_fine"]
                    diff = (s[0]-s[1])@M.T
                    d2 = np.sum(diff**2,axis=1)
                    original, = [r for r in rates if r["name"]==name and r["prior"]==prior
                              and float(r["window"])==300 and r["noise"]==model and r["subset"]=="all"]
                    np.testing.assert_allclose(ndtr(.5*np.sqrt(d2*multiplier(window)/multiplier(300))).mean(),
                                              float(original["shape_accuracy"]),atol=1.e-12)
                    assert valid.any()
                    base = data[key+"_base"]
                    base2 = np.sum(((base[0]-base[1])@M.T)**2,axis=1)
                    item = dict(prior=prior,noise=model,policy=policy,name=name,pgc=g["group_pgc"],
                                satellite=g["satellite"],half_width=np.ceil(window/dv)*dv,
                                combinations=len(M),valid=int(valid.sum()),mean_d2=d2[valid].mean(),
                                base_d2=base2[valid].mean(),known_accuracy=ndtr(.5*np.sqrt(d2[valid])).mean())
                    series.append(item)
                    parts.append(item)
                assert len(series)==7 and len({r["pgc"] for r in series})==6
                # No independence assumption on the nuisance draws. Independent
                # measurement noise between galaxies is still necessary here.
                for sample in ("all","no_partial","centrals","without_J124433","one_per_group"):
                    use = [r for r in series if sample=="all"
                           or (sample=="no_partial" and r["valid"]==4096)
                           or (sample=="centrals" and int(r["satellite"])==0)
                           or (sample=="without_J124433" and "J124433" not in r["name"])
                           or (sample=="one_per_group" and "J103523" not in r["name"])]
                    total = sum(r["mean_d2"] for r in use)
                    base = sum(r["base_d2"] for r in use)
                    assert total>0 and base>0
                    top = max(use,key=lambda r:r["mean_d2"])
                    joint.append(dict(prior=prior,noise=model,policy=policy,sample=sample,count=len(use),
                                  rank=sum(r["combinations"] for r in use),rms_d=np.sqrt(total),
                                  bound=ndtr(np.sqrt(total)/2),bound_base=ndtr(np.sqrt(base)/2),
                                  gain_for_80=2*ndtri(.80)/np.sqrt(total),largest=top["name"],
                                  share=top["mean_d2"]/total))
    write("contributions",parts)
    write("joint",joint)
    print("CONDITIONAL_BOUND_VERIFIED")


if __name__=="__main__":
    main()
