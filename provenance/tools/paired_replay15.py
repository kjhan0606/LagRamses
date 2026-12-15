"""Recover the impact of restoring the seed band from volume averages and full Fourier transforms."""
import csv

import numpy as np
from paired_mode_reference import grid, metrics, norm, read, predict


def main():
    arrays={}
    for n in (32,64):
        for seed in ("dense","extended"):
            with np.load(f"{seed}_{n}.npz") as src:
                if seed=="dense" and n==32:
                    clock=src["clock"]
                np.testing.assert_array_equal(clock,src["clock"])
                def transform(k):
                    v=src[k].copy()
                    if n==64:
                        # Sum each pair by axis to form a 32^3 box in a different order.
                        for axis in range(3):
                            v=.5*(v.take(range(0,64,2),axis)+v.take(range(1,64,2),axis))
                    return np.fft.fftn((v-v.mean())/v.mean())/v.size
                i,b,q=[transform(k) for k in ("initial","newtonian","qumond")]
                arrays[n,seed]=(i,b,q,q-b)
                if n==64 and seed=="extended":
                    p=predict(src["initial"],clock,128,cutoff=15)
    k2=sum(j*j for j in grid(32))
    summary=[]
    captures={}
    for row in read("endpoint.csv"):
        n=int(row["base"])
        lo,hi=map(int,row["band"].split("_"))
        v=(lo*lo<k2)&(k2<=hi*hi)
        i,b,q,d=[f[v] for f in arrays[n,"extended"]]
        a,u,w,h=[f[v] for f in arrays[n,"dense"]]
        label=row["pair"]
        if label=="j7_vs_j15":
            ref=h
        elif label=="taylor_vs_j15" and n==64:
            ref=p[v]
        elif label=="mesh32_vs_mesh64" and n==64:
            ref=arrays[32,"extended"][-1][v]
        elif label=="taylor_vs_j15" and n==32:
            continue
        else:
            raise ValueError("Unknown comparison")
        expected=[float(row[k]) for k in ("initial_added","initial","growth_N","growth_Q","rms_N",
                   "rms_Q","norm","reference","relative","cosine")]
        measure=[norm(i-a),norm(i),norm(b-i),norm(q-i),norm(b),norm(q),*metrics(ref,d)]
        # Normalizing the contrast and block averaging in a different order
        # changes final bits. Bound amplitudes and differences before division.
        np.testing.assert_allclose(measure[:8],expected[:8],rtol=1.e-11,atol=3.e-16)
        np.testing.assert_allclose(norm(d-ref),expected[-2]*expected[7],atol=3.e-16,rtol=1.e-11)
        np.testing.assert_allclose(measure[-1],expected[-1],atol=5.e-11,rtol=0)
        captures[n,lo,hi,label]=measure[-2]
        if label=="j7_vs_j15":
            summary.append(dict(base=n,band=row["band"],count=int(v.sum()),D=norm(d),
                seed=norm(i-a),delta_D=norm(d-h),cutoff_ratio=norm(d-h)/norm(d),
                cutoff_to_seed=norm(d-h)/norm(i-a),extra_Q=norm(q-w),extra_N=norm(b-u),
                cosine_extra=metrics(q-w,b-u)[-1]))
        assert np.isfinite(measure).all()
    assert len(captures)==16 and len(summary)==8
    with open("extra.csv","x") as file:
        writer=csv.DictWriter(file,fieldnames=summary[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)
    for key in sorted(captures):
        print(*key,captures[key])
    print("Reproduced 16 vector comparisons with an independent common-grid average.")


if __name__=="__main__":
    main()
