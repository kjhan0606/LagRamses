"""Resolve the initial gas variance between and within parent cells."""
from pathlib import Path
import json
import numpy as np
from peak_r2_gas import addresses, centred, control, data, FIELDS, initial, rms
from lcdm_g434_trace_density import grid


def pool(x,ids,n,multiplicity):
    np.testing.assert_array_equal(np.bincount(ids,minlength=n),np.full(n,multiplicity))
    return np.array([np.bincount(ids,weights=y,minlength=n)/multiplicity for y in x])


def stats(x):
    q,l = x[:4],x[4:]
    result = {}
    for name,sl in (("density",slice(0,1)),("velocity",slice(1,4))):
        a,b = q[sl],l[sl]
        result[name]=dict(q=rms(a),l=rms(b),difference=rms(a-b),
                          cosine=float(np.sum(a*b)/np.sqrt(np.sum(a*a)*np.sum(b*b))))
    return result


def native(lev):
    sel = np.load(FIELDS/f"origin_L{lev}.npy",allow_pickle=False).T
    meta = data(FIELDS/"summary.json")[str(lev)]
    assert sel.sum()==meta["tagged"]==7153*8**(lev-8)
    start = np.array(meta["start_xyz"])
    a = []
    for b,om in (("q",.0493017),("l",.315)):
        for name in ("deltab","velbx","velby","velbz"):
            field,lo = grid(Path(b)/f"ic{lev}"/("ic_"+name),99,lev,box_mpc_h=100.,omega_m=om)
            np.testing.assert_array_equal(start,lo)
            assert field.T.shape==sel.shape
            a.append(field.T[sel].astype(float))
        np.testing.assert_allclose(1+a[-4].mean(),meta[b]["mean_density_over_cosmic"],rtol=1e-11)
    return np.array(a),np.column_stack(np.nonzero(sel))+start


def main():
    control()
    index,offset,d2 = addresses()
    x = np.vstack([initial(b,index,offset) for b in ("q","l")])
    pos = np.column_stack(np.nonzero(index>=0))+offset
    assert x.shape==(8,len(d2))
    total = stats(centred(x))
    bands,errors = {},{}
    for lev in (11,10,9):
        y,coarse = native(lev-1)
        shape = (1<<(lev-1),)*3
        keys = np.ravel_multi_index(coarse.T,shape)
        assert np.all(np.diff(keys)>0)
        ids = np.searchsorted(keys,np.ravel_multi_index((pos//2).T,shape))
        np.testing.assert_array_equal(coarse[ids],pos//2)
        avg = pool(x,ids,len(keys),8)
        bands[lev] = stats(x-avg[:,ids])
        errors[lev-1] = dict(zip(("delta_q","vx_q","vy_q","vz_q","delta_l","vx_l","vy_l","vz_l"),
                                 np.sqrt(np.mean((avg-y)**2,axis=1)/np.var(avg,axis=1))))
        x,pos = avg,coarse
    bands[8] = stats(centred(x))
    for field,row in total.items():
        for name in ("q","l","difference"):
            frac = [bands[k][field][name]**2/row[name]**2 for k in range(8,12)]
            np.testing.assert_allclose(sum(frac),1.,atol=1.e-11,rtol=0)
            row[name+"_variance_fractions_8_to_11"] = frac
    print(json.dumps(dict(total=total,bands=bands,native_relative_rms_errors=errors),
                     indent=2,allow_nan=False))


if __name__=="__main__":
    main()
