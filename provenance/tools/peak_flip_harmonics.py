"""Disentangle generated short modes from the response to short initial structure."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from peak_flip_draws import draw, field, low, select, power, band, w

old=json.loads(Path("draws.json").read_text())
def dot(x,y):
    return np.bincount(band,weights=w*(x.conj()*y).real)

def one(seed):
    original=draw(seed,293)
    long=np.where(low,original,0.)
    nx,x=field(original)
    nl,l=field(long)
    np.testing.assert_allclose(power(nl)/power(nx),0,atol=1e-17)
    out=dict(seed=seed,full=power(x),generated=power(l),increment=power(x-l))
    record=old["rows"][seed-8]
    assert record["seed"]==seed
    for name in ("reverse","redraw"):
        other=-long if name=="reverse" else np.where(low,draw(seed,90317),0.)
        paired=np.where(low,other,original)
        np.testing.assert_array_equal(paired[select],original[select])
        ny,y=field(paired)
        if name=="reverse":
            h=-l
        else:
            nh,h=field(other)
            np.testing.assert_allclose(power(nh)/power(ny),0,atol=1e-17)
        # Interaction with short structure is the change left after subtracting
        # the short modes produced without any short input in each field.
        a,b=x-l,y-h
        diff=x-y
        np.testing.assert_allclose(power(diff),record[name]["diff"],rtol=1e-9,atol=0)
        np.testing.assert_allclose(power(diff),power(l-h)+power(a-b)+2*dot(l-h,a-b),rtol=1e-12,atol=0)
        out[name]=dict(diff=power(diff),generated=power(l-h),increment=power(a-b),
                       generated_projection=dot(diff,l-h),increment_sum=power(a)+power(b),
                       increment_r=dot(a,b)/np.sqrt(power(a)*power(b)),
                       original_r=dot(x,y)/np.sqrt(power(x)*power(y)))
        np.testing.assert_allclose(out[name]["original_r"],record[name]["r"],atol=1e-10,rtol=0)
    print(seed,flush=True)
    return out

def ratio(rows,k,j):
    a,b=[np.stack([r[key] for r in rows]) for key in (k,j)]
    jack=(a.sum(0)-a)/(b.sum(0)-b)
    return dict(value=a.sum(0)/b.sum(0),se=np.sqrt((len(rows)-1)*jack.var(0)))

if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(one,range(8,24)))
    summary=dict(generated_over_full=ratio(rows,'generated','full'),increment_over_full=ratio(rows,'increment','full'))
    for name in ('reverse','redraw'):
        group=[r[name] for r in rows]
        summary[name]=dict(generated_projection=ratio(group,'generated_projection','diff'),
            residual_over_difference=ratio(group,'increment','diff'),
            conditional_change=ratio(group,'increment','increment_sum'),
            median_r=np.median([r['original_r'] for r in group],axis=0),
            median_increment_r=np.median([r['increment_r'] for r in group],axis=0))
    Path('summary.json').write_text(json.dumps(dict(summary=summary,rows=rows),
        default=lambda x:x.tolist(),allow_nan=False,indent=2)+'\n')
