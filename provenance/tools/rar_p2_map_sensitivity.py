"""Change one field-solver or source setting at a time on the seven flag-0 maps."""
import os
import sys
import numpy as np

sys.path.insert(0,'.')
from transfer import read, write, fields, image, solve, CASES, PRIORS

cases = dict(baseline=CASES[0], fine=CASES[1], wide=CASES[2],
             thick=(128,.125,.2,.2,1.), taper=(128,.125,.1,.1,2.))
angles = ('g_baryon_m_s2','g_qumond_m_s2')


def main():
    archive = read('summary')
    sources = {t['name']:t for t in archive if float(t['qflag'])==0 and t['strength']==t['chosen']}
    baseline = read('fields')
    entries = [t for t in read('rings') if t['name'] in sources]
    assert len(entries)==len(sources)==7
    data, fits = [], []
    for t in entries:
        name=t['name']
        choice=sources[name]
        s=float(choice['strength'])
        scores,_,(src,stars,profiles,_) = image(t)
        row, = [r for r in scores if r['strength']==s]
        assert row['supported'] == 1
        np.testing.assert_allclose(row['rms'],float(choice['rms']),rtol=1.e-8)
        r=np.arange(int(t['rings']))+.5
        for prior in PRIORS:
            old = [v for v in baseline if v['name']==name and v['prior']==prior and float(v['strength'])==s]
            np.testing.assert_array_equal([float(v['radius_beams']) for v in old],r)
            for label,conf in cases.items():
                key=dict(name=name,prior=prior,case=label,strength=s)
                out=fields(stars,profiles[s],src,prior,conf,int(os.environ['SLURM_CPUS_PER_TASK']))
                np.testing.assert_array_equal([v['radius_beams'] for v in out],r)
                b,q=np.array([[v[c] for c in angles] for v in out]).T
                assert np.isfinite([b,q]).all() and min(b)>0 and min(q)>0
                if label=='baseline':
                    np.testing.assert_allclose([b,q],np.array([[float(v[c]) for c in angles] for v in old]).T,
                                               rtol=1.e-8,atol=1.e-20)
                # The local formula is only a diagnostic of the chosen interpolation function.
                x=b/1.2e-10
                emp=b/(-np.expm1(-np.sqrt(x)))
                local=b*(1+np.sqrt(1+4/x))/2
                d=np.log10(q/emp)
                interp=np.log10(local/emp)
                extra=np.log10(q/local)
                np.testing.assert_allclose(d,interp+extra,rtol=0,atol=1.e-14)
                if label=='baseline':
                    ref=d.copy()
                for j,v in enumerate(out):
                    data.append(dict(**key,r_beams=r[j],g_bar=b[j],g_Q=q[j],residual_dex=d[j],
                                     change_dex=d[j]-ref[j],function_dex=interp[j],field_dex=extra[j]))
                for start in (0,1):
                    error=solve(r[start:],b[start:]*1.e10,q[start:]*1.e10,True,True)[0]
                    if label=='baseline':
                        assert error==0
                    fits.append(dict(**key,start=start+1,rings=len(r)-start,minimum_speed_fraction=error,
                                     avg_dex=d[start:].mean(),function_dex=interp[start:].mean(),
                                     field_dex=extra[start:].mean(),negative=(d[start:]<0).sum(),
                                     max_shift_dex=np.max(np.abs(d[start:]-ref[start:]))))
            print(name,prior,flush=True)
    assert len(data)==250 and len(fits)==140
    write('residuals',data)
    write('spherical',fits)
    summary=[]
    for cut in (1,2):
        for prior in PRIORS:
            for label in cases:
                t=[v for v in fits if v['start']==cut and v['prior']==prior and v['case']==label]
                assert len(t)==len(set(v['name'] for v in t))==7
                summary.append(dict(start=cut,prior=prior,case=label,exact=sum(v['minimum_speed_fraction']==0 for v in t),
                                    max_error=max(v['minimum_speed_fraction'] for v in t),
                                    negative=sum(v['negative'] for v in t),rings=sum(v['rings'] for v in t),
                                    avg_dex=np.mean([v['avg_dex'] for v in t]),
                                    function_dex=np.mean([v['function_dex'] for v in t]),
                                    field_dex=np.mean([v['field_dex'] for v in t]),
                                    max_shift_dex=max(v['max_shift_dex'] for v in t)))
    write('sensitivity',summary)


if __name__=='__main__':
    main()
