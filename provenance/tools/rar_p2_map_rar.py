"""Compare the QUMOND field with the empirical reference on matched angular rings."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+'.csv', 'x') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def ref(b):
    return b / -np.expm1(-np.sqrt(b/1.2e-10))


def diagnostics():
    reference = read('summary')
    selections = {t['name']:t for t in reference if float(t['qflag'])==0 and t['strength']==t['chosen']}
    assert len(selections)==7 and all(t['supported']=='1' for t in selections.values())
    scores = read('scores')
    assert len(scores)==9*17
    for name in selections:
        donors = [n for n in selections if n != name]
        means = {}
        for s in sorted({float(t['strength']) for t in scores}):
            sub=[t for t in scores if t['name'] in donors and float(t['strength'])==s]
            assert len(sub)==6 and set(t['name'] for t in sub)==set(donors)
            means[s] = np.mean([float(t['rms']) for t in sub])
        assert min(means,key=means.get)==float(selections[name]['chosen'])
    # Use the numerical field, never the reference function, to obtain g_Q.
    raw = read('fields')
    limits = read('limits')
    priors = ['constant_sfr_broad','broad_formed_mass']
    data, shifts, stats = [], [], []
    for name,choice in selections.items():
        n = int(choice['rings'])
        for prior in priors:
            checks = [t for t in limits if t['name']==name and t['strength']==choice['chosen'] and t['prior']==prior]
            assert sorted(int(t['first_ring']) for t in checks)==[1,2]
            assert all(t['active_rule']=='exact' and float(t['minimum_speed_fraction'])==0 for t in checks)
            for strength in ('1.0',choice['chosen']):
                rows = [t for t in raw if t['name']==name and t['strength']==strength and t['prior']==prior]
                np.testing.assert_array_equal([float(t['radius_beams']) for t in rows],np.arange(n)+.5)
                for row in rows:
                    b,q = [float(row[c]) for c in ('g_baryon_m_s2','g_qumond_m_s2')]
                    assert np.isfinite([b,q]).all()
                    valid = min(b,q)>0
                    data.append(dict(name=name,prior=prior,r_beams=float(row['radius_beams']),
                                     profile='nominal' if strength=='1.0' else 'transfer',strength=strength,
                                     g_bar=b,g_Q=q,g_reference=ref(b) if b>0 else '',
                                     residual_dex=np.log10(q/ref(b)) if valid else ''))
    write('predictions',data)
    for name in selections:
        for r in np.arange(int(selections[name]['rings']))+.5:
            sub = {(t['profile'],t['prior']):t for t in data if t['name']==name and t['r_beams']==r}
            assert len(sub)==4
            if any(t['residual_dex']=='' for t in sub.values()):
                continue
            def vals(profile):
                return np.array([sub[profile,p]['residual_dex'] for p in priors])
            a,b = vals('nominal'), vals('transfer')
            shifts.append(dict(name=name,r_beams=r,delta_smoothing_sfr=b[0]-a[0],
                               delta_smoothing_mass=b[1]-a[1],delta_stellar=b[1]-b[0]))
    assert len(data)==4*sum(int(t['rings']) for t in selections.values())
    write('shifts',shifts)
    for profile in ('nominal','transfer'):
        for prior in priors:
            for cut in (0.,1.):
                rows=[t for t in data if t['profile']==profile and t['prior']==prior and t['r_beams']>cut]
                valid=[t for t in rows if t['residual_dex']!='']
                d=np.array([t['residual_dex'] for t in valid])
                by_galaxy = [np.mean([t['residual_dex'] for t in valid if t['name']==n]) for n in selections]
                assert np.isfinite(by_galaxy).all()
                stats.append(dict(profile=profile,prior=prior,min_radius=cut+.5,rings=len(rows),
                                  valid=len(valid),mean_equal_galaxy_dex=np.mean(by_galaxy),median_dex=np.median(d),
                                  min_dex=d.min(),max_dex=d.max(),negative=sum(int(x<0) for x in d)))
    write('stats',stats)
    report = {}
    for cut in (0.,1.):
        sub=[t for t in shifts if t['r_beams']>cut]
        change = {}
        for col in ('delta_smoothing_sfr','delta_smoothing_mass','delta_stellar'):
            y=np.abs([t[col] for t in sub])
            change[col]=dict(median_abs=float(np.median(y)),max_abs=float(y.max()),worst=sub[int(y.argmax())])
        report[str(cut)]=dict(common_rings=len(sub),effects=change)
    Path('report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    return [t for t in data if t['profile']=='transfer' and t['residual_dex']!=''],priors


def plot(rows,priors):
    plt.rcParams.update({'font.size':10, 'pdf.fonttype':42, 'axes.spines.top':False, 'axes.spines.right':False})
    fig,(a,b)=plt.subplots(2,1,figsize=(6.5,5.9),sharex=True,gridspec_kw={'height_ratios':[1.5,1]})
    fig.subplots_adjust(left=.145,right=.978,bottom=.117,top=.97,hspace=0.)
    x=np.log10([t['g_bar'] for t in rows])
    grid=np.linspace(x.min()-.13,x.max()+.13,301)
    a.plot(grid,np.log10(ref(10**grid)),linestyle='--',c='.2',label='Empirical RAR')
    b.axhline(0,c='.25',lw=1,ls='--')
    for axis,yname in [(a,'g_Q'),(b,'residual_dex')]:
        axis.set_xlim(grid[0],grid[-1])
        axis.grid(which='major',color='.93',lw=.6)
        axis.set_axisbelow(True)
        axis.margins(y=.17)
        for name,r in sorted({(t['name'],t['r_beams']) for t in rows}):
            pair=[t for t in rows if t['name']==name and t['r_beams']==r]
            xp=np.log10([t['g_bar'] for t in pair])
            yp=np.array([t[yname] for t in pair])
            if yname=='g_Q':
                yp=np.log10(yp)
            axis.plot(xp,yp,'-',lw=.7,c='.73',zorder=1)
            for t,u,v in zip(pair,xp,yp,strict=True):
                i=priors.index(t['prior'])
                axis.scatter(u,v,s=24,c=['#145e8d','#ba5123'][i],marker=['o','^'][i],
                             zorder=3,edgecolors='white',linewidth=.45)
    for m,c,l in [('o','#145e8d','Constant SFR'),('^','#ba5123','Formed mass')]:
        a.plot([],[],m,color=c,ms=5,label=l)
    a.legend(loc='upper left',frameon=False,fontsize=10)
    a.set_ylabel(r'$\log_{10}(g_{\rm Q}/{\rm m\,s^{-2}})$')
    b.set_ylabel(r'$\log_{10}(g_{\rm Q}/g_{\rm RAR})$')
    b.set_xlabel(r'$\log_{10}(g_{\rm bar}/{\rm m\,s^{-2}})$')
    b.spines['top'].set_visible(True)
    fig.savefig('rar.pdf')
    fig.savefig('rar.png',dpi=180)


if __name__=='__main__':
    plot(*diagnostics())
