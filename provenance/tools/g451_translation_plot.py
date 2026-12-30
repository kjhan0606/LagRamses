"""Plot gas accumulation against the initial contrast in translated G451 volumes."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def extract():
    raw = json.loads(Path('selection.json').read_text())
    assert raw['cells'] == 2015 and raw['translations'] == 256**3
    data = np.genfromtxt('conditional.csv', delimiter=',', names=True, encoding='utf-8', dtype=None)
    stages = list(raw['comparisons'])
    history = raw['mode']=='history'
    keys = ('l','q') if history else ('q','n','q_minus_n')
    assert set(data['stage'])==set(stages) and set(data['model'])==set(keys)
    table = {}
    with open('target.csv','x',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(['model','z','match','width_sigma','points','gaining','losing',
                      'initial_delta','initial_delta_sigma','initial_rate','initial_rate_sigma',
                      'target_pct','percentile','q10_pct','median_pct','q90_pct'])
        for k in keys:
            ic = raw['initial']['q' if k in ('n','q_minus_n') else k]
            d, r = ic['target_delta'],ic['target_rate']
            x = d/ic['delta_std']
            layers = []
            for stage in stages:
                sub = data[(data['model']==k) & (data['stage']==stage)]
                m = raw['comparisons'][stage]['measurements'][k]
                assert sub['count'].sum()==raw['outside']==m['outside']['count']
                assert sub['gaining'].sum()==m['outside']['gaining']
                assert np.all((sub['q10']<=sub['median']) & (sub['median']<=sub['q90']))
                assert np.all(np.diff(sub['mean_delta_sigma'])>0)
                assert np.ptp(sub['z'])==0.
                y = m['target']*100.
                z = sub['z'][0]
                for name,w,s in [('outside', '', m['outside'])]+[
                        (name,w,c) for w in ('0.01','0.05','0.1') for name,c in m[w].items()]:
                    vals = [s['target_percentile'],*[s[t]*100. for t in ('q10','median','q90')]] if s['count'] else ['']*4
                    out.writerow([k,z,name,w,s['count'],s.get('gaining',''),s.get('losing',''),
                                  d,x,r,r/ic['rate_std'],y,*vals])
                # No interpolation beyond the finite bins. Keep both tails in the table.
                body = sub[(sub['bin']>0)&(sub['bin']<31)&(sub['count']>=100)]
                assert body['mean_delta_sigma'].min() < x < body['mean_delta_sigma'].max()
                layers.append((z,x,y,body))
            table[k] = layers
    with open('paired.csv','x',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(['first','second','z','match','width_sigma','points','first_gains_second_loses',
                      'second_gains_first_loses','both_gain','both_lose','first_greater'])
        for stage in stages:
            pair = raw['comparisons'][stage]
            a,b = pair['first_second']
            z = pair['fields'][a]['z']
            m = pair['pairs']
            for tag,w,s in [('outside','',m['outside'])]+[
                    (tag,w,v) for w in ('0.01','0.05','0.1') for tag,v in m[w].items()]:
                counts = [s[t] for t in ('first_gains_second_loses','second_gains_first_loses','both_gain','both_lose')]
                assert sum(counts) <= s['count'] and s['first_greater'] <= s['count']
                out.writerow([a,b,z,tag,w,s['count'],*counts,s['first_greater']])
    return table


def plot(table):
    labels = dict(l=r'$\Lambda$CDM',q='QUMOND',n='Newtonian gas',q_minus_n='QUMOND minus Newtonian gas')
    plt.rcParams.update({'font.size':11,'axes.labelsize':11,'legend.fontsize':11,
                         'xtick.labelsize':10,'ytick.labelsize':10,'pdf.fonttype':42,
                         'axes.edgecolor':'#314658','axes.linewidth':.85})
    n = len(table)
    fig, axes = plt.subplots(n,1,sharex=True,figsize=(7.3,3.05*n+.56))
    fig.subplots_adjust(left=.155,right=.975,hspace=0.,bottom=.70/fig.get_figheight(),top=.975)
    for i,(k,layers) in enumerate(table.items()):
        ax = axes[i]
        z,x,y,body = layers[-1]
        t = body['mean_delta_sigma']
        lo,hi = 100.*body['q10'],100.*body['q90']
        lower,upper = min(y,lo.min(),0.),max(y,hi.max(),0.)
        spread = upper-lower
        ax.set(xlim=(-3.1,3.1),ylim=(lower-.1*spread,upper+.42*spread))
        ax.axhline(0.,lw=.85,color='#536677',ls=':',zorder=0)
        ax.axvline(0.,lw=.65,color='#8fa1b1',ls=':',zorder=0)
        ax.fill_between(t,lo,hi,color='#c1d5e3',alpha=.75,linewidth=0.,
                        label=f'10th–90th percentiles at $z={z:.2f}$')
        for a,_,_,rows in layers:
            last = a==z
            color,style = ('#0b506d','-') if last else (('#557883','--') if a==layers[0][0] else ('#447a66','-.'))
            ax.plot(rows['mean_delta_sigma'],100.*rows['median'],color=color,lw=1.65 if last else 1.3,
                    ls=style,label=fr'Median, $z={a:.2f}$')
        ax.plot(x,y,'o',ms=8.,color='#be480c',markeredgecolor='white',markeredgewidth=1.1,
                label=f'G451, $z={z:.2f}$',zorder=6)
        ax.text(.025,.945,labels[k],transform=ax.transAxes,va='top',fontweight='bold')
        ax.set_ylabel(r'$\Delta M_{\rm gas}/M_{\rm gas,99}$ (%)' if k!='q_minus_n'
                      else r'$(M_{\rm Q}-M_{\rm N})/M_{\rm gas,99}$ (%)')
        if i==0:
            handles,names = ax.get_legend_handles_labels()
            ax.legend([handles[j] for j in [0,len(names)-1]],[names[j] for j in [0,len(names)-1]],
                      loc='upper right',frameon=False,handlelength=1.75,borderaxespad=.36)
        elif i==1:
            handles,names = ax.get_legend_handles_labels()
            ax.legend(handles[1:-1],names[1:-1],loc='upper right',frameon=False,
                      ncol=2 if len(layers)>1 else 1,columnspacing=.95,handlelength=1.75,borderaxespad=.36)
    axes[-1].set_xlabel(r'Initial gas density contrast, $\delta_{\rm gas,99}/\sigma_{\delta}$')
    fig.align_ylabels()
    fig.savefig('initial_density.pdf',metadata={'CreationDate':None,'ModDate':None})
    fig.savefig('initial_density.png',dpi=165)
    plt.close(fig)


if __name__=='__main__':
    assert __debug__
    plot(extract())
