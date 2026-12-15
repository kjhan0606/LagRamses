"""Reproduce the Paper II figure and table from the z49 replay."""
import csv
from pathlib import Path
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def main():
    spectrum=json.loads(Path('spectra.json').read_text())
    rows=read('correlations')
    def array(key,case):
        return np.array([float(r[key]) for r in rows if r['variant']==case and r['band'].isdigit()])
    saved=np.array([r['spectra']['qumond_vs_lcdm']['density']['correlation'] for r in spectrum['bands']])
    original=np.array([float(r['archived_ratio']) for r in read('replay') if r['field']=='delta'])
    np.testing.assert_allclose(array('R_delta','archive'),original,rtol=1.e-5)
    np.testing.assert_allclose(array('r_delta','archive'),saved,atol=2.e-6,rtol=0)
    for r in read('shifts'):
        y=float(r['ratio'])
        val=(y-1)**2+2*y*(1-float(r['r']))
        np.testing.assert_allclose(val,float(r['shift'])**2,rtol=2.e-10,atol=2.e-14)
    def latex(v):
        a,b=f'{v:.2e}'.split('e')
        return '$'+a+rf'\times10^{{{int(b)}}}$'
    nums=[array(col,'dense102') for col in ('R_delta','R_C','R_v','r_delta')]
    edges=[0,.5,1,2,4,8,16,32,56]
    with open('bands.tex','x') as f:
        for i,(d,c,v,r) in enumerate(zip(*nums)):
            print(f'$[{edges[i]:g},{edges[i+1]:g})$ & {latex(d)} & {latex(c)} & {latex(v)} & $'+f'{r:.3f}$'+(r'\\' if i<7 else ''),file=f)
    x=np.sqrt(np.array([2*np.pi/25,*edges[1:-1]])*edges[1:])
    mpl.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix',
        'axes.linewidth':.65,'font.size':10,'xtick.labelsize':8.7,'ytick.labelsize':8.7,
        'axes.labelsize':11,'legend.fontsize':10,'pdf.fonttype':42,'xtick.direction':'in','ytick.direction':'in'})
    fig,(a,b)=plt.subplots(2,1,figsize=(3.43,3.78),sharex=True)
    fig.subplots_adjust(left=.192,right=.979,top=.981,bottom=.134,hspace=0)
    a.set_yscale('log')
    a.set_ylim(3.e-9,.055)
    a.set_yticks([1e-2,1e-4,1e-6,1e-8])
    a.set_ylabel(r'$R_{\delta_b}$')
    b.set_ylabel(r'$r_\delta$')
    b.set_ylim(-1.11,1.12)
    b.set_yticks([-.8,-.4,0,.4,.8])
    b.axhline(0,color='#81878c',lw=.65,ls=':',zorder=1)
    for ax,old,new in [(a,original,nums[0]),(b,saved,nums[-1])]:
        ax.set_xscale('log')
        ax.set_xlim(.24,56)
        ax.tick_params(which='both',top=True,right=True)
        ax.axvspan(16,56,color='#e8eaec',lw=0,zorder=0)
        ax.plot(x,old,'s--',mfc='white',color='#ae491d',lw=1,ms=4.4,mew=1.05,label='Original')
        ax.plot(x,new,'o-',color='#006886',lw=1,ms=3.8,label='Dense')
    a.legend(loc='lower left',frameon=False,borderaxespad=.32,handletextpad=.45,
             handlelength=1.42,labelspacing=.22)
    loc=[.5,1,2,4,8,16,32]
    b.set_xticks(loc,[f'{t:g}' for t in loc])
    b.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    b.set_xlabel(r'$k\ \ (h\,{\rm Mpc}^{-1})$',labelpad=2)
    fig.savefig('parent_signs.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


if __name__=='__main__':
    main()
