"""Plot the initial six unflagged galaxies without using test velocities."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def main(candidates,groups,predictions,output):
    candidates=[r for r in read(candidates) if float(r['qflag'])==0]
    groups={r['name']:r for r in read(groups)}
    predictions=read(predictions)
    if len(candidates)!=6:
        raise ValueError('Expected six unflagged initial candidates')
    plt.rcParams.update({'font.size':10,'axes.labelsize':10,'xtick.labelsize':9,
                         'ytick.labelsize':9,'legend.fontsize':10,'font.family':'serif',
                         'pdf.fonttype':42})
    fig,axs=plt.subplots(3,2,figsize=(7.1,5.6),sharex=True)
    colors={'qumond':'#2166ac','nfw':'#b35806'}
    for i,(ax,candidate) in enumerate(zip(axs.flat,candidates,strict=True)):
        name=candidate['name'];beam=float(candidate['beam_major_arcsec'])
        nominal=[r for r in predictions if r['name']==name and r['prior']=='constant_sfr_broad']
        alternative=[r for r in predictions if r['name']==name and r['prior']=='broad_formed_mass']
        nominal.sort(key=lambda r:float(r['radius_arcsec']));alternative.sort(key=lambda r:float(r['radius_arcsec']))
        radius=np.array([float(r['radius_arcsec'])/beam for r in nominal])
        for model,color in colors.items():
            lower,median,upper=(np.array([float(r[f'{model}_{q}']) for r in nominal]) for q in ('p16','p50','p84'))
            alt=np.array([float(r[f'{model}_p50']) for r in alternative])
            ax.fill_between(radius,lower,upper,color=color,alpha=.18,linewidth=0)
            ax.plot(radius,median,color=color,marker='o',markersize=3,label={'qumond':'QUMOND','nfw':'NFW'}[model])
            ax.plot(radius,alt,color=color,linestyle='--',linewidth=1.)
        ax.text(.04,.94,groups[name]['common_name'],transform=ax.transAxes,ha='left',va='top',fontsize=10)
        if i==0:
            ax.legend(loc='lower right',frameon=False,handlelength=1.4,borderpad=.1,labelspacing=.2)
        ax.set_xlim(.25,3.8)
        ax.set_ylim(0,ax.get_ylim()[1]*1.15)
        ax.tick_params(direction='in',top=True,right=True)
        if i%2==0:
            ax.set_ylabel(r'$V_c\;[\mathrm{km\,s^{-1}}]$')
    for ax in axs[-1]:
        ax.set_xlabel(r'$\theta/\theta_{\rm beam}$')
    fig.subplots_adjust(left=.11,right=.985,bottom=.1,top=.985,wspace=.2,hspace=.08)
    fig.savefig(output)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('candidates','groups','predictions','output'):
        parser.add_argument(name,type=Path)
    main(**vars(parser.parse_args()))
