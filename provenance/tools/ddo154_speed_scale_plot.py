"""Draw the 13 DDO 154 circular speeds and residuals after a global speed rescaling."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('--box',type=float,required=True)
    parser.add_argument('--mesh',type=int,required=True)
    args=parser.parse_args()
    def read(name):
        with (args.source/name).open() as stream:
            return [r for r in csv.DictReader(stream) if
                    (float(r['box_kpc']),int(r['mesh']))==(args.box,args.mesh)]
    rings, scores=read('rings.csv'), read('scores.csv')
    def field(key):
        return np.array([float(r[key]) for r in rings])
    radius, observed, err=(field(k) for k in ('radius_kpc','observed_kms','uncertainty_kms'))
    assert len(radius)==13 and (np.diff(radius)>0).all()
    plt.rcParams.update({'font.size':10,'axes.labelsize':10,'legend.fontsize':10,'pdf.fonttype':42})
    fig,(top,bottom)=plt.subplots(2,1,sharex=True,figsize=(6.6,5.6),
                                  gridspec_kw=dict(height_ratios=[2.2,1],hspace=0))
    top.errorbar(radius,observed,err,fmt='o',ms=3.8,color='black',capsize=2,label='Iorio et al.')
    bottom.axhspan(-1,1,color='0.93')
    bottom.axhline(0,color='0.3',lw=.8)
    for code,key,label,color,style in [
            ('QUMOND','qumond_kms','QUMOND','#176496','-'),
            ('rational_BIMOND','rational_bimond_kms','Rational BIMOND','#ab400b','--'),
            ('NFW_plus_baryons','nfw_sparc_kms','NFW + baryons','#28815e','-.')]:
        row,=(r for r in scores if r['scaled_profile']==code and r['reference']=='observed'
              and r['anchor'] in ('','sparc_m_l_0p5') and r['stellar_offset_dex'] in ('','0')
              and r['concentration_offset_dex'] in ('','0'))
        pred=field(key)
        top.plot(radius,pred,style,color=color,label=label,lw=1.8)
        residual=(float(row['speed_multiplier'])*pred-observed)/err
        np.testing.assert_allclose(abs(residual).max(),float(row['shape_max_widths']))
        bottom.plot(radius,residual,style,color=color,lw=1.6)
    top.set_ylabel(r'$V_{\rm circ}$ (km s$^{-1}$)')
    top.text(.025,.955,'DDO 154',transform=top.transAxes,va='top')
    top.legend(loc='lower right',frameon=False,ncol=2,columnspacing=.8,handlelength=1.8)
    bottom.set(xlabel='Radius (kpc)',ylabel=r'$(A V_{\rm model}-V_{\rm circ})/\sigma_V$')
    for ax in (top,bottom):
        ax.tick_params(direction='in',right=True,top=True)
    fig.align_ylabels()
    for ext in ('pdf','png'):
        fig.savefig('ddo154_speed_scale.'+ext,bbox_inches='tight',dpi=190)
    plt.close(fig)


if __name__=='__main__':
    main()
