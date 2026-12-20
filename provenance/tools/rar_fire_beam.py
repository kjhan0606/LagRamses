"""Beam-weighted H I first moments at three major-axis offsets, blind to velocities."""
import os
import sys
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0,'.')
import dense
from transfer import image
from fixed import read, write, halo_inputs, quantiles, G, ARCSEC, KPC, nfw, PRIORS

NAME='WALLABY J124433-021916'
R=np.arange(3)+.5
CENTRES=np.array([31,95,159])


def one(table,**keys):
    item,=[t for t in read(table) if t['name']==NAME and all(t[k]==v for k,v in keys.items())]
    return item


def kernels(x,gas,geo,meta,n):
    """Polar quadrature for a thin emitter. The column and area factors in cos i cancel."""
    inc,pa=np.deg2rad([float(geo[k]) for k in ('inclination_deg','pa_deg')])
    a=np.deg2rad(float(meta['beam_pa']))-pa
    ratio=float(meta['beam_minor_arcsec'])/float(meta['beam_major_arcsec'])
    theta=2*np.pi*np.arange(n)/n
    u=x[:,None]*np.cos(theta)
    v=x[:,None]*np.cos(inc)*np.sin(theta)
    def integrate(side):
        du=u[None,:,:]-side*R[:,None,None]
        along=du*np.cos(a)+v*np.sin(a)
        across=v*np.cos(a)-du*np.sin(a)
        B=np.exp(-4*np.log(2)*(along**2+(across/ratio)**2))*(x*gas)[None,:,None]
        B/=B.sum(axis=(1,2),keepdims=True)
        return B.sum(2),np.sin(inc)*(B@np.cos(theta))
    flux,w=integrate(1)
    opp,reverse=integrate(-1)
    np.testing.assert_allclose(flux.sum(1),1.,atol=1.e-13)
    np.testing.assert_allclose(opp,flux,atol=1.e-13)
    np.testing.assert_allclose(reverse,-w,atol=1.e-13)
    return flux,w,np.sin(inc)


def measure(x,b,q,slope,tag,draws,donors,halo,kernels,sigma):
    f,w,sini=kernels
    d=draws[tag+'distance_mpc']
    r=d[:,None]*beam*1.e3/ARCSEC*x
    assert np.isfinite(r).all() and r.min()>0
    pressure=sigma**2*slope
    q2=r*q*(KPC/1.e6)+pressure
    v2=r*b*(KPC/1.e6)+pressure
    if halo=='NFW':
        v2+=nfw(draws[tag+'halo_mass_msun'],draws[tag+'concentration'],r)
        ok=np.ones_like(v2,dtype=bool)
    else:
        _,z=donors[halo]
        radius=z['radius']
        ok=(r>=radius[0])&(r<=radius[-1])
        v2+=G*np.interp(r,radius,z['dm_mass'])/r
    ok &= (q2>0)&(v2>0)
    # Exclude unsupported flux from both centroids. Never fill it with a physical speed.
    coverage=ok@f.T
    assert coverage.min()>.5
    def project(speed2):
        return (np.sqrt(np.where(ok,speed2,0.))@w.T)/coverage
    return project(q2),project(v2),coverage


def plot(rows):
    fig,axes=plt.subplots(1,3,figsize=(9.6,3.65),sharex=True,sharey=True,
                          gridspec_kw=dict(wspace=0))
    for j,(ax,halo) in enumerate(zip(axes,('m11i','m11e','NFW'))):
        ax.axhline(0,color='.45',lw=.8,ls=':')
        for key,label,color,symbol,shift in [('projected','Before beam','#9e4527','s',-.035),
                                             ('diff','After beam','#005483','o',.035)]:
            rr=[v for v in rows if v['prior']==PRIORS[0] and v['case']=='fine'
                and v['halo']==halo and v['selection']=='aperture' and v['ring']!=0]
            lo,y,hi=np.array([[v[key+i] for i in ('16','50','84')] for v in rr]).T
            ax.errorbar(R+shift,y,[y-lo,hi-y],color=color,marker=symbol,ls='none',
                        ms=5,capsize=3,label=label)
        ax.text(.05,.93,halo,transform=ax.transAxes,va='top',fontsize=12)
        ax.set(xticks=R,xlim=(.14,2.86))
        if j==0:
            ax.set_ylabel(r'$v_{\rm los,Q}-v_{\rm los,halo}$ (km s$^{-1}$)')
            ax.legend(loc='lower right',frameon=False,fontsize=10)
    axes[0].set_ylim(-27,25)
    fig.supxlabel('Major-axis offset (beam FWHM)',fontsize=11,y=.015)
    fig.subplots_adjust(left=.085,right=.99,top=.98,bottom=.19)
    for ext in ('png','pdf'):
        fig.savefig('beam.'+ext,dpi=145)


def main():
    global beam
    meta=one('DR1_maps')
    beam=float(meta['beam_major_arcsec'])
    entry=one('rings')
    selection,=[v for v in read('summary') if v['name']==NAME and v['strength']==v['chosen']]
    strength=float(selection['chosen'])
    scores,_,(src,stars,profiles,_)=image(entry)
    row,=[v for v in scores if v['strength']==strength]
    assert row['supported']==1 and strength==5. and int(src['full_stellar_annuli'])==3
    np.testing.assert_allclose(row['rms'],float(selection['rms']),rtol=1.e-8)
    gas=profiles[strength]
    cutoff=float(src['supported_radius_arcsec'])/beam
    draws=np.load('draws.npz',allow_pickle=False)
    order=json.loads(Path('contract.json').read_text())['candidate_order']
    donors=halo_inputs()
    assert set(donors)=={'m11i','m11e'}
    rows,checks,profile=[],[],[]
    for prior in PRIORS:
        tag='candidate'+str(order.index(NAME))+'_'+prior+'_'
        d=draws[tag+'distance_mpc']
        assert d.shape==(4096,)
        mstar=d**2*float(one('stellar',prior=prior,template_lines='1')['enclosed_stellar_mass_per_DA_Mpc2'])
        selected=np.all(draws[tag+'radius_kpc']<=20.,axis=1)
        for mesh,config in zip(('baseline','fine'),dense.CASES[:2]):
            data=dense.solve(stars,gas,src,prior,config,int(os.environ['SLURM_CPUS_PER_TASK']))
            x,b,q=np.array([[p[k] for k in ('radius_beams','g_baryon_m_s2','g_qumond_m_s2')]
                            for p in data]).T
            assert len(x)==320 and np.isfinite([b,q]).all()
            np.testing.assert_array_equal(x[CENTRES],R)
            old=[v for v in read('residuals') if v['name']==NAME and v['prior']==prior and v['case']==mesh]
            np.testing.assert_allclose([b[CENTRES],q[CENTRES]],
                np.array([[float(v[k]) for k in ('g_bar','g_Q')] for v in old]).T,rtol=1.e-8,atol=1.e-20)
            def emission(r):
                return dense.surface_profiles(stars,gas,src,prior,r,1.,16.)[1]/1.36
            hi=emission(x)
            assert max(cutoff,3)+1<5 and hi.min()>=0 and hi[-1]==0
            grad=(emission(x+1.e-5)-emission(x-1.e-5))/2.e-5
            slope=np.divide(x*grad,hi,out=np.zeros_like(x),where=hi>0)
            for i,r in enumerate(x):
                profile.append(dict(prior=prior,mesh=mesh,r_beam=r,sigma_hi=hi[i],gbar=b[i],gQ=q[i]))
            for case,step,variant,sigma in [(mesh,2,'r_outer',0)]+([] if mesh=='baseline' else [
                    ('quadrature',4,'r_outer',0),('g_outer',2,'g_outer',0),('z_outer',2,'z_outer',0),
                    ('pressure8',2,'r_outer',8),('pressure12',2,'r_outer',12)]):
                ix=np.arange(step//2-1,len(x),step)
                geo=one('DR1_geo',variant=variant)
                kernel=kernels(x[ix],hi[ix],geo,meta,512//step)
                f,w,sini=kernel
                for halo in ['m11i','m11e','NFW']:
                    vq,vh,cov=measure(x[ix],b[ix],q[ix],slope[ix],tag,draws,donors,halo,kernel,sigma)
                    radius=draws[tag+'radius_kpc']
                    circular2=radius*b[CENTRES]*(KPC/1.e6)
                    if halo=='NFW':
                        circular2+=nfw(draws[tag+'halo_mass_msun'],draws[tag+'concentration'],radius)
                    else:
                        host,z=donors[halo]
                        assert radius[selected].max()<z['radius'][-1]
                        circular2+=G*np.interp(radius,z['radius'],z['dm_mass'])/radius
                    intrinsic=np.sqrt(radius*q[CENTRES]*(KPC/1.e6))-np.sqrt(circular2)
                    if mesh=='baseline':
                        old=[t for t in read('previous') if t['name']==NAME and t['prior']==prior
                             and t['selection']=='aperture' and t['halo']==halo]
                        np.testing.assert_allclose(np.median(intrinsic[selected],axis=0),
                                                   [float(t['diff50']) for t in old],atol=1.e-7)
                    masks={'aperture':selected}
                    if halo!='NFW':
                        masks['mass_window']=selected&(abs(np.log10(host['Mstar90']/mstar))<=.3)
                    for cut,mask in masks.items():
                        if not mask.any():
                            continue
                        key=dict(prior=prior,halo=halo,case=case,selection=cut,draws=int(mask.sum()))
                        for j in range(3):
                            checks.append(dict(**key,ring=j+1,coverage_min=cov[mask,j].min(),
                                beyond_stars=f[j,x[ix]>3].sum(),beyond_hi=f[j,x[ix]>cutoff].sum()))
                        # Ring 0 encodes the discrete second difference, not a central speed.
                        valid=mask&(cov.min(1)>=.99)
                        if not valid.any():
                            continue
                        for j in (1,2,3,0):
                            def pick(a):
                                return a[valid,j-1] if j else a[valid]@np.array([1.,-2.,1.])
                            diff=pick(vq-vh)
                            rec=dict(**key,ring=j,used=int(valid.sum()),fraction_positive=(diff>0).mean())
                            quantiles(rec,circular=pick(intrinsic),projected=sini*pick(intrinsic),
                                      q=pick(vq),halo_los=pick(vh),diff=diff)
                            rows.append(rec)
                print(prior,case,'verified',flush=True)
    write('beam',rows)
    write('checks',checks)
    write('profile',profile)
    plot(rows)


if __name__=='__main__':
    main()
