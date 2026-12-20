"""Conditional blind mock extraction of signed H I Major-axis dipoles.

The spatial footprint is fixed from the moment-zero and channel-count images.
The exact chosen extraction is linear in the spectral cube. Spatial
convolution commutes with sums over a fixed common frequency window.
The simulated spectral and spatial noise covariance is separable. Actual
cube noise and mask selection remain to be measured in a later test.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve
from scipy.special import logsumexp, ndtr

from rar_paper2_wallaby_hi_radial import (CHANNEL_HZ, OVERSAMPLE, SIGMA_COEFF,
                                         kernel, offsets, read_maps)

C = 299792.458
SIGMAS = np.array([7.,10.,13.])
PRIORS = ('constant_sfr_broad','broad_formed_mass')
REFERENCE_COUNT = 768
MOCK_COUNT = 400
NOISE_MODELS = ('beam_independent_channels','autocorrelation_hanning')


def read(path):
    with Path(path).open(newline='') as stream:
        return list(csv.DictReader(stream))


def write(path, records):
    with Path(path).open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(records)


def geometry(east,north,fit):
    angle=np.deg2rad(float(fit['pa_deg'])%180)
    q=np.cos(np.deg2rad(float(fit['inclination_deg'])))
    e,n=east-float(fit['east_arcsec']),north-float(fit['north_arcsec'])
    major=e*np.sin(angle)+n*np.cos(angle)
    minor=(e*np.cos(angle)-n*np.sin(angle))/q
    radius=np.hypot(major,minor)
    cosine=np.divide(major,radius,out=np.zeros_like(major),where=radius>0)
    return radius,cosine,q


def spatial_setup(source,data,fit,gas_profile,*,fixed_weights=None):
    radius,cosine,q=geometry(data['east'],data['north'],fit)
    beam=data['beam_major'];ny,nx=data['image'].shape
    psf,pad=kernel(data)
    subx=(np.arange((nx+2*pad)*OVERSAMPLE)+.5)/OVERSAMPLE-pad-.5
    suby=(np.arange((ny+2*pad)*OVERSAMPLE)+.5)/OVERSAMPLE-pad-.5
    yy,xx=np.meshgrid(suby,subx,indexing='ij')
    e,n=offsets(data['wcs'],xx,yy,float(source['ra']),float(source['dec']))
    sr,sc,_=geometry(e,n,fit)
    nodes=np.array([float(r['radius_arcsec']) for r in gas_profile])
    density=np.array([float(r['sigma_hi_msun_pc2']) for r in gas_profile])
    order=np.argsort(nodes);nodes,density=nodes[order],density[order]
    cutoff=float(source['supported_radius_arcsec'])
    faceon=np.interp(sr,nodes,density,right=0.)
    faceon*=np.clip((cutoff+beam-sr)/beam,0.,1.)
    factor=SIGMA_COEFF*(1+float(source['redshift']))**4/data['beam_area']
    intensity=faceon/q/factor
    start=pad*OVERSAMPLE
    def convolve(image):
        convolved=fftconvolve(image,psf,mode='same')
        region=convolved[start:start+ny*OVERSAMPLE,start:start+nx*OVERSAMPLE]
        return region.reshape(ny,OVERSAMPLE,nx,OVERSAMPLE).mean(axis=(1,3))
    moment0=convolve(intensity)
    rings=int(source['full_stellar_annuli'])
    weights=[];adjoint=[];pixels=[];norm=[];centres=[]
    for j in range(rings):
        mask=data['valid'] & (radius>=j*beam) & (radius<(j+1)*beam)
        if np.count_nonzero(mask)<4:
            raise ValueError('Insufficient fixed spatial support')
        centre=np.sum(moment0[mask]*cosine[mask])/np.sum(moment0[mask])
        denominator=np.sum(moment0[mask]*(cosine[mask]-centre)**2)
        if not denominator>0:
            raise ValueError('Invalid dipole brightness normalization')
        w=np.where(mask,(cosine-centre)/denominator,0.)
        if fixed_weights is not None:
            w=fixed_weights[j]
        expanded=np.repeat(np.repeat(w,OVERSAMPLE,axis=0),OVERSAMPLE,axis=1)/OVERSAMPLE**2
        expanded=np.pad(expanded,((start,start),(start,start)))
        adjoint.append(fftconvolve(expanded,psf,mode='same')*intensity)
        weights.append(w);pixels.append(int(mask.sum()));norm.append(denominator);centres.append(centre)
    # Smoothed logarithmic density slope for constant-dispersion pressure
    # support. Artificial outer taper does not define a gas pressure gradient.
    smooth=gaussian_filter1d(density,1.,mode='nearest')
    slope=nodes*np.gradient(np.log(np.maximum(smooth,.1)),nodes)
    slope=np.interp(sr,nodes,slope,right=0.)
    support=intensity>0
    # Keep the complete spatial convolution but evaluate the spectral
    # response only within the emitting portion of the padded grid.
    def convolve_emission(first):
        image=np.zeros_like(intensity)
        image[support]=intensity[support]*first
        return convolve(image)
    return dict(radius=sr[support],cosine=sc[support],q=q,intensity=intensity[support],
                weights=np.asarray(weights),adjoint=np.asarray(adjoint)[:,support],
                convolve_emission=convolve_emission,beam=beam,slope=slope[support],
                pixels=pixels,norm=norm,centres=centres)


def channel_response(dv,window):
    """Return exact bin-integrated Gaussian line moments after Hanning smoothing."""
    h=int(np.ceil(window/dv));velocity=np.arange(-h,h+1)*dv
    # Two guard channels allow Hanning response to spill into the window.
    guard=np.arange(-h-1,h+2)*dv
    edges=np.r_[guard-dv/2,guard[-1]+dv/2]
    mean_grid=np.arange(-window-50,window+51,1.)
    tables={}
    for sigma in SIGMAS:
        probabilities=np.diff(ndtr((edges[None,:]-mean_grid[:,None])/sigma),axis=1)
        # 0.25, 0.5, 0.25 response is normalized before windowing.
        hanning=.25*probabilities[:,:-2]+.5*probabilities[:,1:-1]+.25*probabilities[:,2:]
        tables[float(sigma)]=dict(first=hanning@velocity,fraction=hanning.sum(axis=1))
    return velocity,edges,mean_grid,tables


def spectral_moment(field,vrot,sys,sigma,response):
    velocity,edges,mean_grid,tables=response
    los=vrot*field['cosine']*np.sqrt(1-field['q']**2)+sys
    if np.max(np.abs(los))>max(abs(mean_grid[0]),abs(mean_grid[-1])):
        raise ValueError('Line centroid outside spectral response grid')
    first=np.interp(los,mean_grid,tables[sigma]['first'])
    fraction=np.interp(los,mean_grid,tables[sigma]['fraction'])
    return los,first,fraction


def streaming_curve(curve,grid,field,sigma,outer_slope):
    radius=field['radius'];nr=len(curve)
    vc=np.interp(radius,np.r_[0.,grid],np.r_[0.,curve])
    outside=radius>grid[-1]
    vc[outside]*=(radius[outside]/grid[-1])**outer_slope
    v2=vc**2+sigma**2*field['slope']
    return np.sqrt(np.maximum(v2,0.)),float(np.sum(field['intensity'][v2<0])/field['intensity'].sum())


def predict(field,radii,curves,response,dispersion,systemic,outer_slope):
    values=[];lost=[];invalid=[]
    for i,curve in enumerate(curves):
        sigma=float(dispersion[i]);stream,unsupported=streaming_curve(curve,radii,field,sigma,outer_slope[i])
        los,first,fraction=spectral_moment(field,stream,systemic[i],sigma,response)
        if i==0:
            # Direct convolution of the spectral first moment checks the adjoint.
            direct=field['convolve_emission'](first)
            expected=np.sum(field['weights']*direct,axis=(1,2))
            measured=field['adjoint']@first
            np.testing.assert_allclose(measured,expected,atol=1e-8,rtol=1e-8)
            # Verify the channel-table interpolation against direct bin integrals.
            v,edges,_,_=response
            pix=int(np.argmax(field['intensity']))
            prob=np.diff(ndtr((edges-los[pix])/sigma))
            prob=.25*prob[:-2]+.5*prob[1:-1]+.25*prob[2:]
            if abs(first[pix]-np.dot(prob,v))>.05:
                raise ValueError('Spectral interpolation check failed')
        values.append(field['adjoint']@first)
        lost.append(float(np.sum(field['intensity']*(1-fraction))/field['intensity'].sum()))
        invalid.append(unsupported)
    return np.asarray(values),np.asarray(lost),np.asarray(invalid)


def noise_covariance(data,field,rms,velocity,mode):
    # Pixel-space Gaussian autocorrelation bracketed by beam FWHM and
    # the autocorrelation of a Gaussian beam. The central value is one.
    matrix=data['matrix'];width=1. if mode==NOISE_MODELS[0] else np.sqrt(2.)
    half=int(np.ceil(5*width*data['beam_major']/2.355/np.sqrt(data['pixel_area'])))
    grid=np.arange(-half,half+1);yy,xx=np.meshgrid(grid,grid,indexing='ij')
    east=matrix[0,0]*xx+matrix[0,1]*yy;north=matrix[1,0]*xx+matrix[1,1]*yy
    pa=np.deg2rad(data['beam_pa'])
    along=east*np.sin(pa)+north*np.cos(pa);across=east*np.cos(pa)-north*np.sin(pa)
    corr=np.exp(-.5*((along/(width*data['beam_major']/2.35482))**2+(across/(width*data['beam_minor']/2.35482))**2))
    w=field['weights'];convolved=np.asarray([fftconvolve(a,corr,mode='same') for a in w])
    spatial=np.einsum('ijk,ljk->il',w,convolved)
    spectral=np.dot(velocity,velocity)
    if mode==NOISE_MODELS[1]:
        # Gaussian white noise filtered with normalized Hanning weights,
        # expressed at fixed post-filter RMS.
        spectral+=2*(2/3*np.dot(velocity[1:],velocity[:-1])+1/6*np.dot(velocity[2:],velocity[:-2]))
    covariance=(rms*CHANNEL_HZ)**2*spectral*(spatial+spatial.T)/2
    np.linalg.cholesky(covariance)
    return covariance


def loglikelihood(observed,predicted,covariance):
    chol=np.linalg.cholesky(covariance)
    y=np.linalg.solve(chol,observed.T).T
    p=np.linalg.solve(chol,predicted.T).T
    constant=len(chol)*np.log(2*np.pi)+2*np.log(np.diag(chol)).sum()
    distance=np.sum(y*y,axis=1)[:,None]+np.sum(p*p,axis=1)[None,:]
    cross=y@p.T
    return np.logaddexp(-.5*(distance-2*cross+constant),-.5*(distance+2*cross+constant))-np.log(2.)


def mock_scores(fields,group_by_name,prior,noise,reference,truth,rng,*,per_ring=1):
    count=len(truth[0])
    assert count==len(truth[1]) and count%2==0
    split=count//2
    outcomes=[]
    designs=[('all_rings',False,None),('omit_inner',True,None)]
    designs.extend(('omit_group_'+g,False,g) for g in sorted(set(group_by_name.values())))
    mock={}
    for name,record in fields.items():
        for model_i,model in enumerate(('qumond','nfw')):
            means=record[prior][model][truth[model_i]]
            signs=rng.choice((-1.,1.),size=count)
            covariance=record['covariance'][noise]
            mock[name,model]=signs[:,None]*means+rng.multivariate_normal(np.zeros(len(covariance)),covariance,size=count)
    for design,omit_inner,omit_group in designs:
        scores={};absolute={}
        selected=[name for name in fields if group_by_name[name]!=omit_group]
        if not selected:continue
        for truth_model in ('qumond','nfw'):
            joint={m:np.zeros((count,len(reference))) for m in ('qumond','nfw')}
            for name in selected:
                record=fields[name];crop=slice(per_ring,None) if omit_inner else slice(None)
                y=mock[name,truth_model][:,crop];cov=record['covariance'][noise][crop,crop]
                for pred_model in joint:
                    joint[pred_model]+=loglikelihood(y,record[prior][pred_model][reference,crop],cov)
            for m in joint:
                absolute[truth_model,m]=logsumexp(joint[m],axis=1)-np.log(len(reference))
            scores[truth_model]=absolute[truth_model,'qumond']-absolute[truth_model,'nfw']
        threshold_q=float(np.quantile(scores['nfw'][:split],.95))
        threshold_n=float(np.quantile(scores['qumond'][:split],.05))
        # Thresholds must define disjoint decision regions, including
        # cases where highly separated simulations invert the raw tails.
        lower,upper=min(threshold_n,threshold_q),max(threshold_n,threshold_q)
        absolute_cut={m:float(np.quantile(absolute[m,m][:split],.05)) for m in ('qumond','nfw')}
        for true in ('qumond','nfw'):
            q=scores[true][split:]>upper
            n=scores[true][split:]<lower
            q&=absolute[true,'qumond'][split:]>=absolute_cut['qumond']
            n&=absolute[true,'nfw'][split:]>=absolute_cut['nfw']
            if np.any(q&n):raise ValueError('Decision regions overlap')
            outcomes.append(dict(prior=prior,noise_model=noise,design=design,truth_model=true,
                n_galaxies=len(selected),n_rings=sum(fields[x][prior]['qumond'].shape[1]//per_ring-int(omit_inner) for x in selected),
                mocks=split,raw_q_threshold=threshold_q,raw_n_threshold=threshold_n,lower_threshold=lower,upper_threshold=upper,
                q_selected=int(q.sum()),nfw_selected=int(n.sum()),inconclusive=int((~(q|n)).sum()),
                correct_fraction=float((q if true=='qumond' else n).mean()),wrong_fraction=float((n if true=='qumond' else q).mean()),
                median_true_score=float(np.median(scores[true][split:]))))
    return outcomes


def main(args):
    sources=read(args.candidates);quality={r['name']:r for r in read(args.quality)}
    gas=read(args.hi_profiles);geometries={r['name']:r for r in read(args.geometries) if r['variant']=='r_outer'}
    mom={r['name']:r for r in read(args.mom_manifest)};chan={r['name']:r for r in read(args.chan_manifest)}
    calibration={r['name']:r for r in read(args.flux)}
    groups={r['name']:r['group_pgc'] for r in read(args.groups)}
    arrays=np.load(args.draws);rng=np.random.default_rng(20261219)
    # The joint reference and evaluation draws retain the same index
    # across galaxies (including the two objects sharing a group distance).
    draw_order=rng.permutation(4096);reference=np.arange(REFERENCE_COUNT)
    truth=[rng.integers(REFERENCE_COUNT,2*REFERENCE_COUNT,size=MOCK_COUNT) for _ in range(2)]
    used=draw_order[:2*REFERENCE_COUNT]
    fields={};summary=[];archive={};cov_rows=[]
    for i,source in enumerate(sources):
        if float(source['qflag'])!=0:continue
        name=source['name'];fit=geometries[name]
        data=read_maps(source,mom,chan,args.mom_dir,args.chan_dir)
        profile=[r for r in gas if r['name']==name and r['variant']=='nominal']
        field=spatial_setup(source,data,fit,profile)
        curves={p:{m:arrays[f'candidate{i}_{p}_{m}_kms'][used] for m in ('qumond','nfw')} for p in PRIORS}
        maximum=max(float(np.quantile(c,.999)) for p in curves.values() for c in p.values())
        window=maximum*np.sqrt(1-field['q']**2)*1.35+5*max(SIGMAS)+25.
        dv=C*CHANNEL_HZ/float(calibration[name]['freq'])
        response=channel_response(dv,window)
        rms=float(quality[name]['rms'])*float(calibration[name]['f_sum_corr'])/float(calibration[name]['f_sum'])
        cov={mode:noise_covariance(data,field,rms,response[0],mode) for mode in NOISE_MODELS}
        values={};radii=(np.arange(int(source['full_stellar_annuli']))+.5)*field['beam']
        # Shared nuisance draws between gravity prescriptions. The outer
        # streaming slope bracket tests extrapolation beyond the last ring.
        dispersion=rng.choice(SIGMAS,len(used));systemic=rng.normal(0.,5.,len(used));outer_slope=rng.uniform(-.2,.2,len(used))
        for prior in PRIORS:
            values[prior]={}
            for model in ('qumond','nfw'):
                pred,lost,unsupported=predict(field,radii,curves[prior][model],response,dispersion,systemic,outer_slope)
                values[prior][model]=pred
                archive[f'candidate{i}_{prior}_{model}']=pred
                for j,r in enumerate(radii):
                    row=dict(name=name,prior=prior,model=model,radius_arcsec=r,beam_major_arcsec=field['beam'],
                        n_pixels=field['pixels'][j],normalization_jy_hz=field['norm'][j],cosine_offset=field['centres'][j],
                        velocity_window_kms=window,channel_width_kms=dv,projected_p16=np.quantile(pred[:,j],.16),
                        projected_p50=np.median(pred[:,j]),projected_p84=np.quantile(pred[:,j],.84),
                        noise_sigma_independent=np.sqrt(cov[NOISE_MODELS[0]][j,j]),noise_sigma_hanning=np.sqrt(cov[NOISE_MODELS[1]][j,j]),
                        maximum_lost_flux_fraction=lost.max(),maximum_formally_unsupported_flux_fraction=unsupported.max())
                    summary.append(row)
        for mode,matrix in cov.items():
            archive[f'candidate{i}_{mode}_covariance']=matrix
            for j in range(len(matrix)):
                for k in range(len(matrix)):
                    cov_rows.append(dict(name=name,noise_model=mode,ring_i=j,ring_j=k,covariance_kms2=matrix[j,k]))
        fields[name]=dict(**values,covariance=cov)
        print(name,'window',round(window,1),'noise',np.sqrt(np.diag(cov[NOISE_MODELS[1]])),flush=True)
    outcomes=[]
    for prior in PRIORS:
        for mode in NOISE_MODELS:
            outcomes.extend(mock_scores(fields,{name:groups[name] for name in fields},prior,mode,reference,truth,rng))
    write('dipole_summary.csv',summary);write('covariance.csv',cov_rows);write('mock_power.csv',outcomes)
    np.savez_compressed('dipole_predictions.npz',**archive)
    Path('contract.json').write_text(json.dumps(dict(reference_draws=REFERENCE_COUNT,evaluation_draws=REFERENCE_COUNT,mocks_per_model=MOCK_COUNT,
        seed=20261219,dispersion_kms=SIGMAS.tolist(),systemic_sigma_kms=5.,outer_slope_range=[-.2,.2],
        spectral_profile='Gaussian line integrated over channels and Hanning response',
        noise_models=list(NOISE_MODELS),sample=list(fields),
        limits='fixed mask, approximate noise covariance, nominal geometry and radial interpolation/extrapolation, isolated QUMOND and unstripped NFW; no target velocities'),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('candidates','quality','hi_profiles','geometries','mom_manifest','chan_manifest','flux','groups','draws','mom_dir','chan_dir'):
        parser.add_argument(arg,type=Path)
    main(parser.parse_args())
