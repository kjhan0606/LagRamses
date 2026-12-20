"""Predict held-out H I emission and test the resulting circular speeds, without velocities."""
import os
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import nnls

sys.path.insert(0, '.')
from sphere import controls, read, solve, write
from rar_paper2_wallaby_force import solve as fields, CASES, PRIORS
from rar_paper2_wallaby_hi_radial import (read_maps, design, fit_profile, CHANNEL_HZ, SIGMA_COEFF)

PILOT = 'WALLABY J125956-192430'
GRID = (.3, 1., 3., 5., 7., 10., 15., 20., 30., 40., 60., 100., 150., 200., 300., 500., 1000.)


def image(entry):
    name, tag = entry['name'], entry['batch']
    release = 'DR2H' if tag == 'DR2H' else 'DR1'

    def rows(table, **filters):
        return [t for t in read(table) if t['name'] == name and all(t[k] == v for k,v in filters.items())]

    src, = rows(tag+'_targets')
    filt = dict(team_release=src['team_release'])
    moment, = rows(release+'_mom', **filt)
    count, = rows(release+'_chan', **filt)
    geo, = rows(tag+'_geo', variant='r_outer')
    if release == 'DR2H':
        meta, = rows('DR2H_meta', **filt)
        assert moment['id'] == meta['id']
        root = Path(moment['map_dir'])
    else:
        meta, = rows('DR1_flux', **filt)
        quality, = rows('DR1_quality', **filt)
        meta.update(quality)
        position, = rows('DR1_maps', **filt)
        src.update(ra=position['ra'], dec=position['dec'])
        root = Path('DR1_images')
    assert moment['plane'] == count['plane']
    assert moment['file'].endswith('_mom0.fits') and count['file'].endswith('_chan.fits')
    assert int(src['full_stellar_annuli']) == int(entry['rings'])
    assert float(src['qflag']) == float(entry['qflag'])
    data = read_maps(src, {name:moment}, {name:count}, root, Path(release+'_counts'))
    prep = design(src, data, geo)
    nodes,M,D,radius,axis = prep
    beam = float(src['beam_major_arcsec'])
    np.testing.assert_allclose([beam, data['beam_major']], float(entry['beam_arcsec']))
    ok = data['valid']
    scale = float(meta['f_sum_corr'])/float(meta['f_sum'])
    factor = SIGMA_COEFF*(1+float(src['redshift']))**4/data['beam_area']*scale
    obs = data['image'][ok]*factor
    sigma = float(meta['rms'])*CHANNEL_HZ*np.sqrt(data['count'][ok])*factor
    assert sigma.min() > 0
    pixels = data['pixel_area']/data['beam_area']
    weights = np.sqrt(pixels)/sigma
    x = data['east'][ok]-float(geo['east_arcsec'])
    y = data['north'][ok]-float(geo['north_arcsec'])
    phi = np.deg2rad(float(geo['pa_deg']))
    u = x*np.sin(phi)+y*np.cos(phi)
    v = x*np.cos(phi)-y*np.sin(phi)
    np.testing.assert_allclose(np.hypot(u,v/axis), radius[ok])
    scores, folds, profiles = [], [], {}
    for strength in GRID:
        fit, profile = fit_profile(src,data,meta,meta,geo,prep,True,strength,'nominal')
        profiles[strength] = profile
        if strength in (.3,1.,3.):
            variant = {.3:'weaker_smoothing',1.:'nominal',3.:'stronger_smoothing'}[strength]
            old = rows(tag+'_gas',variant=variant)
            for key in ('radius_arcsec','sigma_hi_msun_pc2'):
                np.testing.assert_allclose([t[key] for t in profile], [float(t[key]) for t in old],
                                           rtol=1e-7, atol=1e-8)
        losses = []
        for label,coord in (('major',u),('minor',v)):
            for sign in (-1,1):
                use = sign*coord > beam/2
                test = sign*coord < -beam/2
                assert use.sum() > 10 and test.sum() > 10 and not np.any(use & test)
                lam = strength*np.sqrt(use.mean())/np.median(sigma)
                A = np.vstack((M[use]*weights[use,None],lam*D))
                rhs = np.r_[obs[use]*weights[use],np.zeros(len(D))]
                coeff,_ = nnls(A,rhs,maxiter=10*M.shape[1])
                loss = np.sqrt(np.mean(((M[test]@coeff-obs[test])/sigma[test])**2))
                assert np.isfinite(loss)
                losses.append(loss)
                folds.append(dict(name=name,strength=strength,axis=label,train_sign=sign,
                                  ntrain=use.sum(),ntest=test.sum(),beam_areas=test.sum()*pixels,rms=loss))
        supported = fit['supported_crossing'] and fit['diameter_beams'] >= 2*int(entry['rings'])
        scores.append(dict(name=name,strength=strength,rms=np.mean(losses),supported=int(supported),
                           diameter_beams=fit['diameter_beams'],coverage=fit['coverage_at_crossing']))
    return scores, folds, (src,rows(tag+'_stars'),profiles,rows(tag+'_ref'))


def main():
    controls()
    inventory = read('rings')
    assert len(inventory) == len(set(t['name'] for t in inventory)) == 10
    maps, scores, folds = {}, {}, []
    for t in inventory:
        name = t['name']
        s, f, inputs = image(t)
        if name == PILOT:
            for old, new in zip(read('pilot'),s,strict=True):
                np.testing.assert_allclose([new['strength'],new['rms']],
                                           [float(old['strength']),float(old['mean_heldout_rms'])],rtol=1e-8)
            continue
        maps[name], scores[name] = inputs, s
        folds.extend(f)
    assert len(maps)==9 and len(folds)==9*4*len(GRID)
    write('cross',folds)
    write('scores',[v for s in scores.values() for v in s])
    training = [n for n in maps if float(maps[n][0]['qflag']) == 0]
    assert len(training)==7
    history, summary, accelerations = [], [], []
    for name,(src,stars,profiles,ref) in maps.items():
        donors = [n for n in training if n != name]
        loss = np.mean([[row['rms'] for row in scores[n]] for n in donors],axis=0)
        chosen = GRID[int(np.argmin(loss))]
        n = int(src['full_stellar_annuli'])
        r = np.arange(n)+.5
        for strength in sorted({1.,100.,chosen}):
            score = scores[name][GRID.index(strength)]
            key = dict(name=name,qflag=src['qflag'],rings=n,strength=strength,chosen=chosen)
            eps = []
            for prior in PRIORS:
                out = fields(stars,profiles[strength],src,prior,CASES[0],int(os.environ['SLURM_CPUS_PER_TASK']))
                np.testing.assert_array_equal([t['radius_beams'] for t in out],r)
                accelerations.extend(dict(**t,strength=strength) for t in out)
                cols = ('g_baryon_m_s2','g_qumond_m_s2')
                b,q = np.asarray([[t[c] for c in cols] for t in out]).T*1e10
                assert np.isfinite([b,q]).all()
                if strength == 1:
                    old = [t for t in ref if t['prior']==prior and float(t['full_nmesh'])==256
                           and float(t['star_height_beams'])==.1]
                    np.testing.assert_allclose([b,q],np.array([[float(t[c]) for c in cols] for t in old]).T*1e10,
                                               rtol=1e-7,atol=1e-10)
                for start in (0,1):
                    valid = q[start:].min()>0
                    limit,rule,witness = solve(r[start:],b[start:],q[start:],True,True)[:3] if valid else ('','','')
                    history.append(dict(**key,prior=prior,first_ring=start+1,minimum_speed_fraction=limit,
                                        active_rule=rule,witness=witness,noninward=' '.join(
                                            str(i+1) for i in np.flatnonzero(q<=0))))
                    eps.append(limit)
            summary.append(dict(**key,training_count=len(donors),rms=score['rms'],supported=score['supported'],
                                constant_all=eps[0],constant_outer=eps[1],formed_all=eps[2],formed_outer=eps[3]))
            print(name,strength,chosen,score['supported'],eps,flush=True)
    assert len(history)==4*len(summary)
    write('fields',accelerations)
    write('limits',history)
    write('summary',summary)


if __name__ == '__main__':
    main()
