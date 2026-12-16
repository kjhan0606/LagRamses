"""Recompute both disc fields, halo bounds and core work at a common stellar mass."""
import csv
import json
from pathlib import Path
import numpy as np
from ddimit import fit, write, NODES, KPC, light, LIMITS
from ddwork import evaluate
from ngc2403_external_halo import halo_parameters
from ngc2403_fr02_periodic_boxes import solve_disc
from analyze_qumond_spherical_reference import UNITS_TIME_S


def read(name):
    return json.loads(Path(name+'.json').read_text())


def run():
    cfg = read('source_contract')
    assert cfg['distance_mpc']==4.04 and cfg['stellar_mass_to_light']==.5
    profile = read('profile')
    r = NODES*KPC
    np.testing.assert_allclose(r,profile['field_radii_kpc'],rtol=1e-13)
    phot = read('halo')['stellar_mass_anchors_msun']
    # Hunt et al. KINGFISH Table B.2, DDO 154, luminosity scaling only.
    phot['KINGFISH'] = 10**7.156*(4.04/4.30)**2
    rc = 1.75*light()['DDO154']
    with open('original.csv') as f:
        control = {(float(x['height']),int(x['limit'])):x for x in csv.DictReader(f)
                   if x['anchor']=='sparc_m_l_0p5'}
    stars,gas = [np.loadtxt(k+'_profile_code.dat',skiprows=1) for k in ['star','hi']]
    keys = 'mass c offset dc exponent core_kpc rms_dex rms_kms outside_kms near_best'.split()
    fits,curves = [],[]
    for h in (.2,.65):
        source = dict(cfg,gas_exp_scaleheight_code=h/64)
        ref, = [s for s in profile['settings'] if (s['height_kpc'],s['box_kpc'],s['mesh'])==(h,64,1024)]
        for tag,mstar in phot.items():
            scale = mstar/cfg['stellar_mass_msun']
            ml = .5*scale
            masses,vb,vq = solve_disc(stars,gas,source,ml,512,r,UNITS_TIME_S,4,dx=1/1024)
            print(h,tag,ml,masses,flush=True)
            np.testing.assert_allclose(masses,[mstar,cfg['gas_mass_msun_including_helium']],rtol=.02)
            if tag=='sparc_m_l_0p5':
                np.testing.assert_allclose([vb,vq],[ref['baryon_kms'],ref['qumond_kms']],rtol=1e-9)
            group = [dict(dmo_m200c_msun=halo_parameters(mstar,x,0)[0]) for x in [-.15,0,.15]]
            last = np.inf
            for limit in LIMITS:
                model,stats = fit(vb**2,vq**2,mstar,group,rc,limit)
                row = dict(zip(keys,stats,strict=True),height=h)
                assert row['rms_dex']<=last+1e-8
                last = row['rms_dex']
                if tag=='sparc_m_l_0p5':
                    for k in ['rms_kms','outside_kms','core_kpc']:
                        np.testing.assert_allclose(row[k],float(control[h,limit][k]),atol=1e-5)
                work = np.zeros(3)
                if limit:
                    a,work = [evaluate(row,cfg,k) for k in (16,32)]
                    np.testing.assert_allclose(a,work,rtol=.001)
                    work[1] *= scale
                fits.append([h,tag,mstar,ml,limit,*stats,*work,.6*sum(work)/(1e49*mstar)])
                for radius,v,w,u in zip(r,vb,vq,np.sqrt(model),strict=True):
                    curves.append([h,tag,limit,radius,v,w,u,u-w])
    assert len(fits)==18 and len(curves)==216
    write('fits','height anchor mstar ml limit '+' '.join(keys)+' self_erg stars_erg gas_erg ratio_return40',fits)
    write('curves','height anchor limit radius_kpc baryon_kms qumond_kms halo_plus_disc_kms difference_kms',curves)


if __name__=='__main__':
    run()
