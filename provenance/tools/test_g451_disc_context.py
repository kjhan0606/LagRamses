"""Synthetic asymmetric G451 rotation curves, separate from the paired selection."""
from pathlib import Path
import unittest
from unittest.mock import Mock, patch

import numpy as np

from g451_disc_context import follow, individual, project_one
from g451_sky_rotation import RING_METHOD, paired_views
from g451_sparc import samples_for
from test_g451_equal_acceleration import reports
from test_g451_sparc import galaxy


def case(model='l', paired=False):
    native,sky=reports(l_gbar=(-10.1,-10.5,-10.9),q_gbar=(-10.1,-10.5,-10.9))
    r=native['proper_radii_kpc']
    native['native_streaming_radii_kpc']={m:list(r) if paired or m==model else [] for m in 'lq'}
    native['common_streaming_rings']=native['common_streaming_rings'] if paired else []
    sky.update(radial_method=RING_METHOD)
    resolution=dict(models={})
    for m in 'lq':
        for v in sky['models'][m]['views']:
            for fit,radius in zip(v['rings'],r,strict=True):
                fit['radius_kpc']=radius
        row=native['models'][m]
        if m!=model and not paired:
            row.update(rings=[],status='no_stars',stars=0)
            continue
        selected=dict(centre_box=[.5]*3,stars=50,first_star_id=123,stellar_mass_msun=1e7)
        omission=dict(defined_axes=50,undefined_axes=0,maximum_axis_change_deg=3.)
        row.update(status='stellar_frame',stars=50,selected=selected,
                   group=dict(selected,kinematics=dict(leave_one_out_spin=omission)),
                   particle_profile=dict(apertures=[dict(radius_kpc=x,coarse_cdm_count=0) for x in r]))
        resolution['models'][m]=dict(stellar_association=selected,
            overdensity_at_stellar_centre=dict(centre_box=selected['centre_box'],status='radius_bracketed',
            finest_cdm_target=1000000,fine_cdm_count_bounds=[1000000,1500000]))
    project=Mock(return_value=sky['models'][model])
    if not paired:
        sky=dict(stage=native['stage'],status='no_common_stellar_streaming')
    return native,sky,resolution,model,samples_for(galaxy()),project


class DiscContext(unittest.TestCase):
    def test_either_model_alone(self):
        for m,delta in [('l',.2),('q',.4)]:
            args=case(m)
            with patch('g451_sky_rotation.measure') as read:
                self.assertEqual(paired_views({},args[0])['status'],'no_common_stellar_streaming')
                read.assert_not_called()
            result=individual(*args)
            self.assertEqual(result['status'],'local_reference_available')
            self.assertEqual(result['projection']['source'],'individual_projection')
            args[-1].assert_called_once()
            self.assertEqual(args[-1].call_args.args[0],m)
            self.assertEqual(len(result['intervals']),2)
            for p in result['intervals']:
                view,=p['views']
                self.assertEqual(view['position_angles_deg'],[0])
                self.assertGreater(p['fine_sample_radii_kpc'][0],p['fine_sample_radii_kpc'][2])
                ref=p['sparc']
                self.assertEqual(ref['strict']['galaxies'],1)
                diff=np.array(ref['log_gbar'])+delta-ref['strict_rows']['a']['log_obs']
                self.assertTrue(np.allclose(view['projected_minus_sparc_median']['fine_median_dex'],diff))
                self.assertAlmostEqual(view['projected_minus_sparc_median']['outer_minus_inner_dex'],diff[0]-diff[2])

    def test_paired_reuse(self):
        for m in 'lq':
            separate,paired=case(m),case(m,True)
            result=individual(*paired)
            paired[-1].assert_not_called()
            self.assertEqual(result['intervals'],individual(*separate)['intervals'])

    def test_no_epoch_or_radius_substitution(self):
        paired=case(paired=True)
        paired[1]['stage']='old'
        with self.assertRaisesRegex(ValueError,'geometry'):
            individual(*paired)
        args=case()
        args[-1].return_value['views'][0]['rings'][1]['radius_kpc']=7.
        with self.assertRaisesRegex(ValueError,'radii'):
            individual(*args)

    def test_no_extrapolation_or_missing_partner(self):
        args=list(case())
        args[4]=samples_for([])
        result=individual(*args)
        self.assertEqual(result['status'],'no_continuous_sparc_branch')
        self.assertTrue(all(v['projected_minus_sparc_median'] is None for p in result['intervals'] for v in p['views']))
        args[3]='q'
        self.assertEqual(individual(*args)['status'],'no_resolved_streaming')
        args[-1].assert_called_once()

    def test_reject_poorly_resolved_or_unstable_frame(self):
        args=case()
        args[2]['models']['l']['overdensity_at_stellar_centre']['fine_cdm_count_bounds'][0]=999999
        self.assertEqual(individual(*args)['status'],'insufficient_cdm_resolution')
        args[-1].assert_not_called()
        args=case('q')
        args[0]['models']['q']['group']['kinematics']['leave_one_out_spin'].update(defined_axes=49,undefined_axes=1)
        self.assertEqual(individual(*args)['status'],'stellar_axis_lost_on_omission')
        args[-1].assert_not_called()

    def test_no_join_across_gap_or_source_window(self):
        for mode in ['gap','window']:
            args=case()
            row=args[0]['models']['l']
            if mode=='gap':
                row['rings'][1]['flags']=['enclosed_coarse_cdm']
                row['particle_profile']['apertures'][1]['coarse_cdm_count']=1
                args[0]['native_streaming_radii_kpc']['l']=[1.,4.]
            else:
                row['rings'][1]['source_window']='inner'
            self.assertEqual(individual(*args)['status'],'no_outward_low_acceleration_interval')
            args[-1].assert_not_called()

    def test_invalid_contamination_or_failed_fits(self):
        args=case()
        args[0]['models']['l']['particle_profile']['apertures'][1]['coarse_cdm_count']=1
        with self.assertRaisesRegex(ValueError,'contamination'):
            individual(*args)
        args=case()
        args[-1].return_value['views'][0]['rings'][1]['status']='underresolved'
        self.assertEqual(individual(*args)['status'],'no_resolved_projection')

    def test_aperture_identity(self):
        r=np.array([1.,2.,4.])
        with patch('g451_disc_context.measure') as measure:
            project_one(Path('galaxy'),{},r)
            np.testing.assert_allclose(measure.call_args.args[2],np.sqrt([.5,2,8,32]))
            self.assertEqual(measure.call_args.args[3],8.)

    def test_watcher_only_advances_one_epoch(self):
        audit=dict(stage='z39',next=dict(stage='z29',pair='1923829'))
        self.assertEqual(follow(audit,['z29','1923829','1923832'])['watch'],'1923832')
        with self.assertRaises(ValueError):
            follow(audit,['z24','1923829','1923832'])
        self.assertIsNone(follow(dict(next=None),['end']))


    def test_verified_one_sided_reuse(self):
        import hashlib
        import json
        from tempfile import TemporaryDirectory
        from g451_disc_context import WATCH, RADII, observe, register

        def save(directory, marker, files):
            directory.mkdir(parents=True)
            (directory/'COMPLETE').write_text(marker)
            lines=[]
            for name,value in dict(files, **{'revision.txt':WATCH}).items():
                path=directory/name
                path.write_text(value if isinstance(value,str) else json.dumps(value))
                lines.append(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+name+'\n')
            manifest=directory/'artifacts.sha256'
            manifest.write_text(''.join(lines))
            return hashlib.sha256(manifest.read_bytes()).hexdigest()+'  '+str(manifest)+'\n'

        with TemporaryDirectory() as tmp:
            base=Path(tmp)
            ar=base/'analysis'
            native,sky,resolved,_,samples,project=case('q')
            native.update(proper_radii_kpc=RADII,stage='z29',aexp=1/30)
            resolved.update(stage='z29',z=29,verified_rar_report=True)
            sky['stage']='z29'
            writers={'l':'11','q':'12'}
            paths=[]
            for m in 'lq':
                root=base/'runs'/f'g451_z29_{m}_{writers[m]}'
                data=root/'output_00006/data_00006.h5'
                paths.append(str(data))
                native['models'][m]['snapshot']=str(data)
                if m=='q':
                    hashes=''.join(hashlib.sha256(b'x').hexdigest()+'  output_00006/'+f+'\n'
                                   for f in ('info_00006.txt','data_00006.h5'))
                    save(root,'G451_Z29_VERIFIED q',{'checkpoint.sha256':hashes})
                    data.parent.mkdir()
                    data.write_bytes(b'x')
                    (data.parent/'info_00006.txt').write_bytes(b'x')
            for target in (native['models']['q']['rings'],native['models']['q']['particle_profile']['apertures']):
                target[:]=[dict(radius_kpc=r,coarse_cdm_count=0,flags=['outside']) for r in RADII[:2]]+target+[
                    dict(radius_kpc=r,coarse_cdm_count=0,flags=['outside']) for r in RADII[5:]]
            for view in project.return_value['views']:
                view['rings']=[dict(status='missing')]*2+view['rings']+[dict(status='missing')]*4
            save(ar/'g451_stellar_watch_1','G451_STELLAR_WATCH_VERIFIED z39',{
                'audit.json':dict(stage='z39',next=dict(stage='z29',pair='3',**writers)),'next.txt':'z29 3 2'})
            rar=save(ar/'g451_rar_epoch_2','G451_RAR_EPOCH_VERIFIED z29',{
                'pair.json':native,'projected_rotation.json':sky})
            res=save(ar/'g451_resolution_2','G451_RESOLUTION_VERIFIED z29',{
                'resolution.json':resolved,'stellar_rar.json':native})
            counts=dict(l=0,q=50)
            summary=dict(stage='z29',triggered=True,active_stars=counts,status='no_common_rar_interval')
            audit=dict(stage='z29',pair='3',writers=writers,triggered=True,next=None,snapshots=paths,
                       census={m:dict(active_stars=n) for m,n in counts.items()})
            save(ar/'g451_stellar_watch_2','G451_STELLAR_WATCH_VERIFIED z29',{
                'audit.json':audit,'request.txt':WATCH+' z29 3 11 12 1','next.txt':'end',
                'summary.json':summary,'products.sha256':rar+res})
            self.assertTrue(register(base,'1','2','z29'))
            with patch('g451_disc_context.project_one',return_value=project.return_value) as direct:
                r=observe(base,'2','z29',samples)
                direct.assert_called_once()
                self.assertEqual(r['models']['q']['status'],'local_reference_available')
                self.assertEqual(r['models']['l']['status'],'no_active_stars')
                self.assertEqual(r['paired_status'],'no_common_rar_interval')
                data.write_bytes(b'changed')
                with self.assertRaisesRegex(ValueError,'AMR input'):
                    observe(base,'2','z29',samples)


if __name__=='__main__':
    unittest.main()
