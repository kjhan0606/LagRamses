import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from ddo52_discrimination import MODELS, evaluate, from_manifest, interval, score, sector_scores


def mock(seed, shift=0):
    return dict(common=dict(seed=seed, noise_sha256=f'{seed:064x}', weighting='natural'),
                models={m: dict(force_dex=f, estimated_pressure_dex=f+shift, status='complete')
                        for m,f in zip(MODELS,[0.,1.,-1.])})


class SingleObservation(unittest.TestCase):
    def test_rank(self):
        self.assertIsNone(interval(0, list(range(8))+[None])['bounds_dex'])
        self.assertEqual(interval(0, list(range(9)))['bounds_dex'],[-8,8])
        self.assertEqual(interval(0, list(range(19)))['bounds_dex'],[-17,17])

    def test_abstention_and_coverage(self):
        result = score([0,1,2,3,None],[0,1],[1,2])
        self.assertEqual(set(result['counts'].values()), {1})
        self.assertEqual(result['abstention_fraction'],0.6)
        self.assertEqual(result['coverage_given_usable'],0.5)
        self.assertEqual(result['wrong_given_called'],0.5)
        self.assertIsNone(score([None],None,None)['coverage_given_usable'])

    def test_perfect_paired_gap_does_not_imply_discrimination(self):
        train = [mock(i,2) for i in range(9)]
        held = mock(10)
        held['models']['local_vector'].update(status='pressure_at_bound',estimated_pressure_dex=None)
        result = evaluate(train,[held])['qumond_vs']
        self.assertEqual(result[MODELS[1]]['qumond']['counts']['both'],1)
        self.assertEqual(result[MODELS[2]]['local_vector']['counts']['failed'],1)

    def test_leakage(self):
        for key, value in [('noise_sha256','0'*64),('seed',0),('weighting','robust')]:
            held = mock(1)
            held['common'][key] = value
            with self.assertRaises(ValueError):
                evaluate([mock(0)],[held])

    def test_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'split.json'
            path.write_text(json.dumps(dict(calibration=[[0,'a']],test=[[1,'b']])))
            for seed, name in enumerate('ab'):
                root = path.parent/name
                root.mkdir()
                (root/'COMPLETE').write_text('DDO52_FIELD_PAIR_COMPLETE\n')
                (root/'revision.txt').write_text('a'*40)
                (root/'recovery.json').write_text(json.dumps(mock(seed)))
                (root/'artifacts.sha256').write_text(''.join(
                    f'{hashlib.sha256((root/k).read_bytes()).hexdigest()}  {k}\n'
                    for k in ('revision.txt','recovery.json')))
            self.assertEqual(len(from_manifest(path)['inputs']),2)
            (root/'recovery.json').write_text('{}')
            with self.assertRaises(ValueError):
                from_manifest(path)


def sector_mock(seed):
    data = mock(seed)
    for m, model in data['models'].items():
        x = model['force_dex']
        data['models'][m] = {
            'positive_major_axis': dict(streaming_dex=x, masked_dex=x+seed, window_dex=x+seed),
            'negative_major_axis': dict(streaming_dex=0., masked_dex=seed, window_dex=-seed)}
    return data


class SectorObservation(unittest.TestCase):
    def test_correlated_noise(self):
        result = sector_scores([sector_mock(i) for i in range(9)], [sector_mock(9)])
        for method, sign, variance in [('masked_dex', 1, 0.), ('window_dex', -1, 30.)]:
            row = result[method]['calibration_scatter']['qumond']
            self.assertEqual(row['covariance_dex2'], sign*7.5)
            self.assertEqual(row['independent_variance_dex2'], 15.)
            self.assertEqual(row['difference_variance_dex2'], variance)
        self.assertEqual(result['masked_dex']['streaming_difference_dex']['local_vector'], -1.)
        self.assertEqual(result['masked_dex']['qumond_vs'][MODELS[1]]['qumond']['counts']['correct'], 1)

    def test_missing_side_and_leakage(self):
        train = [sector_mock(i) for i in range(9)]
        held = sector_mock(9)
        for report in (train[0], held):
            report['models']['qumond']['negative_major_axis']['masked_dex'] = None
        result = sector_scores(train, [held])
        self.assertIsNone(result['masked_dex']['intervals']['qumond']['bounds_dex'])
        self.assertEqual(result['masked_dex']['qumond_vs'][MODELS[2]]['qumond']['counts']['failed'], 1)
        self.assertEqual(result['window_dex']['intervals']['qumond']['usable'], 9)
        with self.assertRaises(ValueError):
            sector_scores(train, [train[0]])
        for side in held['models']['qumond'].values():
            side['streaming_dex'] += 1
        with self.assertRaises(ValueError):
            sector_scores(train, [held])

    def test_sector_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'split.json'
            path.write_text(json.dumps(dict(calibration=[[0,'a']],test=[[1,'b']])))
            for seed, name in enumerate('ab'):
                root = path.parent/name
                root.mkdir()
                (root/'COMPLETE').write_text('DDO52_FIELD_PAIR_COMPLETE\n')
                (root/'revision.txt').write_text('a'*40)
                (root/'sectors.json').write_text(json.dumps(sector_mock(seed)))
                (root/'artifacts.sha256').write_text(''.join(
                    f'{hashlib.sha256((root/k).read_bytes()).hexdigest()}  {k}\n'
                    for k in ('revision.txt','sectors.json')))
            self.assertIn('masked_dex', from_manifest(path, sectors=True))
            (root/'sectors.json').write_text('{}')
            with self.assertRaises(ValueError):
                from_manifest(path, sectors=True)
