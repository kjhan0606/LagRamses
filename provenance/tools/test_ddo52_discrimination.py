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
    def test_four_way_calls_and_paired_controls(self):
        from ddo52_discrimination import WINDOWS
        def trial(seed, null=0.):
            r = mock(seed)
            r["models"]["qumond"].update(force_dex=.25,estimated_pressure_dex=.25)
            r["models"]["smooth_null"] = dict(force_dex=0.,status="complete",estimated_pressure_dex=null,
                null_scan=[dict(arcsec=w,dex=null) for w in WINDOWS])
            return r

        train = [trial(i) for i in range(9)]
        held = [trial(11),trial(12,.25),trial(13),trial(14)]
        for model in MODELS[1:]:
            held[1]["models"][model]["estimated_pressure_dex"] = .25
        held[2]["models"]["local_vector"].update(status="incomplete_rings",estimated_pressure_dex=None)
        held[3]["models"]["qumond"]["estimated_pressure_dex"] = 3.
        result = evaluate(train,held)["unique_qumond"]
        self.assertTrue(result["qumond_only_possible"])
        self.assertEqual(result["any_false_qumond"]["events"],1)
        self.assertEqual(result["any_false_or_incomplete_or_uncalibrated"]["events"],2)
        self.assertEqual(result["paired_clean_recovery"]["events"],1)
        self.assertEqual(result["counts_by_injection"]["qumond"]["none"],1)
        for model in (*MODELS[1:],"smooth_null"):
            self.assertEqual(result["qumond_only_by_injection"][model]["fraction"],.25)
        self.assertEqual(result["qumond_only_by_injection"]["qumond"]["fraction"],.75)

        # A smooth control touching the point prediction prevents a unique call.
        train[0] = trial(0,.25)
        overlap = evaluate(train,held)["unique_qumond"]
        self.assertFalse(overlap["qumond_only_possible"])
        self.assertEqual(overlap["counts_by_injection"]["qumond"]["multiple"],3)
        train[0]["models"]["smooth_null"] = dict(force_dex=0.,status="incomplete_rings",estimated_pressure_dex=None)
        uncal = evaluate(train,held)["unique_qumond"]
        self.assertIsNone(uncal["qumond_only_possible"])
        self.assertEqual(uncal["unavailable_bands"],["smooth_null"])
        self.assertEqual(uncal["counts_by_injection"]["qumond"]["uncalibrated"],4)
        self.assertEqual(uncal["any_false_or_incomplete_or_uncalibrated"]["fraction"],1.)
        train[0]["models"]["smooth_null"]["force_dex"] = .1
        with self.assertRaisesRegex(ValueError,"calibration null"):
            evaluate(train,held)

    def test_null_look_elsewhere(self):
        from ddo52_field_recovery import scan, RADII
        reports = [mock(i) for i in range(5)]
        for i, report in enumerate(reports):
            windows = scan(RADII)
            windows[i]["dex"] = -0.06 if i != 2 else 0.01
            row = dict(force_dex=0.,status="complete",estimated_pressure_dex=windows[3]["dex"],null_scan=windows)
            if i == 4:
                row = dict(force_dex=0.,status="incomplete_rings",estimated_pressure_dex=None)
            report["models"]["smooth_null"] = row
        result = evaluate(reports[:1],reports[1:])["smooth_null"]
        self.assertEqual(result["failed"],1)
        self.assertEqual(result["primary"]["fraction"],0.25)
        self.assertEqual(result["any_window"]["given_usable"],2/3)
        reports[1]["models"]["smooth_null"]["null_scan"].pop()
        with self.assertRaisesRegex(ValueError,"null search"):
            evaluate(reports[:1],reports[1:])

    def test_window_fidelity(self):
        from ddo52_discrimination import fidelity
        target = (0.,-.08,0.,0.,0.,0.)
        trials = [target, None, (0.,.09,0.,0.,0.,0.), (0.,-.04,0.,0.,-.07,0.),
                  (.12,-.02,0.,0.,0.,0.), (0.,-.06,.06,0.,0.,0.)]
        summary = fidelity(target,trials)
        self.assertEqual(summary["target_window"],[18,54,90])
        self.assertEqual(summary["fixed_correct_sign"],4)
        self.assertEqual(summary["failed"],1)
        self.assertEqual(summary["match_fraction"],1/6)
        self.assertEqual(summary["search_counts"],dict(ambiguous=1,displaced=1,opposite_sign=1,
                         same_centre_other_width=1,same_window_and_sign=1))
        self.assertAlmostEqual(summary["fixed_bias_dex"],(.17+.04+.06+.02)/5)
        self.assertIsNone(fidelity(trials[-1],trials)["target_window"])
        self.assertIsNone(fidelity(target,[None])["fixed_rmse_dex"])

    def test_window_score_shared_noise(self):
        from ddo52_discrimination import WINDOWS
        reports = [mock(i,0.03) for i in range(3)]
        for report in reports:
            for row in report["models"].values():
                for key, val in [("injected_scan","force_dex"),("recovered_scan","estimated_pressure_dex")]:
                    row[key] = [dict(arcsec=w,dex=row[val] if j==3 else 0.) for j,w in enumerate(WINDOWS)]
        missing = reports[-1]["models"]["nfw_plus_baryons"]
        missing.pop("recovered_scan")
        missing.update(status="incomplete_rings",estimated_pressure_dex=None)
        scores = evaluate(reports[:1],reports[1:])["feature_recovery"]
        self.assertIsNone(scores["individual"]["qumond"]["target_window"])
        self.assertAlmostEqual(scores["individual"]["local_vector"]["fixed_bias_dex"],.03)
        pair = scores["paired_qumond_minus"]["nfw_plus_baryons"]
        self.assertAlmostEqual(pair["fixed_rmse_dex"],0.)
        self.assertEqual(pair["match_fraction"],.5)
        missing["injected_scan"][0]["dex"] = .001
        with self.assertRaisesRegex(ValueError,"Changed injected"):
            evaluate(reports[:1],reports[1:])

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

    def test_development_seeds(self):
        for seed in (521501,1746289):
            with self.assertRaisesRegex(ValueError,"Development seed"):
                evaluate([mock(seed)],[mock(1)])
            with self.assertRaisesRegex(ValueError,"Development seed"):
                sector_scores([sector_mock(1)],[sector_mock(seed)])
        for bad in (False,1.,-1,"521501"):
            report = mock(2)
            report["common"]["seed"] = bad
            with self.assertRaisesRegex(ValueError,"integer"):
                evaluate([mock(0)],[report])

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
            plan = path.parent/"frozen.json"
            frozen = dict(calibration=[0],test=[1],settings=dict(weighting="natural"),revision="a"*40)
            plan.write_text(json.dumps(frozen))
            result = from_manifest(path, plan=plan)
            self.assertEqual(result["plan_sha256"],hashlib.sha256(plan.read_bytes()).hexdigest())
            for change in [dict(smooth_null=True),dict(test=[2]),dict(revision="b"*40),dict(settings=dict(weighting="robust")),
                           dict(held_changes=dict(response=1))]:
                plan.write_text(json.dumps({**frozen,**change}))
                with self.assertRaisesRegex(ValueError,"frozen plan"):
                    from_manifest(path, plan=plan)
            plan.write_text('{"test":[1],"test":[2]}')
            with self.assertRaisesRegex(ValueError,"Duplicate"):
                from_manifest(path,plan=plan)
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
            plan = path.parent/"frozen.json"
            plan.write_text(json.dumps(dict(calibration=[0],test=[1],settings=dict(weighting="natural"),
                                           revision="a"*40,smooth_null=True)))
            for seed,name in enumerate("ab"):
                folder = path.parent/name
                full = mock(seed)
                full["models"]["smooth_null"] = {}
                data = json.dumps(full).encode()
                (folder/"recovery.json").write_bytes(data)
                with (folder/"artifacts.sha256").open("a") as stream:
                    stream.write(f"{hashlib.sha256(data).hexdigest()}  recovery.json\n")
            self.assertIn("window_dex",from_manifest(path,sectors=True,plan=plan))
            (root/"recovery.json").write_text("{}")
            with self.assertRaisesRegex(ValueError,"full-ring digest"):
                from_manifest(path,sectors=True,plan=plan)
            (root/'sectors.json').write_text('{}')
            with self.assertRaises(ValueError):
                from_manifest(path, sectors=True)


class HeldPhysics(unittest.TestCase):
    def test_frozen_rule_after_map_change(self):
        train = [mock(i) for i in range(9)]
        test = mock(9)
        test["common"]["weighting"] = "robust"
        test["models"]["qumond"].update(force_dex=1.,estimated_pressure_dex=1.)
        result = evaluate(train,[test],changes={"weighting":"robust"})
        self.assertFalse(result["exchangeable_design"])
        self.assertEqual(result["held_predictions"]["qumond"],1.)
        self.assertEqual(result["intervals"]["qumond"]["bounds_dex"],[0.,0.])
        row = result["qumond_vs"]["nfw_plus_baryons"]["qumond"]
        self.assertEqual(row["counts"]["wrong"],1)
        self.assertAlmostEqual(row["pointwise_95"]["wrong_fraction"][0],.025)

    def test_kinematics_and_seed_leakage(self):
        train, test = mock(0),mock(1)
        train["common"]["radial_kms"] = 0.
        test["common"]["radial_kms"] = 2.
        change = {"radial_kms":2.}
        result = evaluate([train],[test],changes=change)
        self.assertEqual(result["held_settings"]["radial_kms"],2.)
        for bad in (None,{},{"radial_kms":1.},{"seed":1},{"radial_kms":2.,"weighting":"natural"}):
            with self.assertRaises(ValueError):
                evaluate([train],[test],changes=bad)
        with self.assertRaisesRegex(ValueError,"Repeated"):
            evaluate([train],[test,test],changes=change)
        test["models"]["qumond"]["force_dex"] = .5
        with self.assertRaisesRegex(ValueError,"force target"):
            evaluate([train],[test],changes=change)

    def test_sector_shift_and_loss(self):
        train = [sector_mock(i) for i in range(9)]
        test = sector_mock(9)
        for item in train:
            item["common"]["response"] = 0.
        test["common"]["response"] = 1.
        test["models"]["qumond"]["positive_major_axis"].update(
            streaming_dex=1.,masked_dex=10.,window_dex=None)
        out = sector_scores(train,[test],changes={"response":1.})
        def row(key):
            return out[key]["qumond_vs"]["nfw_plus_baryons"]["qumond"]
        self.assertEqual(row("masked_dex")["counts"]["wrong"],1)
        self.assertEqual(row("window_dex")["counts"]["failed"],1)
        self.assertIsNone(row("window_dex")["pointwise_95"]["wrong_given_called"])
        self.assertIsNone(row("window_dex")["pointwise_95"]["coverage_given_usable"])

    def test_no_mistakes_is_not_zero_risk(self):
        summary = score([0.]*12,[0.,0.],[1.,1.])
        lower,upper = summary["pointwise_95"]["wrong_fraction"]
        self.assertEqual(lower,0.)
        self.assertAlmostEqual(upper,1.-.025**(1./12))
