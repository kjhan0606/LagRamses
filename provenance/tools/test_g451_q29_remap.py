"""Synthetic checks for the production-layout remap comparison."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import g451_q29_remap as q
import g451_z39_fft_replay as replay
from test_g451_z39_replay import synthetic_arm


class TestRestart(unittest.TestCase):
    def test_no_contaminated_control(self):
        ref = {"RAR_QUMOND_SECANT_GUESS": "1"}
        trial = dict(ref, **dict.fromkeys(q.SWITCHES, "1"))
        q.compare_runtime([ref,ref], [trial,trial])
        with self.assertRaises(ValueError):
            q.compare_runtime([ref,trial], [trial,trial])
        with self.assertRaises(ValueError):
            q.compare_runtime([ref,ref], [trial,dict(trial, OTHER="1")])

    def test_reject_stellar_and_stale_parent(self):
        base = dict(step=960, leaves=49_000_000, model="q", aexp=1/30, particles=0,
                    active_stars=0, cumulative_births=0, sinks=0)
        self.assertTrue(q.check_parent(base))
        for k in ("cumulative_births", "active_stars", "particles", "sinks"):
            self.assertFalse(q.check_parent(dict(base, **{k:1})))
        for bad in (dict(step=779),dict(aexp=.025),dict(leaves=0),dict(sinks=-1)):
            with self.assertRaises(ValueError):
                q.check_parent(dict(base, **bad))

    def test_wrong_epoch(self):
        with self.assertRaises(ValueError):
            replay.comparison(Path("."), "remap", start=960)
        with self.assertRaises(ValueError):
            replay.comparison(Path("."), "remap", redshift=29)

    def test_new_checkpoint(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            for name in ("reference_first", "remap_first", "remap_second", "reference_second"):
                synthetic_arm(root/name, "remap")
                for log in (root/name).glob("rank_*.log"):
                    text=log.read_text()
                    for j in range(4):
                        text=text.replace(str(779+j),str(960+j)).replace(str(48640530+7*j),str(49000000+7*j))
                    log.write_text(text)
            cells = dict(zip(("ix","iy","iz"),np.unravel_index(np.arange(2015),(256,)*3)))
            with patch.object(replay.np, "genfromtxt", return_value=cells):
                kwargs=dict(start=960, leaves=49_000_000, redshift=29)
                result=replay.comparison(root, "remap", **kwargs)
                self.assertEqual(result["completed_steps"],[960,961,962])
                self.assertEqual(result["checkpoint_redshift"],29)
                with self.assertRaises(ValueError):
                    replay.comparison(root, "remap", **dict(kwargs,leaves=49_000_001))
                with self.assertRaises(AssertionError):
                    replay.comparison(root, "remap", **dict(kwargs,start=961))
