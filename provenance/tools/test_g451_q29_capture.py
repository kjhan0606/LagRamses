import unittest
from unittest.mock import patch
from pathlib import Path
import g451_q29_capture as trial

import numpy as np

from g451_q29_capture import PARENT, metrics, settings, switch


class Restart(unittest.TestCase):
    def test_decks(self):
        text = (PARENT/"effective.nml").read_text()
        plans = settings(text)
        for name, lines in plans.items():
            expected = {"original": (6, 961, 10**9), "promote": (6, 960, 960), "resume": (7, 961, 10**9)}
            restart, stop, every = expected[name]
            for key, value in dict(nrestart=restart, nstepmax=stop, foutput=every, noutput=1,
                                   aout=1.1, tout="1.0d100", fbackup=10**9, nsinkmax=2000,
                                   nparttot=67108864).items():
                self.assertEqual(lines.splitlines().count(f" {key}={value}"), 1)
            writes = [s for s in range(960 if restart==7 else 959, stop+1) if s % every == 0]
            self.assertEqual(writes, [960] if name=="promote" else [])
        with self.assertRaises(ValueError):
            settings(text.replace("use_mond=.true.", "use_mond=.false."))

    def test_switch(self):
        message = " RAR_QUMOND_CAPTURE_RESTART_V1 959 127 255\n"
        switch(message, "promote")
        switch("", "resume")
        for arm, log in (("original", message), ("resume", message), ("promote", ""),
                         ("promote", message*2), ("promote", message.replace("127","63"))):
            with self.subTest(arm=arm), self.assertRaises(AssertionError):
                switch(log, arm)

    def test_zoom_cannot_be_diluted_by_the_box(self):
        a = np.ones((4, 13))
        a[:, 4:7] = 0.
        a[1:, 4] = .5
        a[1:, 10:] = 1.e4
        mask = np.zeros((129, 1, 1), bool)
        mask[0, 0, 0] = True
        self.assertEqual(metrics(a, a, mask)["zoom"]["samples"], 1)
        for column in (7, 10):
            other = a.copy()
            other[0, column] += 1.9e-7
            with self.assertRaises(ValueError):
                metrics(a, other, mask)
        with self.assertRaises(AssertionError):
            metrics(a, a[::-1], mask)
        with self.assertRaises(ValueError):
            metrics(a, a, np.zeros_like(mask))

    def test_split(self):
        settings = "RAR_HDF5_PRESERVE_HILBERT=1\n"
        def runtime(p):
            return settings + ("" if p.parent.name == "original" else "RAR_QUMOND_POST_FEEDBACK_CAPTURE=1\n")
        cells = dict(zip(("ix", "iy", "iz"), np.unravel_index(np.arange(2015), (256,)*3)))
        def one(step):
            start = (step-959)*.0425
            end = start+.0425
            rows = [[step, step+1, end, 12, 0., 0., 0., 1., 0., 0., 1., 1., 1.]]
            gas = [step, .0334+(step-959)*.0001]+[1.]*32
            return dict(steps=[[step, start, end, .0425, 1]], regrids=[],
                        clock=[step, start, 2.], publications=[[step, end, 100]+[1.]*7],
                        inventory=[gas]), np.array(rows)
        left, a = one(959)
        right, b = one(960)
        joint = {k:left[k]+right[k] for k in ("steps","regrids","publications","inventory")}
        joint["clock"] = left["clock"]
        right["publications"].insert(0, [960,.0425,100]+[1.]*7)
        reset = np.array([[960,960,.0425,12,0.,0.,0.,1.,0.,0.,1.,1.,1.]])
        arms = dict(original=(joint,np.vstack((a,b))), promote=(left,a), resume=(right,np.vstack((reset,b))))
        with patch.object(trial, "read", side_effect=lambda arm, n: arms[arm]), \
             patch.object(trial, "checkpoint", return_value=dict(proper_time=2., aexp=.0334)), \
             patch.object(Path, "read_text", runtime), patch.object(trial.np, "genfromtxt", return_value=cells):
            self.assertEqual(len(trial.compare()["fields"]), 2)
            arms["resume"][1][-1, 11] = 1.03
            with self.assertRaises(ValueError):
                trial.compare()
