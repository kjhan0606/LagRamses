from unittest import TestCase
from lcdm_g434_adaptive_cooling import thermal_deck, settings
from lcdm_g434_adaptive_start import decks
from lcdm_g434_startup_audit import step


class Cooling(TestCase):
    def test_control(self):
        prior = decks()["adaptive"]
        current = thermal_deck(prior)
        settings(prior,current)
        for token in ("nstepmax=0","levelmax=13","ivar_refine=18","t_star=0.0",
                      "cooling=.true.","haardt_madau=.true.","J21=0.0d0","z_reion=8.5d0"):
            self.assertIn(token,current)
            with self.assertRaises(ValueError):
                settings(prior,current.replace(token,""))
        with self.assertRaises(ValueError):
            thermal_deck(decks()["fixed"])

    def test_failures(self):
        with self.assertRaisesRegex(ValueError,"Unexpected cooling"):
            step("no calls",cooling=True)
        with self.assertRaisesRegex(ValueError,"Unexpected cooling"):
            step("[RAR_COOLING_LEVEL]")
        log = ("Run completed IC/namelist omega_b consistent FFTW3 CPU direct Poisson solver enabled "
               "FFT direct solve DONE [RAR_COOLING_LEVEL] ")
        for fault in ("Too many iterations in solve_cooling", "*** DIAG rank=2 cooling"):
            with self.assertRaisesRegex(ValueError,"Invalid solver log"):
                step(log+fault,cooling=True)
