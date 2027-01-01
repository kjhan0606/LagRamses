"""Test the integer birth rule at and around the gas depletion boundary."""
import math
import unittest

from g451_birth_mass import donor_sample


def line(identity, capacity, n=1, step=4):
    # The test has volume 1/8 and event mass 1/16, so half the cell mass
    # in units of the event mass is numerically equal to the density.
    return f"RAR_STELLAR_BIRTH_V1 {step} 1 8 {identity} -1 .125 {n/16} {capacity} {capacity-n/2} 1 1 1 1"


def run(*records, factor=8):
    return donor_sample(records, start=4, end=8, quantum=.0625, birth_level=1,
                        last_level=1, coarse_factor=factor, mass_unit=16.)[1]


class DonorTest(unittest.TestCase):
    def test_mass_weighted_and_integer_limits(self):
        sample = run(line(1, 1), line(2, math.nextafter(8., 0.), 7), line(3, 8, 2))
        self.assertEqual((sample["particles"], sample["events"], sample["combined_particles"]), (3, 10, 2))
        self.assertEqual(sample["particles_below_comparison_floor"], 2)
        self.assertEqual(sample["fraction_of_birth_mass_below_floor"], .8)
        self.assertEqual(run(line(1, 1), factor=1)["fraction_of_birth_mass_below_floor"], 0.)

    def test_empty_and_output_boundary(self):
        self.assertIsNone(run(line(1, 2, step=3), line(2, 8, step=8))["fraction_of_birth_mass_below_floor"])

    def test_inconsistent_mass(self):
        for text in (line(1, 3, 4), line(2, 2, 1.5), line(1, 2).replace("1.5", "1.6"),
                     line(3, 2).replace(".125", ".25"), line(4, 2, step=9)):
            with self.subTest(text=text), self.assertRaises(ValueError):
                run(text)
        with self.assertRaisesRegex(ValueError, "repeated"):
            run(line(5, 2), line(5, 3))
