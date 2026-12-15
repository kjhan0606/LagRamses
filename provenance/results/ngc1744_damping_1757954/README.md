# Stellar reconstruction and velocity damping in NGC 1744

Grammar 1757954 at 002df8bc runs the [same annulus experiment](../ngc1744_extended_1757797/README.md) on the fine 512³ gravity grid with 64 kpc period, gas mesh 2 arcsec by 128 angles. The [driver](../../tools/ngc1744_damping.py) checks the fine-grid configuration against the nominal sources. It requires the archived dynamical checks and all ring coefficients for case A with damping 0.5 to agree exactly through 180 Myr.

## Physical choices

The [stellar reconstructions](../ngc1744_centres_1751479/README.md) keep the H I centre fixed. A uses the photometric centre. B translates the stellar distribution. C rebuilds it around the gas centre with the original normalization. D also changes the normalization and halo assignment. The gas dispersion is 8 km/s. The damping rate is d times the local equilibrium angular speed, applied to the radial speed and the departure of the tangential speed from equilibrium. We sample d = 0, 0.5 and 1 as sensitivity cases. Zero removes the explicit drag while numerical diffusion remains. Neither the field nor its stellar source evolves.

Pair each stellar case and damping value across the two laws. Choose the pattern speed and elapsed forcing time separately for each law by the six-ring H I density quadrupole. Each choice ranges over 54 possibilities. The full set uses 72 gas histories from 4 stellar cases, 3 damping rates, 3 pattern speeds and 2 force laws. The 18 epochs per history are correlated. Repeat with each ring omitted from both the density selection and the smooth C1 trend fit. All velocity coefficients use the simulated tracer as the beam weight. Observed velocities remain withheld.

The lower gaps in the table of selections enumerate all pairs within 10 or 25 percent of each law's best density RMS at the given stellar case and damping. These are sensitivity tolerances. They carry no likelihood calibration.

## Results

| Stellar case | Third gap at d=0 | d=0.5 | d=1 | Omitted third range | Minimum within 25% |
|---|---:|---:|---:|---:|---:|
| A | 1.193 | 1.040 | 0.911 | 0.914–1.086 | 0.629 |
| B | 1.357 | 1.386 | 1.223 | 1.233–1.423 | 1.040 |
| C | 1.226 | 1.070 | 0.938 | 0.888–1.218 | 0.708 |
| D | 1.226 | 1.070 | 0.938 | 0.888–1.218 | 0.708 |

Units are km/s. All 12 settings select a pattern speed of 10 km/s/kpc. QUMOND selects 50 or 60 Myr and NFW selects 100 or 110 Myr. Translation changes the predicted gap substantially. The final normalization adjustment from C to D changes each selected gap by less than 0.0001 km/s. QUMOND has smaller density error on the six fitting rings in all cases. Omitting each ring in turn favors NFW in C and D at damping 0 and 0.5. The same data enter multiple settings and gravitational source maps. Counts of preferred models do not measure statistical significance.

[Selections](products/selected.csv) · [Omissions](products/folds.csv) · [Individual rings](products/rings.csv) · [Conservation](products/checks.csv)
