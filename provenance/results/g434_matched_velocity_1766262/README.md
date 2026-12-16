# Group 434 gas velocity modes at the matched z=94.52 epoch

Grammar job 1766262 completed in 1 minute 51 seconds with exit 0.
The input snapshots are the same two checkpoints used by the successful
density and thermal comparison 1765213. Conservative projection adds
gas mass and momentum to a common periodic 256³ parent mesh before
forming the peculiar velocity in km/s. We compare the Fourier velocity
parallel to the wavevector and measure the transverse power fraction.
Each initial spectrum comes from the corresponding level-8 GRAFIC gas
velocity, with no reconstruction from the finest initial hierarchy.
All input and output hashes passed. The analysis produced no snapshots.

For the lowest mode band, 1 ≤ kL/(2π) < 2, the longitudinal power
increases by a factor of 1.04778 in ΛCDM and 11.1015 in QUMOND relative
to each model's parent initial velocity. The QUMOND/ΛCDM power ratio
increases from 3.10338e-5 to 3.28814e-4. The signed intermodel
correlation is 0.8440 initially and 0.8433 at the common endpoint.
The differences describe the two prescribed early histories and
include the distinct initial transfers and background expansion.
The QUMOND velocity remains smaller in absolute power despite the
larger growth factor.

In the next band the initial QUMOND/ΛCDM ratio is only 3.66e-10.
The large relative growth there divides by a nearly vanishing
initial power. The endpoint QUMOND/ΛCDM ratio is still 2.43e-6.
The registered tests check Fourier axis conventions and closure of
the parallel and transverse power. The first attempts exposed an FFT
precision mismatch and an overly strict comparison to the nominal
box size. The successful revision uses double-precision FFT input
and validates the actual box against the recorded IC geometry.
The same diagnostic is queued after the three later matched analyses.
