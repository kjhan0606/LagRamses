# G451 L13 continuation and stellar-frame rotation

Grammar registration 1915234 replaces pending registrar 1915060 and
pins commit `f19b892cde66dda6e4831ad9f973542bee54cb6c`. It waits for
controller 1914870 and uses the paired initial-condition stage
1914681. The jobs for the first QUMOND step, 1914869, the resolution
comparison, 1914872, and the first-step report, 1914873, keep their
original dependencies. At 05:43:48 KST on 1 January 2027, the ΛCDM
first step had completed and QUMOND was still waiting for allocation.
The scheduler then estimated a start at 08:09 KST. This was a queue
forecast. Both L13 checkpoints are needed for a measured evolution rate.

The restart interval ending at redshift 39 uses LLF with the minmod
velocity-slope limiter bounded by the sound speed in both models.
The earlier L12 QUMOND runs reproduced a negative internal energy
with HLLC after the redshift 49 checkpoint
([transport failure record](../g451_recovery_overlap_1910320/README.md)).
Both L13 executables contain the limiter marker. The run also checks
for the limiter in the hydro log. The interval through redshift 49
uses the original HLLC settings.

From redshift 39 onward the controller waits for the verified pair
analysis before it plans another evolution interval. The planned
epochs are 29, 24, 19, 14, 9, 7 and 4. It stops submitting pairs once
both models have streaming gas at two adjacent radii in their stellar
frames and the lower bound on the finest ΛCDM particle count within
the stellar-centred \(R_{200\mathrm{c}}\) reaches one million. The count
uses the enclosed-density radius bracket. These criteria select an
epoch for comparing the curves. A constraint on the RAR also requires
the force and resolution checks at that epoch.

Each new pair requires a forecast from the preceding runs that passes
the time, memory and storage checks. The plan writes one new native
checkpoint per model and no backups. Fourteen unit tests, the
existing L12 rotation-review fixture and a simulated Slurm sequence
passed. The sequence exercised the redshift 59 intermediate output,
the paired analysis before the next decision, and the stop when the
rotation criteria were met. It did not evolve the L13 initial conditions.
