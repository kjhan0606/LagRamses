# Gas density in the G451 QUMOND zoom at redshift 39

The gas in the original QUMOND zoom occupies 31,078,616 leaf cells
at level 12. No gas cell reaches a finer level. To determine how
close the gas comes to triggering refinement, we compared the gas
mass in each level-12 leaf with the threshold of eight initial gas
masses, or 36,777 solar masses. No leaf at level 12 meets the
threshold. The cooling prescription allows refinement at level 12
at the saved epoch.

## Density in the selected region

We selected gas with a tracer fraction above one half. The tracer
includes a buffer outside the original 2,015 comoving cells. We
therefore report the peak within the traced volume and in the
buffer separately. Both peaks occur at level 12. The percentages
compare the hydrogen number density with 0.09855 per cubic centimetre
for refinement from level 12 and 2.46376 per cubic centimetre for
the stellar density cut.

| Tagged gas | Peak density (cm⁻³) | Gas refinement threshold (%) | Stellar density threshold (%) |
| --- | ---: | ---: | ---: |
| Inside the 2,015 original cells | 0.012218 | 12.397 | 0.496 |
| Outside the original cells | 0.012237 | 12.417 | 0.497 |

Even the highest density in the whole box, 0.02596 per cubic
centimetre, falls below the stellar density cut. The
[earlier census](../g451_z39_birth_coverage_1918661/) found no
births. The density alone excludes star formation at the saved
epoch. Refinement can also depend on the advected initial level.
The census cannot identify the state during a prior refinement pass.

## Implications for later epochs

The [stellar prescription](../g451_refinement_1919291/) also
requires level 20 and enough gas to form a star without converting
more than half of a cell. For the level-12 initial conditions the
minimum gas mass per event corresponds to a hydrogen number density
of 41,335 per cubic centimetre in a hypothetical level-20 cell at
redshift 39. The conversion depends on the proper cell volume and
the initial mass resolution. A lower density threshold alone would
leave the mass and resolution requirements in place. We keep the
physics unchanged for the comparison with ΛCDM.

## Verification

The [Grammar record](accounting.psv) shows a 12-second run for
1919280. We removed the optional scheduling penalty on the pending
analysis and kept the existing job number, inputs, and resources.
[The companion analysis](schedule.txt) 1919308 waits for the ΛCDM
writer 1913267. No new simulation outputs were written.

The [reader](job.sbatch) checked the native checkpoint and reproduced
all fields in the previous census. The [new table](birth_coverage.json)
adds the gas thresholds and counts for each parent level. The
original input and parent manifests refer to the Grammar analysis
directory. Run the following checks from a repository checkout.

```bash
set -eo pipefail
sha256sum --strict -c bundle.sha256 artifacts.sha256
python3 -IsB verify.py | cmp - check.txt
```
