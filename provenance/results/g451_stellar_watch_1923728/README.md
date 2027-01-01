# G451 stellar rotation checks at the first matched output

Grammar job 1923728 reread the original snapshots at z = 48.9821. It took 155 s on two CPUs.
Both snapshots have zero stellar births, zero active stars and zero sinks. The Lambda CDM volume
contains 51,043,042 dark matter particles, of which 32,763,848 have the finest mass. The
baryon-only QUMOND snapshot contains gas cells and no particles. Counts for the entire volume
cannot establish that a single galaxy meets the particle requirement.

The tagged gas peaks have six sampled radii from 0.25 to 8 proper kpc. After including the
Hubble flow in the radial velocities, neither peak has two adjacent resolved rings dominated
by rotation. This test concerns gas near the selected peaks. It cannot exclude rotation
elsewhere in the volume. No stellar spin axis exists in either snapshot. The stellar analysis
therefore reports no rotation curve, no common radial interval and no RAR measurement. Its
nine requested radii run from 0.25 to 20.87 proper kpc. No stellar rings were populated.
The previous six-radius analysis in g451_rar_epoch_1910200 gives the same null result.

## How the analysis follows the original zooms

Job 1923742 waits for the successful completion of the original z = 39 comparison
(job 1923299, writers 1913267 and 1910324). It verifies both snapshots and measures motion
around the tagged gas peaks. When either model contains stars, it also runs the stellar
rotation, force and resolution checks. Only the replay forces those checks on a starless
pair. A candidate requires consecutive radii in both models, a stable stellar axis in each
and a lower bound of one million fine dark matter particles for the selected Lambda CDM
system. The force analysis flags radii that enclose coarse dark matter. The status of a
projected measurement is reported separately. A candidate requires further scientific review.

Each analysis may register one successor after the original controller has issued a verified
reservation for the next pair. The analysis follows the original stopping decision, including
an early request for review. It cannot launch or modify hydrodynamic runs. No new snapshots
or backups were written. The synthetic test exercises all eleven transitions with a callback
that returns dummy job IDs. It tests only the handoff and gives no evidence for later epochs.

## Records

- `audit.json` identifies both inputs and lists the particle counts and gas measurements.
  `summary.json` reports the outcome. `pair.json`, `epoch_contrasts.json`,
  `projected_rotation.json` and `resolution.json` record the independent analysis products.
- `live.txt` and `accounting.psv` record the registration and the queue at that time.
  Job 1923742 was pending when these files were collected.
- Run `python -IsB dispatch_trial.py /path/to/LagRamses` to reproduce `route.json`
  using the two recorded commits and a Python installation with the analysis dependencies.
- Run `sha256sum --strict -c bundle.sha256` here to check the archived files.
  The original manifests in `grammar/` refer to the analysis directories on GPFS.
  The archive includes no raw simulation files.
