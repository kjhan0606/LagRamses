# What does the G451 gas tracer measure after stars return mass?

The [initial tracer](../g451_tracer_1891778/) covers the padded G451
region. Its support is larger than the 2,015 parent cells. The two
models can draw gas from different parts of that region. The comparison
therefore concerns galaxies selected in the same initial region.
It has yet to establish a common descendant across gravity models.

## Evidence from deposited masses

Two archived MPI tests record the sum of the gas increments deposited
by stars in code units. Each test used its own input, time interval and
level of refinement. The [reader](../../tools/peak_l_replay.py) checked
the increments on the receiving ranks against the sum of the stellar
deposits. The final entry of each vector is the mass of the gas tracer.

| Archive | Gas mass added | Mask field | Net tracer mass added |
| --- | ---: | ---: | ---: |
| [ΛCDM control](../peak_l_replay_1792267/summary.json) | 2.19700680398 × 10⁻⁴ | 18 | 0 |
| [QUMOND control](../peak_q_replay_1792270/summary.json) | 1.56803358707 × 10⁻⁷ | 19 | 0 |

The QUMOND level tag in field 18 also had zero net change. Both archived
summaries and their namelists passed the original checksum checks. The
totals cannot rule out cancellation among deposits. They give no
comparison of star formation efficiency between models.

In a cell with gas mass M and tagged fraction f, adding gas mass dM
with no tracer changes the fraction to f M/(M + dM). As an example,
a deposit of 10 per cent of the initial gas mass lowers a fraction
of 0.55 to 0.50. The [birth criterion](../../../patch/lagRamses/amr_parameters.jaehyun.f90)
requires a value strictly above 0.50. The same inequality enters
[stellar birth](../../../patch/lagRamses/star_formation.kjhan.f90) and
[black hole seeding](../../../patch/lagRamses/sink_particle.kjhan.f90).
The [catalogue](../../tools/g451_rar_epoch.py) tests the integrated
fraction in a cube of side 2 proper kpc. A change in one cell need
not change this aperture average appreciably. A change in its
average need not move the selected centre either.

After stellar feedback, gas with a low tracer fraction may include
recycled material. Interpreting the complementary fraction as fresh
inflow requires a separate measurement of the origin of the ejecta.
The [resolution match](../../tools/g451_ic_resolution.py) checks the
positions of stellar associations within each cosmology. Neither this
check nor a high tracer fraction alone identifies the same galaxy in
ΛCDM and QUMOND.

## What the new measurement can establish

[Grammar 1921827](binding.txt) was waiting for priority at submission.
The [analysis](../../tools/g451_return_mask.py) uses five sets of
[verified logs](metadata.txt) from three small tests. The comparison
keeps continuous and restarted trajectories separate because their
time intervals overlap.

* [ΛCDM 1919421](../g451_stellar_lcdm_1919421/) has 212 continuous
  and 175 restarted stellar updates.
* [QUMOND 1919398](../g451_stellar_evolution_1919398/) has 228 and
  180 updates. Both experiments use accelerated stellar sampling.
* [QUMOND 1792270](../peak_q_replay_1792270/) has 287 updates.
  In 29 records the log also gives the binary64 operands before and
  after deposition. The reader checks the receiver, arithmetic and
  summed gas gain. It measures individual changes in both scalar
  fractions and counts crossings of the mask threshold.

A crossing applies to one transaction before later gas dynamics.
It cannot establish that a star or a seed would have formed or that
a measured rotation curve has changed. The small boxes contain no
measurement of an actual G451 stellar disc. The [six tests](tests.txt)
use synthetic records. The [pinned script](../../tools/g451_return_mask.sbatch)
writes its compact results under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_return_mask_1921827`.
It leaves both zoom calculations and the treatment of stellar ejecta
unchanged.
