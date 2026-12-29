# Can a region traced with CDM supply the gas at z ≃ 9?

We selected the 56 highest peaks in mean gas density independently
in the two [parent catalogues](../peak_z9_peaks_1798823/). The QUMOND
list contains all 56 peaks. The ΛCDM list samples the top 56 of 7,649.
Equal counts impose different density thresholds. The lists identify
positions in the same 100 comoving Mpc/h realization. The peaks need
not represent bound haloes or independent galaxies.

## Gas supply

At each position we traced every ΛCDM particle in the final aperture
back to the undisplaced lattice at z = 99. We combined the initial
sites with the cells inside the aperture at the original comoving
coordinates. The aperture includes 33 or 257 cell centres within two
or four grid intervals, respectively. We used the same cells in both
cosmologies. For each model we divided the initial gas mass in the
union by the final aperture gas mass and capped the ratio at unity.
The result bounds the fraction of the final gas available from the
region even if all initial gas reaches the aperture.

| Peak selection | Proper radius at z ≃ 9 | Median upper bound for QUMOND | QUMOND below 90% | ΛCDM below 90% |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 116 kpc | 100% | 0/56 | 0/56 |
| ΛCDM | 232 kpc | 100% | 2/56 | 0/56 |
| QUMOND | 116 kpc | 7.25% | 54/56 | 0/56 |
| QUMOND | 232 kpc | 17.17% | 56/56 | 0/56 |

At the second QUMOND peak the smaller aperture encloses 41 CDM
particles in ΛCDM. Adding the initial sphere gives 50 distinct cells.
The initial QUMOND gas in the union can supply at most 1.59% of
the final gas. At rank four the corresponding counts are 29 and 55,
and the ceiling is 1.89%. A larger region can meet the mass condition
and still miss incoming gas. For example, a centred initial sphere
of radius nine already has enough mass to supply 90% at rank two.
The [tracer](../peak_radial_capture_1801222/summary.json) from a
sphere of radius twelve supplies only 70.54%.

These estimates apply to the uniform parent fields. A padded or
refined zoom changes the region, the initial fluctuations and possibly
the final gas distribution. Neither a ceiling of unity nor a particle
count establishes coverage of the gas origins. A tracer measurement
must guide the choice of a larger volume. The 90% benchmark describes
a design target. The data do not establish numerical convergence.

## Archived outputs

[selection.csv](selection.csv) gives every position and aperture.
The columns l and q refer to the gas in ΛCDM and QUMOND. Masses use
the mean gas mass of a parent cell in each model. The cdm columns use
only the initial lattice sites of ΛCDM particles. The union columns
add the original sphere. The expansion columns give the instantaneous
fractional rate of change of the rms proper radius in units of H.
The min_cells90 columns use the maximum initial cell mass to bound
the required cell count from below. The sphere_radius column gives
the smallest integer radius enclosing the union and enough initial
gas in both models to meet the 90% mass condition.

[traces.npz](traces.npz) stores the one-based particle IDs, the
corresponding zero-based initial xyz indices, and the unique union
cells. For example, q02_r2_ids, q02_r2_cells and q02_r2_union refer
to the second QUMOND peak at the smaller radius. Grammar 1894349
recovered all 9,033 IDs and both sets of positions in the earlier
[rank-two trace](../peak_idtrace_1799921/origins.csv) out to radius
twelve. The job took 44 seconds on one CPU. No snapshot was written.

## Wider tracer run

Grammar 1801210 timed out after 18 hours. The last recorded coarse
step was 1431 and the reference endpoint is step 1448. No checkpoint
was available. The new run starts from the original inputs at z = 99.
The [submitted script](../../tools/peak_origin9.sbatch) and the
[measurement](../../tools/peak_radial_capture.sbatch) match the Slurm
copies at revision 6e1c0ddf6aba3a49b0bc43a535ad7a6f48b4f990.

* Job 1894369 has 16 MPI ranks, 8 GiB per rank, and 36 hours.
  Slurm dependency after:1804836 gives Group 451 precedence.
  The two-step check 1801209 verified the radius-24 tag. The binary
  and effective namelist match the previous attempt. The uniform
  QUMOND parent uses gas, cooling, UV heating, stellar sources and
  metals. Sinks, AGN, dust and radiation transport are off for the
  parent. The galaxy zoom has a separate physics configuration.
* The input is /gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_q_ytSFpPkT/effective.nml.
  The output schedule has noutput=1, aout=0.1, tout=1e100 and
  foutput=fbackup=1000000000. One dump at z ≃ 9 should occupy
  3,629,329,768 bytes with no backup. The total allowance is 10 GiB.
  The filesystem had 38,738,323,308,544 bytes free before submission.
* Job 1894370 requires success of 1894369. One CPU with 4 GiB for
  ten minutes compares the radius-12 and radius-24 tracer fractions
  using common gas weights and each run's own gas weights. Both jobs
  were pending at submission. The radius-24 result remains unknown.
