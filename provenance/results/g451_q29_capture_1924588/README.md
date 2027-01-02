# A restart test with the G451 QUMOND zoom at redshift 29

Grammar accepted [job 1924588](job.txt) on 2 January 2027. It was
[waiting for priority](state.psv) at registration. The [script](../../tools/g451_q29_capture.sbatch)
matched the copy held by Slurm. The [18 tests](tests.txt) check the
analysis code. [Slurm](measured/accounting.psv) reports completion in 1,121 seconds.

The [comparison](measured/comparison.json) passed. Mode 255 wrote
step 960 and resumed through step 961. At the final comparison the
relative rms force difference was 1.92 × 10⁻¹³ at 3,055 points in the
zoom and 1.50 × 10⁻¹³ at 16,384 points across the box. The job
[removed](measured/removed.tsv) the temporary 10,991,422,568-byte file.
This short test establishes restart continuity before any black holes
form. It does not test a merger or advance the production run.

The [production snapshot](../g451_z29_q_1913546/) at step 959 has
no stars or black holes. This test checks the gas and field evolution
during a change in the treatment of black hole mergers. The
[small gas box](../g451_qdirect_capture_1924549/) tests actual mergers.
The production jobs and their dependencies are unchanged.

The [reference](original.nml) advances to step 961 in mode 127. The
[second calculation](promote.nml) changes to mode 255, writes step 960
near redshift 28.95 and stops. A [third calculation](resume.nml) must
read that checkpoint in mode 255 and advance to step 961. The
[comparison](../../tools/g451_q29_capture.py) checks refinement,
proper time, mass, energy, tracers and samples of the density and
gravitational field across the box and in the target region.

Only one [temporary output](policy.txt) is scheduled. After all checks
pass, the job removes its own step 960 HDF5 file and the link used to
restart it. It records the size and digest in removed.tsv. The original
step 959 checkpoint stays in place. The input manifests refer to the
run directory in [arguments.txt](arguments.txt). Check this record with
`sha256sum --strict -c bundle.sha256`.
