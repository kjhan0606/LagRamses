# Resolution sensitivity of the paired density response

Grammar 1782616 read six completed pilot snapshots. We compared the same
comoving cube with 64³ L13 or 128³ L14 cells at step 8 and measured the
L13 pair again at step 160. The step size was 0.0425 in all four runs at
step 8. The L14 statistics reproduce [1782582](../peak_density_growth_1782582/).
The two QUMOND runs use the same input files through L13. The two Newtonian
baryon runs use those same baryonic inputs and the same executable.
The Newtonian control has no CDM. No LCDM snapshot enters this comparison.

Let D be the QUMOND minus Newtonian gas contrast in each block.
The table gives ||D13−D14|| / ||D14||, after subtracting either the
mean or an affine fit independently at each resolution.

| Comoving kpc/h | Centered | Detrended |
|---:|---:|---:|
|24.414|2.416%|66.20%|
|48.828|1.151%|38.41%|
|97.656|0.299%|10.83%|

At 24.414 kpc/h the corresponding initial gas discrepancies are 4.26e−7
and 1.64e−5 as fractions. The large gradient dominates the full signal.
Agreement of the centered rms growth ratios masks substantial differences
in the local response. Two levels do not establish a convergence order.

At a = 0.0116998777905789, step 160, the 24.414 kpc/h L13 centered rms
ratios to the initial field are 1.27570 for QUMOND and 1.16823 for Newtonian
baryons. After detrending they are 1.28612 and 1.17073. These are local
Eulerian changes over the whole interval from z = 99. They cannot establish
galaxy formation or a preference between theories. Grammar 1782632 waits
for 1777535 and 1778799 to test the step-160 spatial sensitivity.

Grammar 1782634 and 1782635 use revision c26a09f1 and halve the L13 step
to 0.02125. The step-16 snapshot should match the original step-8 epoch.
The effective namelists under /gpfs/kjhan/RAR_QUMOND/runs/peak_cut13_series_<id>/
were checked before release. Each uses nstepmax=17, foutput=16,
fbackup=1000000000, noutput=1, aout=1.1 and tout=1e100. Each writes one
4–6 GiB snapshot and no backup. The pair had 163 TiB free at launch.
