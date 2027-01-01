# G451 exterior field at redshift 48.98

Grammar job 1916664 reanalysed the gas-only QUMOND snapshot from run
1804835 at coarse step 621. The parent run and paired measurements
are identified by their checksums in `parents.sha256`. The job finished in
74 seconds, used 2.20 GiB at peak, and saved a table without snapshots.

We used the density peak in tracer-majority gas and the density
peak within the full registered selection. We deposited the parent
gas on its \(256^3\) mesh, subtracted the parent mean, and zeroed the
density contrast inside each cutout footprint. We solved for the
exterior Newtonian field on the periodic parent mesh. The interior
gas mass agreed between the parent restriction and the independent
cutout deposition to a relative tolerance of \(10^{-10}\).

For each peak we solved QUMOND on cutouts of width 46.32 and
92.65 proper kpc. The 46.32 proper kpc cutout had cells of width
0.362 and 0.181 proper kpc. The larger cutout used 0.362 proper
kpc cells. We applied the measured exterior vector at the peak
as a uniform term in the QUMOND source. We compared the two
QUMOND solves and the native force at 64 azimuths per ring from
1 to 8 proper kpc, after subtracting the acceleration at the centre.

The exterior vector had magnitude \(0.0070\) to \(0.0078\,a_0\).
Its largest departure from the centre value on any ring was
\(2.58\times10^{-14}\,\mathrm{m\,s^{-2}}\), or 3.02 percent of the
centre value. The magnitudes of the signed median radial
accelerations fell by 83.7 to 96.5 percent across the 24 matched
comparisons. The discrepancy with the outward native median
grew by 6.8 to 40.0 percent at the tracer-majority peak and
shrank by 3.6 to 8.1 percent at the peak in the full registered
selection. The native radial acceleration had an outward
magnitude between \(2.40\times10^{-14}\) and
\(2.10\times10^{-13}\,\mathrm{m\,s^{-2}}\).

The force response measures the uniform external term at fixed
gas density. The native field also contains the spatial gradients
of the exterior field and follows the boundary conditions of the
parent volume. The checkpoint predates star formation in G451.
