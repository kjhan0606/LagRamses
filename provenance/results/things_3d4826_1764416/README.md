# NGC 4826 baryonic acceleration matching with three-dimensional forces

Grammar 1764416 used the same PHANGS CO masks, stellar images, H I
maps, deprojections and 40, 72, and 104 arcsec apertures as the planar
screen. The azimuths and 0.05 dex tolerance were fixed before the force
calculation. No observed velocity measurements or channel cubes were
opened. The calculation [sums the vertical Fourier modes](../../tools/tctr3351.py)
of the same three-dimensional discrete periodic Poisson operator used
in the NGC 3351 validation. The stellar, atomic gas, and molecular gas
layers have physical exponential scale heights of 0.30, 0.15, and
0.10 kpc, respectively. The deposited maps conserve component masses.
The tested boxes use 512 cells at 4 arcsec, 768 at 4 arcsec, and 1024
at 2 arcsec. The photometric centre force is averaged over four cells
straddling the centre in the midplane.

At the nominal CO conversion the original-frame match holds for both
masks on all three grids and all eight geometries. After the centre
subtraction none of the 48 cases across the two masks has a feasible
stellar mass-to-light ratio between 0.5 and 0.7 in solar units. The
largest mismatch grows from 0.0884 dex at 4 arcsec spacing to
0.1332 dex at 2 arcsec for the broad CO mask. The corresponding
values for the strict mask are 0.0871 and 0.1398 dex. Enlarging the
box at fixed spacing changes each maximum by less than 0.00005 dex.
The pass or fail outcome repeats across grids. The magnitude of the
point-subtracted mismatch depends on cell size.

The common interval across both frames and all geometries is also
empty at half and twice the CO conversion and for no CO. A two-frame
screen therefore excludes NGC 4826 from the independent velocity test
for the specified centre definition. The calculation does not
calibrate the acceleration of the galaxy centre of mass. NGC 4826
remains in the imaging selection denominator.

Verify with `sha256sum -c artifacts.sha256`.
