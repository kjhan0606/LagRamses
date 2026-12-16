# Static QUMOND test of opposing bends in NGC 4414

Grammar 1762368 at a570287d. This research made use of data from WSRT HALOGAS-DR1. No observed velocities enter. This exploratory object failed the [joint baryonic matching test](../hgzjoint_1762312/README.md). Keep that failure separate from the following symmetry diagnostic.

## Inputs and units

Use the [same footprints and vertical profiles](../hgz_1762299/README.md) at M/L 0.6, the 3.6 micron 25.5 isophote, intrinsic axis ratio 0.2 and TAN coordinates. Stellar and gas heights in arcsec are (8,4) and (4,2). For a length of D parsecs per arcsec a pixel's mass scales as D², cancelling D² in force. Work in angular lengths and acceleration units of 10⁻¹⁰ m/s². The integrated surface densities in solar masses per square parsec times angular area enter multiplied by G M☉ / pc² in these units. Divide by angular cell volume in the source. Check mass conservation and reject any out-of-box deposition.

The [calculation](../../tools/hgq.py) uses the [periodic reference operators](../../tools/analyze_qumond_spherical_reference.py) with a₀=1.2 in acceleration units. Solve for the Newtonian field, take the divergence of the simple-ν excess field to form the phantom source and solve Poisson again. This is a static uniform-grid calculation. It cannot establish lagRamses AMR accuracy. The reference subtracts the box mean source, with no specified external Newtonian field. There is no gas evolution, halo response or fitted rotation curve.

## Observable under test

On each of eleven directions take half the difference of inward accelerations on opposing sides. At each of three middle radii subtract the average of those differences 32 arcsec inside and outside. Any centred spherical halo has an identical radial term on both sides. A constant planar acceleration introduces a direction-dependent term constant in radius. Both cancel in this statistic, as tested synthetically. The QUMOND minus baryonic Newtonian result is therefore also the difference from the same baryons plus any centred spherical halo. It does not test a general ΛCDM galaxy or establish detectability in velocity space.

## Numerical comparisons

The [fields](forces.npz) store Newtonian then QUMOND accelerations indexed by radius, side and direction. The [cases](cases.csv) compare Newtonian forces to the isolated 0.5 arcsec reference. The [summary](summary.csv) gives RMS over eleven correlated rays. Fine is the signal on a 576³ grid with 2 arcsec cells in a 1152 arcsec box. Box compares 288³ and 576³ at fixed 4 arcsec spacing. Resolution compares the fine result to 288³ at fixed 1152 arcsec width. Same_sign counts directions retaining the same sign on all three grids. These differences are sensitivity estimates. They do not bound the continuum error, especially for a gas height of one fine cell.

The three-bend RMS difference is 0.01880 for H=8 and 0.02461 for H=4 at fine resolution. Both peak at 72 arcsec, with eleven stable signs. At 88 arcsec ten signs survive. Newtonian RMS discrepancies relative to isolated accelerations are 0.43 and 0.70 percent respectively, but the Newtonian bend discrepancies are 0.00617 and 0.01190 in acceleration units. These are appreciable compared with the differential signal. Compare model contrasts on identical meshes, and check sensitivity to stellar normalization.

Verify with `sha256sum -c artifacts.sha256`.
