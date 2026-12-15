# Phase-matched 512³ dwarf parent initial conditions

Grammar 1754998 ran for 158 seconds using revision b3f53cd. The seven
one-fluid GRAFIC grids and white noise are retained under
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/dmo_parent_z49_n512_1754998`.
The [full checksums](artifacts.sha256) include these large files. The
archived subset contains the configuration and validation reports.

The 25 Mpc/h box at redshift 49 uses the original 256³ phases with new
small-scale modes. The total-density and mass-weighted total-velocity
transfers differ from the dense CAMB interpolation by at most 0.01192%
in amplitude. [Comparison and sizes](inputs.json)

After accounting for the cell-centre phase shift, the inherited noise
differs by less than 8 × 10⁻¹⁶ in relative L2 in all three bands.
The mean new-band noise power is 1.0000665. The largest relative L2
difference across the seven fields below N/8 is 3.76 × 10⁻⁹.
All three shared bands have errors below 8.26 × 10⁻⁷. The shared-mode
test excludes the coarse Nyquist planes. [Realized modes](realized_modes.json)

This initial volume addresses the [DDO 133 catalogue gap](../ddo133_parent_screen_1755010/README.md)
and the [DDO 52 and DDO 154 selection](../rar_zoom_mass_selection_20261203/README.md).
Neither evolved halo membership nor central force convergence follows
from matching the initial conditions.
