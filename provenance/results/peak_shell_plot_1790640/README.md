# Gas density response across two resolutions

Grammar 1790640 used 84b15e84 to draw the [figure](shells.pdf)
from [the 14 pilot snapshots analysed in 1790617](../peak_shell_resolution_1790617/).
The blue points give the ratio of the gas response at L13 to that at
L14. The orange points compare full and half time steps on L13 at
the early epoch. A value of one means the two estimates agree.

Each response subtracts the Newtonian baryon control from QUMOND.
The two resolutions share long wavelengths. L14 also samples shorter
wavelengths. The shifts include both effects. This figure tests
numerical sensitivity before stars form. It does not measure the RAR.

The earlier rendering in 1790632 used the same data. This version
separates the annotations. Run `sha256sum -c artifacts.sha256` here
to check the local copy.
