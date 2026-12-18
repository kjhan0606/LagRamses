# Initial compression depends on aperture size

Grammar 1774990 used the z = 99 parent and all positions in 1774962.
Apertures follow the local mass-weighted gas velocity in each model.
The Gaussian calculation reproduces the moving rates in 1774936.
We then include every cell whose centre lies within each sphere, using
periodic boundaries and the same centred divergence. Radii are comoving.
P and M denote positive and negative rates, in Q then LCDM order.

| Radius (Mpc/h) | Q peaks with opposite signs | Q peaks preserving both Gaussian signs |
| --- | ---: | ---: |
| 0.78125 | 23 | 54 |
| 1.56250 | 24 | 49 |
| 2.34375 | 23 | 42 |
| 3.12500 | 22 | 39 |

Only 37 of 54 Q peaks preserve both signs across all four radii.
The other samples give 11664 of 13610 LCDM peaks and 5736 of 8192
uniform positions. Nearly constant aggregate counts mask individual
changes. Among the six pilots, l_MP, l_PP and q_PM preserve their signs.
The LCDM rate at q_MM changes sign at radius four cells only. At q_MP
and q_PP it changes at six and eight cells. Keep all six centres and
report scale sensitivity alongside subsequent evolution. The initial
Q fields use baryon-only GR transfers. These rates precede gravity
evolution. Varying the aperture does not test force convergence.

The cell mass estimate uses the common mean baryon density and the
100 Mpc/h box. At L13, L14 and L15 it is about 36950, 4619 and 577
solar masses respectively. These figures assume uniform subdivision
of the initial volume. They do not count particles in a final galaxy
or demonstrate that the intended million-particle criterion is met.

Run `sha256sum -c artifacts.sha256` here. In values.npz the keys name
the sample, model and radius in cells. Column zero gives gas mass
in solar masses for spheres, or mean contrast for the Gaussian (key
suffix 0). Column one gives the moving rate per Myr. Array order follows
sites.npz from 1773452. The full input manifest applies in
/gpfs/kjhan/RAR_QUMOND/analysis/peak_zoom_apertures_1774990.
