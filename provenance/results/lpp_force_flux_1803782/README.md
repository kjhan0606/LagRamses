# Controlled gas accumulation at the site selected in the ΛCDM parent

Grammar 1803782 repeats the [QUMOND-selected site measurement](../zoom_force_flux_1803757/) at a distinct location in the same 100 comoving Mpc/h box. The [registered centre](../peak_reference_zoom_1781057/) is at parent cell (210,232,191), versus (244,168,81) for the preceding measurement. Both sites were chosen for initial inflow. They share one underlying parent realization and are not a random galaxy sample. Each aperture consists of the same stencil of 33 fixed comoving cells with centres within 0.78125 comoving Mpc/h. Each model uses the same baryon fields as its matched control, at the same expansion factor. The paired executables are identical within a site. At the second epoch the QUMOND integrations were restarted and the Newtonian integrations were continuous.

| Redshift | Site | Mean Newtonian gain | Mean QUMOND gain | Difference | Ratio of gains |
| --- | --- | ---: | ---: | ---: | ---: |
| 98.246 | QUMOND-selected | 3.877e-6 | 4.146e-6 | 2.691e-7 | 1.069 |
| 98.246 | ΛCDM-selected | 5.477e-6 | 5.717e-6 | 2.392e-7 | 1.044 |
| 84.471 | QUMOND-selected | 8.707e-5 | 2.123e-4 | 1.252e-4 | 2.438 |
| 84.471 | ΛCDM-selected | 1.228e-4 | 2.330e-4 | 1.102e-4 | 1.897 |

Each gain is the change since redshift 99 in density divided by the cosmic mean, with the normalization applied separately at each epoch. All 33 cells at each site gained more gas under QUMOND than under Newtonian baryon-only gravity at both epochs. At redshift 84.471 the second site has the larger total QUMOND gain, but its Newtonian gain is also larger. This is why the ratio of gains is smaller there. Holding the initial mass flux fixed predicts a mean gain of 1.178e-4 at the second site, compared with 8.337e-5 at the first site. These tests establish the sign in two selected apertures. They do not establish a universal enhancement, a bound galaxy or an observable rotation curve.

The postprocessor read four existing snapshots, checking their full digests and epochs. No simulation was rerun or snapshot created. The local output manifest checks the small results and the archived input manifests name the original files on Grammar.
