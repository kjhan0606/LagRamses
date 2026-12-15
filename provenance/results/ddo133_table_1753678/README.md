# Independent numerical check of the DDO 133 precision table

Grammar job 1753678 repeated the natural beam calculation at 62.5 pc
using a direct bounded fit including the intercept and slope.
The [original fit](../ddo133_covariance_1753663/README.md) used
projection and enumeration of the faces of the allowed box.
Both fits used the same synthetic curves and response matrices.
The check tests numerical optimization and does not validate the
assumed covariance against data.

[All ten entries](products/verified.csv) reproduce the same closest
source and halo among 432 matched pairs per entry. The largest
absolute change in the threshold was below 2.4e-15 km/s.
