# Two CPU builds with the same prescription for metal-free stars

Grammar 1791622 (18 fields, ΛCDM) and 1791623 (19 fields, QUMOND)
use f80d9e18. The two isolated builds enable Population III, channel
enrichment, HDF5, FFTW and wide Morton keys. The QUMOND build also
enables the eight-stage Chebyshev option. Neither uses CUDA, radiation
transport or live dust. The stellar runtime consumes the private table
from 1772756. The build verifies its digest before compilation and
records the copy in the input manifest. No table or object is distributed.

Each build passed the key checks and fixed-epoch force tests with and
without Fourier preconditioning. These tests cover compilation and the
numerical force interface. They cannot demonstrate stellar feedback in
a galaxy or show that a checkpoint from a different configuration can
be restarted. The [two archived model records](../peak_qpp_identity_1791627/)
explain the choice of stellar sources for the ΛCDM restart.

The numbered manifests refer to the corresponding build directories
on Grammar. Use `sha256sum --strict -c artifacts.sha256` for the local
excerpts.
