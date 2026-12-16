# Group 480 two-fluid trace at two initial epochs

Grammar 1762975 at 906efccc compares the [z = 49](../g480_reaudit_1762966/README.md) and [z = 99](../g480_reaudit_1762967/README.md) inputs. The [diagnostic](../../tools/g480_epoch.py) checks all four noise hashes and identical Lagrangian coordinates at 1,500,160 raw L11 sites. The [table](epoch.json) gives the spatial RMS of each component stack. The z99 over z49 gain is a least-squares multiplicative fit without centering. Relative residual is the difference after applying the gain divided by the earlier-start norm. Stream is gas velocity minus CDM velocity.

At each stencil half-width, differentiate CDM displacement in grid units along each axis by a centered difference. Report the determinant of identity plus that gradient and the Frobenius norm of its symmetric trace-free part. Check identical complete supports. The determinant is a sampled local diagnostic. It cannot exclude unresolved folding. The comparison describes different initial epochs and is not a test of evolution to a common time.

Every traced site has both stencils at both starts. All sampled determinants are positive. The RMS Frobenius norm of the shear falls from 0.17867 to 0.09125 at one cell and from 0.15765 to 0.08050 at two. The displacement gain is 0.51042 and the two shear gains are 0.51074 and 0.51060. The gas density contrast gain is 0.43557, with a remaining fractional RMS of 0.00943.

The gas and CDM velocity gains are 0.68528 and 0.70291, while their difference has gain 1.96154 and fractional residual 0.02179. A shared rescaling of the later fields would miss this behaviour. Use epoch-specific transfer functions. A cleaner raw density floor and reduced initial deformation favour the z = 99 start for reader validation. The matched sites are a buffered Lagrangian selection and do not establish final halo membership.

Verify with `sha256sum -c artifacts.sha256`.
