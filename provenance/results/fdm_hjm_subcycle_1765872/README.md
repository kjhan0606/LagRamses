# First native two-step HJM–wave subcycle

Grammar 1765872 used the isolated build of revision `bc9f2aa1` on a
fixed L6 HJM and L7 CN-wave patch. It finished four coarse steps
with two fine steps per parent step. The [dispatch and flux
records](dispatch.txt) and [reanalysis](reaudit.json) establish
that the accepted gas and FDM intervals agreed, the parent
used the sum of both child intervals, and the requested and
applied parent credits matched the deferred register.

The stricter end-to-end flux gate rejected the first two coarse
steps. The signed fine-plus-parent mass residuals were
(-2.24604\times10^{-12}) and (-1.18060\times10^{-12}) in code
mass units. They were (5.37\times10^{-5}) and (1.85\times10^{-5})
of unsigned transport, above the (10^{-6}) criterion despite
lying within the corresponding recomputed CN residual bounds.
The next two steps reached relative closure below (7\times10^{-10}).
The run completed at the executable level but failed the original
flux verifier.

Job 1765897 repeats the same fixture with `fdm_cn_tol=1e-13`
rather than `1e-10`, using the same binary and the original
(10^{-6}) acceptance criterion. The difference between the
two runs isolates the effect of the CN solve tolerance.
