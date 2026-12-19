# Spatial refinement at step 160

Grammar 1789260 completed at 9dd320ee. Job 1782865 had stopped during
input validation because the QUMOND restart links the step-8 parent rather
than listing its ICs again. The rerun checked the parent checkpoint,
manifests and common IC hashes before comparing fields. The original
manifests refer to the run directory and the Python files at that revision.

At a = 0.01169988 we mass-average the L14 fields onto L13 and remove
a local bulk velocity and linear trend from each field. For block widths
4, 8, 16, 32 and 64 coarse cells the residual velocity–acceleration
dot product increases by at most 0.081% for QUMOND and 0.031% for
Newtonian baryons. At width 64 their ratio changes from 23.18475
to 23.19774. This is a gas diagnostic at fixed spatial smoothing.
It excludes subcell covariance and does not establish galaxy-scale
convergence or compare to a CDM halo.

The calibrated run 1782728 lost grammar075 at step 159 and failed
on requeue when the runner refused to overwrite its working directory.
Job 1789254 starts from the verified step-8 checkpoint with identical
inputs. Job 1782492 now depends on 1789254. Job 1789261 replaces
pending analyses 1782805 and 1782816 and computes both bulk-subtracted
and gradient-subtracted statistics after 1782492.
