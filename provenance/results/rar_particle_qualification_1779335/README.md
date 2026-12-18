# Particle-count qualification test

Grammar job 1779335 completed with exit code 0 using revision
c7b73e42096efd540846a197e659e41a1fa1ceb8. The test created small
synthetic HDF5 particle catalogues and lowered the numerical threshold
to three particles. It checked that an aperture containing enough
unclassified stars and CDM particles has a true raw-count indicator but
an unknown high-resolution qualification. A smaller physical count
fails the threshold. A whole-box count cannot qualify a galaxy. The
QUMOND test excludes zero-mass placeholders and sink-cloud records,
and rejects positive-mass CDM in the baryon-only model.

Before the fix the raw aperture count could produce a positive
`aperture_meets_particle_target` value even when no particle origin or
refinement class was supplied. The code now leaves a positive
qualification unknown until an independent resolution audit is
available. The [prior examples](../rar_stellar_particle_aperture_20261202/)
have no positive aperture pass. No evolved galaxy was analysed in this
test, and the test does not establish particle resolution or force
convergence in a real galaxy.
