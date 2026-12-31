# G451 ΛCDM recovery and paired continuation

The [redshift 39 validation](../g451_z39_validation_1910324/)
records the accepted QUMOND snapshot and the ΛCDM internal-energy
diagnostic. The matched comparison uses the ΛCDM repeat 1912925
from the accepted \(z=48.98211\) checkpoint, with the same
LLF flux and velocity limiter used by QUMOND.

The matched gas and rotation analyses are 1912933 and 1912934.
Job 1913100 checks the stellar and gas mass records for both
models. Controller 1913101 requires the mass and kinematic
analyses and Grammar preflight 1912994 before preparing redshift 29.
It uses the verified replacement writer and carries the selected
transport settings into the restarted inputs. The [dependencies](dependencies.txt)
record the registered jobs.

Grammar 1912949 verified the fixed-domain restarts and preservation
of stellar and sink records with the same pair of transport settings.
The small local dispatch test at the submitted revision
`77dfb831fe80e191d3f6f4dc479265a9bff5f79f` exercised the replacement
job bindings with fixture headers and mock scheduler calls. The
production continuation remains tied to the Grammar preflight.
