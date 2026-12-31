# G451 L13 validation and checkpoint registration

Grammar job 1914271 waits for the two L13 first steps, 1914117 and
1914118. It uses two CPUs to verify each model's input and output
manifests in parallel. The controller checks both proposed resource
requests with Slurm before it registers either redshift-84.47
evolution job. It also checks the two scripts stored by Slurm.

Jobs 1914273 and 1914275 wait for the controller. The first job
registers the redshift-71.08 continuation when the new L13
checkpoints are available. The second job registers the
[resolution comparison](../g451_ic_resolution_1913906_1913926/).
The resolution comparison draws from the L13 checkpoints and
the common-input L12 calculations 1914121 and 1914122.

The [deployment record](deployment.jsonl) lists the preflights,
the verification of the held replacements and the subsequent
release. The [Slurm record](slurm.psv) lists the three replaced
pending jobs. The two L13 first-step jobs kept their original
IDs and input configurations.
