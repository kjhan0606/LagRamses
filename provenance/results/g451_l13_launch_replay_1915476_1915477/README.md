# G451 level-13 first-output launch replay

We matched the batch scripts stored by Grammar for jobs 1915476 and
1915477 to lagRamses revision
a63db537d01b8a34450e370d731aa6471057fd55. We replayed the launcher's
namelist preparation and reader-memory check in temporary directories
using the recorded pilot inputs and the size and metadata of the
earlier checkpoints. The replay stopped after checking the prepared inputs.

The [ΛCDM](l.preview.nml) and [QUMOND](q.preview.nml) namelists schedule
the same scale factor, \(a=0.011699877790578905\), or \(z\simeq84.47\).
Each asks for one checkpoint and zero backups. The coarse-step limit
is 1024, and both periodic output counters are \(10^9\). The replay
changed only the step limit, the output scale factor, and the option
to reach the scheduled output exactly.

| Model | Grammar job | MPI ranks | Memory requested | Estimated checkpoint |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 1915476 | 32 | 800 GiB | 85.54 GiB |
| QUMOND | 1915477 | 64 | 1536 GiB | 55.23 GiB |

The two dumps total 140.77 GiB. The submission checks require 289.54 GiB of free space for
the pair, including headroom. GPFS had 38.53 TiB free at the check.
The reader-memory estimator requires 799.45 GiB for ΛCDM and
1417.05 GiB for QUMOND, including its 25 per cent allowance. These
estimates describe the initial allocation requirements. Slurm records
peak memory during the integrations.

The [record](launch_replay.json) lists checksums for the spooled
script, the pilot binaries, and the derived namelists. It also
lists the expected live input paths. Both integrations were waiting for an allocation during the
replay. Once the writers start their run directories will contain the
actual effective inputs.
