#!/bin/bash
set -euo pipefail
umask 077
echo "$SLURM_JOB_ID" >jobid
sha256sum --strict --status -c inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
/home/kjhan/miniconda3/bin/python -sB check.py run --ranks 32 --expected-cdm 51043042 >tree.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch jobid revision.txt inputs.sha256 tree.json >artifacts.sha256
echo G451_TREE_VERIFIED >COMPLETE
