# G451 redshift-four software regression

Both software test suites passed on 1 January 2027 with the pinned
revision in revision.txt. The suites used isolated synthetic HDF5
fixtures, archived G451 input headers, and recorded Slurm
accounting. The paired-controller suite mocked scheduler submissions.
No RAMSES integration or simulation snapshot was produced.

The [fixed-rank suite](rank-fixtures.json) checked both models at
all six fixed-rank endpoints, including redshift 4. It verified
continued stellar populations, fixed Hilbert ownership, the one
scheduled output, the absence of backups, and six rejected
invalid states. The [paired-controller suite](paired-controller-fixtures.json)
checked the redshift-7 rotation decision, the joint redshift-4
submissions and their analysis dependencies. It also checked the
validated 32-rank ΛCDM LLF checkpoint at redshift 39.

The original queued Grammar replay used a fixture count from before
the redshift-4 extension. We held that replay before execution.
The full software suites above exercise the corrected coverage
check and the same physical input contracts. The production
continuation still requires the validated redshift-39 ΛCDM output
and checks the measured resource budget at each later epoch.
