# Group 434 phase diagnostic build on Grammar

Slurm 1751202 ended FAILED (2:0) after 171 seconds. The EXIT handler
contained a malformed conditional (see exit.err), corrected in a209d9c
for subsequent builds. COMPLETE refers only to the build payload.

Before submitting the L13 initialization check 1751229, we verified both
manifests in /gpfs/kjhan/RAR_QUMOND/builds/g434_birth_1751202, the archived
runner and the phase patch. PAYLOAD.sha256 has SHA-256
21f9ff1eccd5945d493c8c8ad7119cc35d601afb20aae02fb6fc56b6c9eee753.
The startup script checks this digest, both manifests and build parity
before invoking lagRamses. Full source and binary stay on GPFS.
