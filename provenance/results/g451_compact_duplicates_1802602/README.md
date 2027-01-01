# G451 compact mask test inputs on 1 January 2027

Grammar job 1802602 prepared a second refinement mask for G451. It also wrote separate copies of three gas fields at each of five levels for each gravity model. Jobs 1802604 and 1802605 finished the first step with these inputs. We compared all 30 files byte by byte with those from job 1801722 and checked their SHA-256 digests against the manifests. The [queues and batch scripts](queues.json) on Grammar and Syntax had no references to the three test jobs.

We replaced the duplicate files with relative symbolic links to the original fields. The [ledger](replaced.tsv) records the paths and 2,826,012,672 bytes freed after accounting for the links. **Keep the original fields from 1801722 together with the compact test inputs.** Both sets of paths now read the same files. The two masks and their tracers remain distinct. We checked the digests again through the compact paths and verified that both first-step runs resolve the original files.

The [post-cleanup check](verified.json) also confirmed the presence and sizes of five G451 checkpoints and checked that 209 initial condition files were present and nonempty. The [previous audit](../rar_storage_audit_20270101/) covered different files. The two records together account for 378.93 GiB of released space on GPFS. No simulation snapshot was removed in this step.
