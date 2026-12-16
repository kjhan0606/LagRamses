# Twelve-step Group 434 LCDM hydrodynamic evolution

Grammar job 1762380 ran the Group 434 zoom from redshift 99 with cooling, stellar source terms, HLLC fluxes, and adaptive refinement to level 13. The integration completed all 12 coarse steps and ended at redshift 28.3914. The final mesh includes 875,288 level-13 leaves. No stars formed during this interval. The final gas and dark matter mass drifts relative to the first recorded synchronized inventory are \(6.4\times10^{-14}\) and \(4.83\times10^{-12}\), respectively.

The executable completed with exit status zero. The Slurm batch audit exited after comparing integer level keys in memory with string level keys read from the two-step JSON report. The same comparison passes after serializing the new report to JSON. The recorded thermal histories for both gate steps agree exactly. We repeated the full physics audit on the preserved log and verified the launcher inputs and the gate checksums.

The run produced no snapshots or backups. The original logs and launcher receipts are under /gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_hllc_1762380. summary.json records the coarse histories and audit.json.gz retains the complete thermal comparison.
