# G451 resolution check before ending the early zoom sequence

At redshifts 19 and 14 the continuation uses the RAR and resolution reports from the same pair of snapshots. Two adjacent resolved rings must show consistent stellar-frame gas rotation within each model. The lower bound on the number of finest ΛCDM particles within \(R_{200\mathrm c}\) at the selected stellar centre must reach one million. The QUMOND report supplies the stellar and gas apertures at its selected centre. The paired candidate then goes to direct rotation and RAR review.

The continuation checks the archive revision, snapshot identities, stellar centres and recorded overdensity count. The next integration remains eligible when the diagnostics fail to establish the criterion. A failed diagnostic ends its own dependency through the Slurm afterany condition. The parent snapshots and their paired census must pass their checks before continuation.

Grammar job 1911946 used source revision 8c8f13c8b941e4e0ab8a26fcb766d1d9898b18ac to test the graph and the analysis decisions. An example with \(9\times10^5\) to \(1.1\times10^6\) finest particles continued the integration. An example with a lower bound of \(10^6\) and two eligible rings reached the comparison decision. The test exercised an absent diagnostic and rejected reports from a different snapshot pair. The runs in the dispatch test are fixtures. The recorded command graph and inputs are in /gpfs/kjhan/RAR_QUMOND/analysis/g451_forward_1911946.

Grammar job 1911969 carries the verified review code. It waits for
\(z=39\) mass and kinematics jobs 1910331 and 1910332. The two
integrations are 1804895 and 1910324. Job 1911969 succeeds the pending
controller 1911704.
