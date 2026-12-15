# Paper I archive verification

The 10-page MNRAS draft uses Overleaf revision `63c61ffc5654dee5644b64cc10c24169f1688e3a`. The source package reproduced the complete typeset text and bibliography in a clean directory. The data package is a Git archive of `dc3a4c1bfb7209b3090e2f3495b7319dd0e100d2:provenance/results/rar_marginal_1759449`.

Grammar job 1759520 extracted only the distributed evidence ZIP and ran the tests and two analysis programs in a clean directory. The numerical report, all ring contrasts, the 68 DDO 52 comparisons, the shape polygon and the Figure 2 PDF matched the archived files byte for byte. The job used one CPU for 9 seconds and completed with exit code zero. The measurements cover Table 3 and Figure 2 of Paper I. The comparison of DDO 52 shape is retrospective.

Use `release.sha256` in the release directory. The original job hashes refer to the Grammar execution directory. The evidence directory [contains the analysis scripts and archived data](../rar_marginal_1759449/README.md).
