# Paper I author copy and Paper II thermal tables

Grammar job 1761371 completed on 16 December 2026 in 83 seconds using four cores and 2523396 KiB of peak batch memory. The three lines in revision.txt identify the runner, the Overleaf source for Paper I, and the archive revision on GitHub. The manuscript is a working draft for author review. No submission or coauthor approval is recorded.

## MNRAS

The [Paper I package](../rar_p1_review_1760959) contains the compact measurements and the reference figures. The current author copy adds the reproduction link and expands two abbreviated Git revisions in the data availability section. All material outside the section matches the earlier numerical copy. The source map in paper1_sources.tsv identifies 28 Git objects by revision, path, object ID and type.

The job verified the original package and copied the current paper1.tex into the unpacked source. Only the corresponding line of SHA256SUMS changed. For the same test unpack the earlier ZIP into a fresh directory, replace paper1.tex with the file here and copy review.sha256 to SHA256SUMS inside the new directory. Run `bash rebuild.sh trial` there on a compute node. The scripts compare the four figures and eight tables and reproduce the checks on the DDO 52 correlation bounds, both NGC 2403 spherical fits and the four NGC 7793 grids. All four PDF files matched the Overleaf figures byte for byte. The replay starts with stored measurements and model inputs. It does not remeasure the raw velocity cubes.

## ApJ

The job extracted the [gas comparison](../paired_interp_1761353) from Git and executed `bash rebuild.sh thermal`. The three numerical tables matched byte for byte. Only the saved states and analysis scripts are needed. The test does not repeat the hydrodynamic evolution.

Use `sha256sum --status -c archive.sha256` for the files in the present folder. The inputs and artifacts manifests describe the original cluster workspace. The complete portable archives retain separate checksums.
