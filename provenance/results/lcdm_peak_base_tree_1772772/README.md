# The apparent post-step CDM deficit was an inventory error

Grammar 1772772 finished in 6 min 57 s. The effective namelist is identical
to that of the failed L13 reader 1772687. The launch used build 1772767,
which replaced only diag_eint.o in the link from 1772756. At the AGN
boundary following the first merge, RAR_MERGED_AGN_INVENTORY=1 visits
all levelmin lists including MPI reception grids. Gas quadrature and the
particle mover are unchanged. This opt-in path is for the tested native
merged tree. Do not assume this layout for arbitrary restart states.

The original comparison is archived in ../base_log_1772785. Both runs have
byte-identical tree_summary.json. The corrected inventory recovered all
49,953,121 CDM particles at the second AGN boundary. Its mass fraction
0.843486669237299 agreed with the independent base-list sum
0.8434866692372992. There were zero duplicate visits and zero invalid
indices at that boundary. The replay validator required both to be zero.
The gas mass fraction was 0.156513330720707. The eight printed source
inventories agreed with the original gas values at the precision logged.
No star or sink formed. Both modular fingerprints agree with the gather.

The original checks on the FFT solve, multigrid convergence, IC masks,
rank counts, mass classes, gas chemistry, source order and output policy
passed. The initial mesh included 1,658,728 additional finest cells beyond
the raw mask. The final scale factor was 0.0101300766347413. No snapshot
or backup was written. These counts refer to the whole zoom volume.
This first step does not establish particle conservation over a long run,
a formed galaxy, or a counterpart at the same coordinates in QUMOND.

Run sha256sum -c artifacts.sha256 here. Full inputs and run.log are on
Grammar at /gpfs/kjhan/RAR_QUMOND/runs/lcdm_peak_base_tree_1772772.
