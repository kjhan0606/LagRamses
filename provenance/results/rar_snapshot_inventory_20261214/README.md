# RAR snapshot inventory on 14 December 2026

The run archive contains no late-time cosmological gas snapshot suitable for estimating the gas dispersion or noncircular motions of a nearby disc. The largest expansion factor among the 317 cosmological hydro snapshots is 0.10628916 (z about 8.41), in the level-8 growth test 1260319. All six level-11 cosmological hydro snapshots are Group 205 initialization or early evolution tests with expansion factors no larger than 0.02001. The three cosmological outputs at expansion factor one are the parent 1271100 and the Group 205 and 218 dark-matter zooms 1272151 and 1272880. Their stored namelists disable hydro. Isolated boxes can also have expansion factor one.

The [inventory](snapshots.csv) covers 869 numeric output directories under /gpfs/kjhan/RAR_QUMOND/runs, excluding copied source trees. Of these, 802 have a correspondingly numbered HDF5 data file. The remaining 67 are output_00000 directories without that file or a snapshot namelist. Of the cosmological gas snapshots, 199 enable particles and 118 disable them. The table records literal namelist flags, not effective physics. A question mark denotes an absent or unparsed entry. In particular the star column cannot establish star formation from other parameters. The scan reads metadata and checks file presence only. It does not check numerical payloads or cover other projects.

The [Group 434 density reader](../lcdm_g434_density_reader_1595548/README.md) used the earlier point-trace ICs at z=49. It did not evolve a disc. The [expanded-region audit](../lcdm_g434_enclosing_audit_1596320/README.md) verified nested coverage but found 34 nonpositive gas densities inside the finest refinement mask. Its count does not measure mass added on active leaves. The next matched initialization tests require the expanded-region detailed reader at z=49 and the phase-matched z=99 generation and reader. A late-time gas prior cannot be obtained from those tests. Until evolved gas is available, the radial velocities in the DDO 52 mock study are sensitivity parameters.

Reproduce the metadata scan with the [inventory script](../../tools/rar_snapshot_inventory.py) and a fresh output filename.

```sh
python3 -B provenance/tools/rar_snapshot_inventory.py /gpfs/kjhan/RAR_QUMOND/runs NEW_inventory.csv
```
