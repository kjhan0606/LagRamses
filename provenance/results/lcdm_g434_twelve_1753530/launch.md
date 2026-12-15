# Group 434 twelve-step thermal and remapping test

Grammar Slurm 1753530 requested eight MPI ranks on one node with 256 GiB for up to eight hours. The queue reported Priority after submission. The runner is [lcdm_g434_twelve.sbatch](../../tools/lcdm_g434_twelve.sbatch) at 9ca27de368aa28e195bbf0e9b3b37b29804c5b37. This record documents submission only.

The new directory is /gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_twelve_from_1752802. The staged zoom/effective.nml is archived here. From [1752802](../lcdm_g434_stellar_start_1752802/README.md) we copied the executable and ssp directory, plus zoom/ic8 through zoom/ic12 preserving links, selected_inputs.sha256 and reference.json. The sole namelist change is nstepmax from 3 to 12. No restart was available. The job starts at z = 99. The solver digest is f9860ac22654e02362d6576e3b26dbb7c20fe635bf2ec5736d6fb91870432652 from build 1752438, source 56bc54a36985661b729756277967e01d8d52e9b9. The runner checks the manifest, IC targets and checksums before MPI starts.

The measured free space was about 175 TiB. There are zero planned dumps or backups. The sole aout is 1.1 outside this test, tout is 1e100, and foutput and fbackup are both one billion. Input staging copied about 2 GiB of scalar fields. No AGN, dust or radiation transport is active. The inherited stellar prescription has no Jeans floor. This configuration is for a pre-collapse test only.

Check the nremap=10 load redistribution in the log, the conserved inventories and the first 48 thermal calls against 1752802. An L13 activation or a first stellar birth requires a new analysis of the time hierarchy or mass transfer. Retain the raw log in either case. A zero exit of the MPI executable alone does not certify the physics.
