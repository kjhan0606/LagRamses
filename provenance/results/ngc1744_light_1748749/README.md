# NGC 1744 stellar photometry

Grammar job 1748749 completed in 4 s with one CPU, a 2 GiB request and a five-minute limit. The pinned runner provenance/tools/ngc1744_stellar_photometry.sbatch used the revision in revision.txt. All four S4G files in ../ngc1744_public_inputs/photometry.sha256 passed verification. HI denotes a fixed centre candidate. No observed velocities entered the comparison.

The S4G P3 and HI centres differ by 11.95 arcsec. P3 gives smaller normalized point asymmetry in all seven 16 arcsec bins inside 112 arcsec. For example, the innermost bin gives 0.251 versus 0.318. HI gives smaller asymmetry from 112 to 160 arcsec, P3 from 160 to 192 arcsec and HI from 192 to 208 arcsec. Each ordering survives a uniform sky shift of up to 0.003299 MJy/sr in either direction. Common sampling drops below 50 per cent in the last two bins. The bins share sky uncertainties and do not constitute independent votes for a dynamical centre.

Area-restored flux exceeds the uncorrected P3 growth curve by 1.04, 2.32, 5.46 and 6.34 per cent at semimajor axes of 69.2, 130.9, 199.5 and 216 arcsec. At 216 arcsec the difference of 4.74 mJy exceeds the 4.03 mJy contribution from one large-scale sky rms. The sky term alone gives no significance estimate. Retain both centre maps and propagate sky and mask sensitivity before interpreting stellar forces. Photometry alone cannot select a gravity model.

The complete archive under /gpfs/kjhan/RAR_QUMOND/analysis/ngc1744_light_1748749 includes both NPZ maps and the input manifest. Run sha256sum -c artifacts.sha256 there. The repository retains the small tables and hashes.
