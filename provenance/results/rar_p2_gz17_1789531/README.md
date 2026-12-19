# Optical images at 17 high-resolution WALLABY positions

Grammar job 1789531 obtained 34 SkyMapper DR4 FITS images and 34 paired
masks. The job chose the main-survey exposure of at least 90 s with
the smallest positive reported FWHM in each of g and z. The initial
[coverage query](../rar_p2_sky17_1789506/) requested a six-arcminute
field. When the largest supported gas diameter plus eight beam widths
exceeded that size, the image request used nine arcminutes. The service
can return a truncated field. Each mask has the same pixel dimensions as
its image, with agreement of the celestial coordinates within 0.05 arcsec
at three positions. Blank borders are missing data.

The 61,784,640 downloaded bytes remain under
/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_gz17_1789531/images.
The input and full artifact manifests passed there. The compact record
has its own archived.sha256. The [SkyMapper archive](https://skymapper.anu.edu.au/how-to-access/)
supplies reduced optical images and masks. We have not used the approximate
zeropoints to infer stellar masses.
