# Joint stellar and H I coverage in THINGS

Grammar 1764163 at 55896e8b reads the ten [THINGS candidates](../things_hi_1764139/README.md) and the registered [IRSA backgrounds](../things_sky/README.md). The [manifest](manifest.csv) records HTTPS URLs and SHA-256 digests of all 20 S4G products in /home/kjhan/BackUP/rar/data/things/s4g_20261216. No observed velocities enter. The [calculation](../../tools/things_light.py) keeps the SIP distortion on the stellar image. Require matching mask dimensions and zero mask values on finite light pixels. For every opposing sky pair, take the lowest coverage over three annuli, both sides, both H I weightings and eight deprojections. The [pairs](pairs.csv) also require both 104 arcsec stellar medians to exceed the catalogue sky level by more than the quoted large-scale sky noise in every geometry. This is a sensitivity cut.

The [summary](summary.csv) gives the number of retained placements out of 36, and the largest minimum circular projection factor among the survivors. The phases and wedge widths overlap. The old_change_in_esky column compares the former 145–185 arcsec control annulus with the S4G sky, in units of large-scale sky noise. Positive values can reflect extended light. These are not statistical significances.

Nine galaxies retain 14–36 placements at 75 percent coverage. M81 DwB has none even at 50 percent after applying the outer light criterion. For the nine remaining objects, the dwarf background annulus exceeds the catalogue level by 4.05 to 142.21 times the large-scale sky noise, so avoid using that annulus to subtract the sky in these systems. High coverage does not ensure a useful projection. For example, the largest minimum projection for NGC 628 is only 0.279.

Verify with `sha256sum -c artifacts.sha256`.
