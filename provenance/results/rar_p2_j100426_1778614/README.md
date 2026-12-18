# Conditional acceleration profiles for WALLABY J100426−282638

Grammar 1778614 completed the missing five-ring prediction in the
[imaging inventory](../rar_p2_ring_inventory_1778409/). Runs 1778590
and 1778599 stopped before the force calculation on a launcher path
and an input path respectively. The successful run uses the Hydra TR2
map centroid and redshift, the additional optical annuli and the
nominal H I profile. All seven H I fits support a radius of at least
160.52 arcsec. Six optical annuli enter the mass estimate and five
complete annuli fit inside the conservative H I radius.

The [IRSA response](../rar_p2_j100426_foreground/dust.xml) at the H I
position gives SFD98 E(B−V) = 0.0963 mag and local scatter 0.0067 mag.
We apply the same foreground correction and stellar templates as in
[the first batch](../rar_p2_wallaby_sps_1769118/). We solve the
[three-dimensional field equations](../rar_p2_wallaby_force_1769157/)
for two stellar prescriptions and four numerical and structural setups.
The table gives inward accelerations in units of 10⁻¹¹ m/s² for the
512³ grid spanning 32 beam widths. N denotes Newtonian baryons and Q
denotes QUMOND. Both assume the nominal H I profile times 1.36.

| Radius (arcsec) | N, constant SFR | Q, constant SFR | N, formed mass | Q, formed mass |
|---:|---:|---:|---:|---:|
| 15.05 | 0.862 | 2.288 | 0.595 | 1.816 |
| 45.15 | 1.250 | 3.574 | 0.827 | 2.739 |
| 75.25 | 0.953 | 3.257 | 0.661 | 2.615 |
| 105.36 | 0.938 | 3.572 | 0.720 | 3.097 |
| 135.46 | 0.888 | 3.728 | 0.693 | 3.286 |

All 40 QUMOND entries are inward. The acceleration minimum at 75.25
arcsec persists across the four setups for both prescriptions. The
product of radius and acceleration rises between the second and third
rings, so the circular speed rises there too. These angular predictions
do not determine an absolute speed without a distance.

Flag 4 remains unresolved. Check partial flagging, counterpart identity,
environment and the stability of the source profiles before assigning
any confirmatory role. No velocity maps or observed rotation curves
entered this calculation. A comparison to baryons alone cannot establish
discrimination against a halo or a cosmological LCDM prediction.
