# Angular sampling of the five nearby SPARC candidates

This review concerns the selected six radii at 0.03 dex in the
[Grammar 1753798 shortlist](../sparc_matched_1753798/products/shortlist.csv).
Reference codes come from the Ref column of SPARC_Lelli2016c.mrt.
The spacing is the smallest of five successive radial gaps in arcseconds
along the projected major axis, including the gap between triplets.
A gap smaller than one beam width flags possible covariance. Larger
gaps alone cannot establish independence. No observed speed enters this check.

| Galaxy | SPARC sources | Minimum gap (arcsec) | Resolution or geometry evidence |
| --- | --- | ---: | --- |
| UGC 00731 | Sw09, Sw02 | 14.85 | 30 arcsec input to the HI rotation curve |
| UGC 07524 | Sw09, Sw02 | 14.80 | 30 arcsec input and asymmetric kinematics |
| KK98-251 | BC04 | 5.16 | Even the narrowest beam axis used for the curves is 10 arcsec |
| NGC 2903 | Be91, Be87 | 10.00 | Bar streaming affects the inner triplet |
| NGC 1003 | Sa96, Br92 | 13.93 | Outer warp requires a radial orientation profile |

[Swaters et al. (2009), section 3 and galaxy notes](https://www.aanda.org/articles/aa/pdf/2009/03/aa10516-08.pdf)
modelled the 30 arcsec data and describe a pronounced side dependence
in UGC 07524. [Begum and Chengalur (2004), figure 6](https://www.aanda.org/articles/aa/pdf/2004/35/aa1210.pdf)
combined KK98-251 curves from three resolutions. Its closest pair
straddles the triplets at 1.72 and 1.89 kpc, so treating the two
triplets as independent also needs justification.

The following two studies are external geometry checks. The original
SPARC beam and tracer at each of the six radii remain unverified for both.

* For NGC 2903 the inner 1.60 and 1.92 kpc points correspond to about
  50 and 60 arcsec at 6.6 Mpc. [Sellwood and Zánmar Sánchez (2010)](https://academic.oup.com/mnras/article/404/4/1733/1081138)
  report strong noncircular flows within roughly 60 arcsec in H-alpha.
  Test a barred velocity field before using this contrast.
* For NGC 1003 the selected radii span 22.8 to 28.6 kpc.
  [Marasco et al. (2019)](https://www.aanda.org/articles/aa/pdf/2019/11/aa36338-19.pdf)
  identify a nearly edge-on outer HI component on the eastern side.
  The overlap with individual selected rings remains uncertain. Check
  ring orientations on each side before adopting a common inclination.

Keep all five as exploratory targets. To assess alternative radii, repeat
the full pair selection with the angular constraint before ranking.
For inference, propagate beam convolution and ring extraction through
both predictions with a common noise model. These checks do not rank
QUMOND against a halo or establish an independent validation sample.
