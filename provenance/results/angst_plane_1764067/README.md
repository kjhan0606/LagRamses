# Midplane vectors on the 384³ grid

Grammar 1764067 completed in 6 min 44 s at 4 arcsec spacing. The field table and ray archive have the same SHA-256 hashes as the [earlier fine integration](../angst_orient_1764028/artifacts.sha256).

The [driver](../../tools/angst_plane.py) at 2756f31e stores the two horizontal force components of the Newtonian baryon field and the QUMOND solution after averaging the two cell layers adjacent to the midplane. Arrays in planes.npz have axis order (field, component, major axis, deprojected minor axis). Each axis runs from −320 to 320 arcsec with half-cell offsets, in steps of dx arcsec. Acceleration units are 10⁻¹⁰ m/s². Each key joins isophote, intrinsic flattening, galaxy, stellar M/L and sky shift. The archived vector fields omit the dark halo. The centred spherical halo cancels under antisymmetric differencing at opposite positions with equal beam weights.

The run checks each cropped plane by interpolating all three radii along 360 rays and reproducing the original radial samples. Both stellar normalizations and all eight geometries are included. The force calculation reads only photometry and integrated gas maps. No velocity information enters.

Verify with `sha256sum -c artifacts.sha256`.
