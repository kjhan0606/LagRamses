# Additional DDO 133 inclinations and mesh checks

Grammar array 1753766 used [revision 1c68240](https://github.com/kjhan0606/LagRamses/tree/1c682402614871692b731796c1149e0fa8f72ed7).
Tasks 0–3 and 4–7 fill both meshes at 37.9 and 39.9 degrees.
Tasks 8–11 and 12–15 fill the fine mesh only at 36.9 and 40.9
degrees. In each group the four centre and position angle
combinations follow the [original projection](../ddo133_tilt_1753736/README.md).
Stellar and gas maps are deprojected separately for each inclination.
Each mesh and orientation has twelve combinations of stellar mass to
light ratio, stellar extent and gas map. We retain the six outer ring
predictions for QUMOND and eighteen assigned halo alternatives. No
observed speeds enter.

The curves.npz keys consist of mesh name, M/L index (0.5, 0.3, 0.7),
stellar extent and gas weighting. The 125 and 62.5 pc meshes share
a periodic 32 kpc box. The [earlier velocity archive](../ddo133_velocity_1753559/README.md)
supplies the nominal 38.9 degree predictions. The earlier three-angle
run supplies the remaining coarse mesh entries. Together the archives
span five inclinations, two mesh sizes and 48 baryon configurations.
