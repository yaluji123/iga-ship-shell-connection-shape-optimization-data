# Independent finite element comparisons at fixed profiles

This diagnostic comparison holds two geometries fixed. The reference has a = 0.385 and b = 0.326. The 6x4 label refers to the profile obtained on the 6 × 4 IGA mesh with segment endpoint weights, a = 0.47168706988786874 and b = 0.24448029786242176. These labels do not indicate the resolution of the finite element evaluation. The exact inputs and mesh-specific reference arrays used by the executable checks are in inputs/fe_reference.json and inputs/fe_6x4.json. The checks are independent of the current design searches.

## Reproduction

Use the Python and OpenSeesPy environment documented at the root of Groin_Vault_Replication_Data. Run from the diagnostics/previous directory, keeping fe_code below it and the finite element modules in the vault root. The commands write to a separate replay_fe directory.

    python fe_code/fe_probe.py --compare-prestrain
    python fe_code/fe_spatial.py
    python fe_code/fe_direct.py
    python fe_code/verify_fe.py replay_fe

To check the supplied tables without running OpenSees, run the following command in diagnostics/previous.

    python fe_code/verify_fe.py .

The staged analysis uses the same ShellMITC4 mesh, free bearing rotation about the vertical axis, 210 GPa steel ties at the outer corners, and 14.1 mm tie diameter as the independent vault calculation. The uniaxial elastic element force is augmented by the prescribed initial force E A times prestrain. The effective loaded projected area is 3.984375 square metres. Zero pressure and zero energy and stress weights are assigned to the rigid square bearings. The four binary load entries are ordered SE, NE, NW, SW. A zero denotes 3.75 kPa, and a one denotes 10.31 kPa.

## Files

- fe_probe_designs.csv gives shape and prestrain values. The design prestrain is 0.56 mm/m.
- fe_probe.csv gives 16 loads × two profiles × three meshes. Mesh is the total shell element count, including rigid cells. The three total counts of 3072, 6912 and 12288 correspond to 2048, 4608 and 8192 flexible cells. Global coordinates in mm are measured from the centre of the square plan, with z measured from the bearing plane. Folded coordinates are positive distances from the nearest exterior sides. The nearest interior bearing corner is then (62.5, 62.5) mm. The column r_mm gives the plan distance from this corner to the largest sampled von Mises stress. Symmetry-related sites can exchange order because of roundoff.
- The columns peak_r100_MPa and peak_r200_MPa exclude all points closer than 100 or 200 mm to an inner bearing corner, respectively. For mean100_MPa and mean200_MPa use the higher face stress at each station. For each corner, multiply projected area weights by max(0, 1 − (r/R)²)² and normalize by the sum of the weights. These columns give the largest of four weighted means at the indicated load. The energy columns sum over r < 100, 100 ≤ r < 200 and r ≥ 200 mm from the closest inner corner. These sums use physical shell surface area in the bending integral. Tie forces are positive in tension and reported separately along the east, north, west and south edges.
- fe_prestrain.csv repeats this calculation for prestrains of 0, 0.28 and 0.56 mm/m. The two smaller levels isolate the role of initial tie tension. They are not optimized alternatives.
- fe_direct.csv checks the staged response against full single-load assembly on the 3072-element mesh for 0000, 0101 and 1111 at each profile. Each direct solve rebuilds the model. The independent and staged systems use UmfPack and SparseGeneral, respectively. The section error compares the arrays of six membrane and bending resultants over flexible cells. The tie error compares the total axial forces including the initial tension.
- fe_modes.csv separates 0101 and 1010 into uniform loading at 7.03 kPa with fixed prestrain and an alternating pressure increment of ±3.28 kPa with zero prestrain increment. The four increments for 0101 are negative, positive, negative and positive in the stated quadrant order. The cross term is the integral of the mean moment contracted with the inverse bending stiffness and the alternating moment. Add the cross term to the two energies for 0101 and subtract it for 1010. The cross term vanishes by rotational symmetry within roundoff over the whole flexible surface and each symmetric distance band.
- fe_sites.csv compares two 20 mm neighbourhoods under 0000. The inner site is centred on the inner bearing corner. The outer sites are centred where a bearing edge meets a free shell edge. The other category contains the remaining stations. Both coordinates are folded and then sorted so equivalent sites can be compared. At the governing station and face for each neighbourhood, pressure_VM_at_site_MPa and tie_VM_at_site_MPa are the von Mises norms of the pressure-only and prestrain-only stresses. The squared total is the sum of their squares and interaction_MPa2. These component measures use the same location and face, not separate peaks.

For the modes and site tables, the longitudinal coordinates satisfy X = 62.5 + 937.5 (i/n)^p mm at i = 0, …, n. Grading exponents p of 1.0, 1.3 and 1.65 change the mesh resolution near the bearing at a fixed element count. The principal comparisons use p = 1.3. This test changes both sampling and discretization and cannot establish convergence of the corner stress.
