# Response checks

Use the numerical JSON records in the model directories for full precision. The tabular exports here use the precision of the corresponding comparisons. Table 5 and Table 6 refer to a single fixed-station stress optimization. The other searches are sensitivity checks.

## Stress and energy of the groin vault

- The published geometry is the reference throughout the stress search. The optimized design is matched in common_search/comparison.csv. Table 5 uses common_search/search_6x4.json. Table 6 uses results/fe_reference.json and common_search/fe_6x4.json, each under mesh_results and prestrain 0.56 mm/m.
- Run python comparisons.py from this directory to calculate fe_contrasts.csv from the archived responses and fixed_replay.json. P is the fitted parabola, H the published profile, E the discrete energy design and S the fixed-station stress design. Signed percent changes are positive for increases. The manuscript reports positive reductions.
- case_total_max_N_m takes the maximum of 16 integrated energies. Its ratio to the same-mesh reference must be at most 0.99. pointwise_envelope_N_m integrates the maximum energy density at each location and can combine different loads. The latter was not constrained in the stress search. The sampled stress maximum is over both shell faces and 16 loads.
- energy_geometry and energy_replay_fe concern a separate optimization without a stress limit. Its pointwise envelope on the 4 by 3 mesh fell from 3.9083 to 2.3284 N m, or 40.42%. The 9.8% reported in Hawkins et al. (2019), https://doi.org/10.1016/j.istruc.2018.10.006, was not reproduced. The aggregation order and starting prestrain do not uniquely resolve the difference.
- In a separate working copy, run python fixed_replay.py for checks at fixed geometries on two IGA meshes. On the 4 by 3 mesh the code checks the prestrain minimizing initial energy over 0 to 1.20 mm/m. The load vector is affine in prestrain at fixed geometry. The fitted and analytical parabolas have nearly equal energy at 0.56 mm/m. With the discrete energy endpoint held fixed, even the minimum fitted-parabola energy gives a reduction of about 37.45%. No source-model equivalence is assumed.
- vault_load_checks compares the reference and the original segment-weight search at the IGA integration points. The fixed-station search has its own records in fixed_stations_fe and matched_by_load. The two designs are distinct. The 6x4 profile in vault_load_checks.csv is the earlier integration-point design. For Table 6 use matched, with a = 0.49467 and b = 0.20333. The other vault files describe the effects of the rotation penalty, endpoint weights, grid spacing and sampling locations. The location-based profiles in groin_shape.csv are distributed in the vault figure directory.

## Hatch

- cargo_clearances and cargo_geometry describe the gap between the coaming and the cargo envelope. Opening area is measured in plan to the coaming midsurface. For clearance, subtract half the coaming thickness from the distance to the cargo envelope. The shortest static distance excludes motion, deformation and construction tolerances. hatch_path_ks and path_comparison compare material stations against a deck offset of 90 mm. The coaming stations do not change.
- constant_area_steps and constant_area_terms give the area-preserving path and the separate projection contributions. For full precision and recomputation see Joint_and_Hatch_Verification/constant_area. The derivatives are in MPa per unit dimensionless longitudinal coefficient.
- Table 7 compares the archived design contours. Table 8 concerns a separate pair of four-variable searches. Forward solves include the final equilibrium check.

## Parameters and comparisons

- Section 4.4 uses 1,600 stress samples per test and a KS aggregation parameter of 0.5 per MPa. See data/joint_gradient and data/moving_carriers_joint. The optimized T joint in Section 4.2 uses 768 stresses and 1 per MPa.
- In the vault calculation, the derivative spline space for rotations uses the common patch coordinate along the groin. The cubic Bézier parameter of the elevation profile is obtained by inversion at a fixed plan coordinate.
- Under Groin_Vault_Replication_Data/energy_reference, compare initial.envelope in envelope_4.json with final.value in discrete.json. The 4 × 3 mesh gives 3.90833 and 2.32840 N·m respectively. The discrete design was checked against its 26 immediate neighbours. The continuous estimate can change which load governs at a point, as recorded in branch_check.json. These energy calculations are independent of the stress minimization in common_search.
