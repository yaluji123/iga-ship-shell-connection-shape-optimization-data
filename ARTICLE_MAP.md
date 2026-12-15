# Article figures, equations and results

Paths are relative to the extracted archive. Commands assume Python 3 with NumPy, SciPy, Matplotlib and Times New Roman. Run the checks first and use an output directory outside the archive. Plotting reads the stored results and does not rerun structural solvers. Some models require external solvers for new calculations.

## Recreate the plots

    python verify_data.py
    python article_figures/method_figures.py ../plots
    python Joint_and_Hatch_Verification/shell_error_ratios/plot_shell_error_ratios.py Joint_and_Hatch_Verification/shell_error_ratios/manufactured_shells.csv ../plots
    python Anchored_Shell_Pair/plot_pair.py --out ../plots
    python article_figures/make_plots.py . ../plots
    python article_figures/plot_hatch_stresses.py ../plots

The first plotting script produces Figures 1 and 2. The next two produce Figures 4 and 7. The fourth generates the panels for Figures 8, 9 and 10 and the Figure 11 key. The last draws the stress comparison in Figure 11. Layout and typography can vary by platform. The schematics in Figures 3, 5 and 6 are described by the geometry and loading data below.

## Where to find each example

| Article | Input, response or verification files |
|---|---|
| Figures 1 and 2, Sections 2 and 3 | article_figures/method_figures.py draws the geometric constructions and optimization loop. Figure 1(f) compares two possible shapes of the same shell B. |
| Figures 3 and 4, Table 1 | Parabolic cylinder, Eqs. (33)–(36). See data/manufactured_shell and Joint_and_Hatch_Verification/shell_error_ratios. Figure 4 was previously Figure 2. |
| Figure 5, Table 2 | T and L joints, Eqs. (37)–(40). Joint_and_Hatch_Verification/joint_verification contains T_model.json, T_search_records.json and L_calibration.json. |
| Section 4.3 | data/forward_joint/open_chain_mms.json records the endpoint-work tests. Its historical scope refers to Eqs. (21)–(29). The current discussion of these tests cites Eqs. (16)–(19). This is a correspondence by topic. |
| Figure 6, Section 4.4 | data/joint_gradient and data/moving_carriers_joint contain the two gradient tests. They use 1,600 stress samples each and the KS parameter 0.5 per MPa. |
| Figure 7, Table 3 | Anchored_Shell_Pair, previously Figure 5. The fixed-line extension previously numbered (11) is now Eq. (6). The file fixed_profile_cross.csv separates changes in the joint from changes in the surface rule. The bound of 0.005 N·mm applies to level 3. |
| Figure 8, Table 4 | Biaxial_Hole_Replication_Data, previously Figure 6. Use fig6/Figure_06_contours.csv for coordinates and same_resolution_compliance.csv for the comparison. The numbers for figures in Bandara et al. belong to that paper. |
| Figure 9, Tables 5 and 6 | Groin_Vault_Replication_Data, previously Figure 7. See the two separate optimizations below. |
| Figures 10 and 11, Table 7 | data/hatch_corner, previously Figure 8. Figure 10 covers geometry, constraints and offsets. The earlier panels (c,d) and (e,f) now correspond to Figure 11(a,b) and (c,d), respectively. |
| Section 5.3.3 and Table 8 | Joint_and_Hatch_Verification/constant_area and data/hatch_corner/junction_and_projection give the sensitivity checks. The two additional gradient searches are in data/hatch_corner/matched_search. |

## Groin vault

Use the following paths under Groin_Vault_Replication_Data.

- For the bending energy envelope, take the largest energy density over the 16 loads at each location, then integrate over the shell. The continuous result in energy_reference/envelope_4.json initializes the discrete search. The increments are 0.001 in each shape coefficient and 0.01 mm/m in tie prestrain. The 26-neighbour search in energy_reference/discrete.json terminates at (0.385, 0.330, 0.55 mm/m). Compare energy_reference/lattice_fe_16.json, lattice_fe_24.json and lattice_fe_32.json with the published profile in results/fe_reference.json on the corresponding meshes.
- For stress minimization, start at the published design (0.385, 0.326, 0.56 mm/m) and hold prestrain fixed. Table 5 uses common_search/search_6x4.json. For Table 6 compare results/fe_reference.json and common_search/fe_6x4.json. Here the energy constraint uses the maximum of 16 whole-vault integrals. Stress and energy can be governed by different loads.
- In common_search/comparison.csv use reference and matched. The row 6x4, results/fe_6x4.json and the Design column in response_checks/vault_load_checks.csv refer to a different search. For sensitivity to point locations and mesh grading see sampling/fe_sweep.csv and common_search/comparison.csv.

## Deck opening and coaming

- The opening area in plan is bounded by the coaming midsurface and the edges of the sector. Cargo clearance subtracts half the 12 mm coaming thickness. The reference and Local 200 areas are approximately 72.330087 m² per sector. The specified upper bound on signed curvature is zero, evaluated with a tolerance of 10⁻⁹ per mm.
- The input.json files in data/hatch_corner/finite_element give the unrounded coefficients. The deviation in Figure 10(f) is the distance between corresponding points on the original and reshaped curves before loading.
- Under data/hatch_corner, figure13_stress_profiles.csv gives the path stresses for Figure 11(a,b). The two nodal peaks in Figure 11(c,d) use junction_and_projection/junction_peaks.csv. The legacy file table11_responses.csv supplies the path values for Table 7. Calculate differences and percentages before rounding.
- The Local 200 design in Table 7 and the pair of searches in Table 8 are separate. Table 8 counts forward equilibrium solutions including the final design check. It does not report elapsed time.
