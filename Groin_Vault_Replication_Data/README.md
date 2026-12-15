# Groin vault with a free bearing rotation about the vertical axis

This linear elastic reconstruction follows the geometry, supports and quadrant pressures of Hawkins et al. (2019), Section 3.2, https://doi.org/10.1016/j.istruc.2018.10.006. The 14.1 mm effective tie diameter follows the caption of their Fig. 4. The reference profile has a=0.385 and b=0.326. The paired optimizations keep the tie prestrain at 0.56 mm/m. All stresses are sampled linear elastic responses. They do not establish the strength of a concrete section.

## Primary stress optimization and figure

The stress study in Section 5.2 uses the reference and matched profiles in common_search/comparison.csv. For the fixed-location search see the common plan stations section below. Use article_figures/make_plots.py from the archive root to reproduce the six panels of Figure 9. For a separate stress-only comparison run python plot_common_edge.py --out stress_only from this directory. This reads common_search/search_6x4.json and writes the two elevation profiles and their difference. The other search records and plot_vault.py describe additional sampling and endpoint checks.

## Additional comparisons

Use Python 3 with NumPy, SciPy, Matplotlib and OpenSeesPy 3.8, with Times New Roman for the figure. The reported runs used one BLAS thread. On Windows the optional OPENSEES_PYTHON_DIR points to the directory containing openseespywin. Leave VAULT_CALIBRATION_CUTOFF unset. Run the commands in this directory. The example uses new output folders. The files already in results/ can also be read by the summary, verification, export and plotting scripts without repeating the optimizations.

    python split_search.py 4 --rule segment --out replay
    python split_search.py 4 --rule mean --out replay
    python split_search.py 6 --rule segment --out replay
    python split_search.py 6 --rule mean --out replay
    python endpoint_diagnostics.py 4 published 4x3 mean_4x3 6x4 mean_6x4 --out replay
    python endpoint_diagnostics.py 6 published 4x3 mean_4x3 6x4 mean_6x4 --out replay
    python endpoint_diagnostics.py 8 published 4x3 mean_4x3 6x4 mean_6x4 --out replay
    python verify_branches.py 4 --out replay
    python verify_branches.py 6 --out replay
    python cutoff_check.py --out replay
    python profile_fe.py reference 4x3 mean_4x3 6x4 mean_6x4 --out replay
    python summarize.py --out replay
    python export_models.py --inputs replay --out replay_models
    python support_audit.py --name published 4x3 mean_4x3 6x4 mean_6x4 --rule segment --inputs replay --out replay_checks
    python support_audit.py --name published 4x3 mean_4x3 6x4 mean_6x4 --rule mean --inputs replay --out replay_checks
    python support_variation.py --inputs replay --out replay_checks
    python orientation.py --inputs replay --out replay_checks
    python summarize_support.py --inputs replay --out replay_checks

    python split_search.py 6 --mode stress --out aux_replay
    python split_search.py 6 --mode energy --out aux_replay
    python adjustable_checks.py stress --out aux_replay --main replay
    python adjustable_checks.py energy --out aux_replay --main replay
    python plot_vault.py --results replay --out diagnostic_plots

The supplied directories results, checks and adjustable correspond to replay, replay_checks and aux_replay above. Run calculations in a separate working copy. Numerical libraries may select different equivalent critical stations. Compare responses and constraint tolerances.

## Mechanics

Both active models use a 210 GPa tie modulus. The four 62.5 mm bearings can rotate in plan. A derivative at fixed physical transverse coordinate constrains tilt. Only the rotation penalty on the sloping groins uses the quadratic projection onto the first derivative space of the cubic trace. The skew work uses the original jump and the calibration is unchanged. Both line and endpoint weights enter the projection. This operation is separate from membrane strain projection.

The four fixed-prestrain searches start at (0.385, 0.326, 0.56 mm/m). A common upper bound on the normalized peak stress covers eight patches and sixteen loads. The energy limit equals 99% of the largest reference whole-vault energy on the same mesh with the same rule. These are local searches. The 6x4 design with segment weights was selected for detailed comparisons by search resolution, independently of the relative performance of the candidates in the FE evaluations.

## Check the supplied results

    python summarize.py
    python summarize_support.py
    python verify_loads.py

The scripts reconstruct profile comparisons, feasibility, stationarity, reactions, orientation, load rotations and the individual load results. In diagnostics/paired_loads.csv a positive change denotes an increase, whereas the reduction columns in results use the opposite sign. The isolated support variation check combines 16 loads in the Frobenius norm for displacement and Euclidean norms for energy and fixed-site stress. These are not per-component bounds.

## Fixed profiles and matched sampling

Run in a working copy to recompute diagnostic tables from the supplied searches.

    python iga_probe.py
    python penalty_controls.py
    python fine_grid.py
    python common_plan.py
    python fe_probe.py --input results --out diagnostics/current --compare-prestrain
    python verify_loads.py

The comparator in diagnostics/previous_search_6x4.json is the full-jump solution, marked prior in iga_probe.csv and previous_6x4 in penalty_controls.csv. The separate FE controls in diagnostics/previous use 6x4 for this comparison shape. See FE_README.md there. In diagnostics/current, 6x4 denotes the projected-penalty search in results/search_6x4.json. The original and quadratic labels in iga_probe.csv apply to the rotation penalty. In iga_modes.csv and fe_modes.csv the 0101 response is separated into uniform and alternating parts, including the signed cross term. Only the uniform part includes prestrain. Distances are measured in plan from the nearest inner bearing corner. Bending energy uses surface area. The regional means use projected area with a radial taper.

The 12x8 grid is reserved for fixed-profile checks. The rank changes by one for some spectral cutoffs. See fine_cutoff.csv. The common_plan.csv fields evaluate IGA stresses at the 32,768 plan locations of the flexible Gauss points on the finest FE mesh. The curved and faceted surfaces differ in elevation. Neither discretization establishes a converged pointwise stress at a bearing corner.

## Adjustable tie prestrain

The stress and energy minimizations are separate 6x4 segment searches. Only the former meets its FE constraint on all three grids. The energy-minimizing profile exceeds the peak ratio limit of 0.995 on each FE grid and is excluded from feasible alternatives. The checks retain fixed spatial tags for central differences. Both outcomes are included.


## Results index

In filenames, 4x3 and 6x4 denote the two searches using individual segment lengths. mean_4x3 and mean_6x4 denote the paired mean-length searches. The same profile is called published in the IGA checks and reference in the independent FE files. All load vectors use lexicographic masks from 0000 through 1111, with bits for southeast, northeast, northwest and southwest. A one indicates 10.31 kN/m² and a zero indicates 3.75 kN/m².

* search_*.json contains the four search histories and stationarity checks. Rows 0–15 constrain energy by load. Rows 16–143 constrain stress by patch and then by load. Fixed-state perturbations of 1e-4 in a and b supply operator derivatives. Transposed solves use the same factorization as equilibrium. Five load basis vectors span all 16 pressure patterns.
* checks_{rule}_{mesh}.json compares the five fixed geometries on each of three grids under both endpoint rules. iga_comparison.csv gives all 30 combinations. design_contrasts.csv gives maximum absolute elevation differences at 301 matched plan stations.
* branch_check_*.json compares the adjoint gradients with fresh equilibrium solutions at steps 2e-4 and 1e-4 along a, b and the unit vector (1,1)/√2. A spatial tag lists the load, patch, Gauss point, and face, all indexed from zero. All samples within 1e-6 of each load-specific peak are retained in sites. The subset near the overall peak is near_global_sites. The diagonal-direction error is scaled by the gradient norm. sensitivity_comparison.csv and finite_step_slopes.csv distinguish near-active predictions from the actual one-sided secants. They do not assert exact equality of the critical values or differentiability of the maximum.
* cutoff_check.json records spectral cutoff perturbations. The checks/ directory holds per-load bearing, derivative and orientation checks.
* fe_*.json and fe_comparison.csv give independent evaluations on 3,072, 6,912 and 12,288 conforming ShellMITC4 elements. load_cases_fe.csv lists all 240 FE combinations of design, grid and pressure pattern. The geometry files in models/ refer to the intermediate FE grid and label rigid plate cells.
* summary.json collects the checks and comparisons. A positive reduction_pct always means 100 times (1−current/reference). Each design and reference are evaluated on the same mesh.

## Independent finite elements and physical area windows

Eight curved half-panels and four rigid square plates form the FE mesh. The n × n subdivisions per half-panel and per plate give 8n² flexible and 4n² rigid elements. The rigid squares are kinematically linked to reference nodes. They are excluded from pressure, stress, bending energy and regional stress measures. The flexible pressure area is 3.984375 m². The tie stiffness uses E=210 GPa and diameter 14.1 mm, with outer-corner anchorage. The staged linear solver uses the base load, the prestrain increment and four quadrant increments. Vertical support reactions and force balance are checked for each combined load case.

For each corner and load, take the larger von Mises stress over the two shell faces at each Gauss station. The weight is the projected plan area weight times max(0,1−r²/R²)², with r the plan distance to the inner corner of that bearing and R equal to 100 or 200 mm. Divide the weighted sum by the sum of the weights on flexible cells only. Report the largest mean over four corners and 16 load cases. The 100 mm regional mean decreases for the refined segment profile. The 200 mm mean increases. Pointwise maxima depend on mesh resolution, and integrating the pointwise energy envelope can produce a different ranking from the constrained maximum of whole-vault energies.


### Penalty controls on two fixed profiles

Run the following from this directory. The output replaces the diagnostic CSV only.

    python penalty_controls.py

The second input is the fixed profile in diagnostics/previous_search_6x4.json. It was obtained using a full rotational jump penalty. Both profiles are held fixed in these tests. They differ in the two geometric coefficients, with tie prestrain held at 0.56 mm/m. The 16 load patterns follow the order southeast, northeast, northwest and southwest, with 1 denoting the higher pressure. No search is performed here.

The file diagnostics/penalty_controls.csv compares the full jump penalty with projections of the rotational jump on the four groins onto splines of degrees 1, 2 and 3. The spline spaces use one interval per interface segment, simple interior knots and clamped ends. The degree-two projection uses the first derivative space of the cubic basis. The projection inner product includes the line samples and the two one-sided endpoints of each segment. Only the quadratic penalty term changes. The two skew consistency terms still use the original jump. The line weights, segment endpoint weights, traction calibration, supports and loads are held fixed for each geometry and mesh.

Three additional sensitivity tests on the two finer meshes retain the unprojected jump and reduce only one group of penalties to 1% of its full value. The labels refer to the groin rotation, groin translation or midline rotation between the halves of each panel. The reduced coefficients are used only to locate the source of the discrepancy.

The peak0000_r_mm column gives the plan distance from the controlling low-load integration point to the nearest inner corner of a bearing. The line jump maxima use all line quadrature points and all 16 patterns. The rotational RMS is computed over the four groins, with physical line weights, separately for each pattern, then maximized over patterns. These reported jumps are actual kinematic differences before projection. The force residual compares the Euclidean norm of the free equilibrium residual with the norm of the reduced right-hand side for each pattern. The last two columns compare peak stress and bending energy after cyclic rotation of the load pattern, taking the largest absolute difference over the 16 cases.

The degree-two projection allows larger local rotational differences. For the two fixed profiles the RMS jump decreases over the three meshes. The stress peak and its position remain sensitive to projection degree and to the mesh. The envelope and the results at individual loads must be examined separately.
### Gradient and one-sided checks

Use the same endpoint rule and mesh as each search. The initial and final configurations are checked separately. For every load, the script stores the index of a maximizing site and all patch, quadrature and face indices within 10⁻⁶ of that load's peak in relative terms. It retains the same indices at both perturbations for central differences of each stress branch. The 16 whole-vault energy derivatives use the corresponding fixed loads. Comparisons designated as near the envelope use a separate 10⁻⁶ relative band about the largest stress or energy over all loads.

The positive and negative secants recompute all maxima after solving at the perturbed designs. Each uses the perturbed maximum minus the central maximum divided by the positive step magnitude. Their comparison uses the largest directional slope over the near-maximum branches, optionally including each branch's initial value gap divided by the step. The discrepancy for the latter prediction is divided by the greatest Euclidean gradient norm in the near-maximum set. Proximity within the stated band does not establish a mathematical tie. Different gradients of almost coincident maxima can coexist with small central-difference errors for each fixed site.

The stationarity check reconstructs the 16 energy inequalities and 128 patch-by-load stress inequalities and tests their normalized slack, the sign of the multipliers, complementarity and the stationarity residual. The active-row tolerance in this check is an absolute 10⁻⁶ in normalized coordinates. No variable bound is active at the fixed-prestrain terminals.

## Common plan stations and the additional optimization

The sampling and fixed-station comparisons use common_search/. The original four optimizations in results/ select stresses at the IGA integration points. The new 6x4 search uses the same assembly and energy quadrature but recovers stresses at the fixed plan coordinates of the flexible Gauss points of the 12,288-element FE grid. The 32,768 locations are obtained before the search. Neither FE displacements nor FE stresses enter the IGA objective. The reference peak for normalization is recomputed on the same set of stations. The energy denominator does not change.

Profile codes 4x3 and 6x4 denote the two original searches with segment weights. The prefix mean_ denotes the corresponding mean-weight searches. full_design is the fixed control profile for the full rotation penalty, taken from diagnostics/previous_search_6x4.json. matched is the additional search, stored only in common_search/search_6x4.json. In comparison.csv the suffixes 8 and 12 denote evaluation on the 8x6 and 12x8 IGA meshes with segment weights. Native and common denote stress recovery at IGA quadrature points and at the common plan coordinates, respectively. The suffixes 16, 24 and 32 on FE results denote 3,072, 6,912 and 12,288 total elements. Stress and energy are in MPa and N m.

Use a copy of this directory. From the vault root, after the main calculations, run

    python matched_search.py
    python verify_matched.py
    python profile_fe.py 6x4 --out common_search
    python recheck.py
    python rank_evaluation.py
    python compare_profiles.py

The underlying shell solve is unchanged. During differentiation, fixed_sites evaluates stress rows only at the selected indices. In fixed_site_checks.json the 16 energy rows are followed by 128 stress rows. Each stress derivative holds its load, patch, face and station fixed while the perturbed equilibrium is solved. The full envelope is reselected for each search evaluation. gauge_native.json checks equilibrium and rotation using native integration points. search_grid.csv independently re-evaluates the two objectives on the original search grid. station_*.csv reports all 16 cases and both forms of sampling on the two finer grids. The penalty column distinguishes the two verification operators, independently of the optimization that produced the profile. Positive changes in matched_by_load.csv indicate an increase relative to the reference under the same load. The extra FE search file records evaluation of a fixed IGA design. It is not an FE optimization.

For checks using the supplied files without solving the structural equations, run python compare_profiles.py. The reference and 6x4 comparisons with unprojected penalties use the same sampling locations. The 16 absolute relative discrepancies in sampling_discrepancy.csv use the corresponding FE peak in each denominator and equal load weights. The assembly uses a projected rotational penalty in every design search in the native sampling comparison except the historical full_design control.

## Sampling sensitivity for fixed vault profiles

Run in a working copy of this directory with the dependencies listed above. The first two commands perform structural analyses. The third checks the supplied tables without running a solver.

    python iga_spacing.py
    python fe_spacing.py
    python assess_spacing.py

The grading exponents are 1, 1.30 and 1.65. At 32 divisions per half-panel direction, the number of FE elements is 12,288, including 8,192 flexible elements. The FE grid is regenerated at each grading. The two IGA displacement solutions per profile are evaluated at the Gauss points of the corresponding grid in plan. Changing the IGA stress stations does not change the IGA solution or the energy integral. For exponent 1.30, the IGA postprocessing also covers 16 and 24 divisions. The material and bearing properties, the prestress and all 16 load patterns are held fixed. No profile is reoptimized.

sampling/evaluation.csv contains 1,120 IGA load records. sampling/fe_sweep.csv contains 336 FE load records. sampling/grading_comparison.csv gives the envelopes for the seven geometries and 13 evaluation settings. The optional command python spacing_summary.py tabulates the 63 results for 32 divisions in sampling/rankings.csv. The reference has rank zero and is not a candidate. Rank one denotes the smallest stress envelope among the six alternatives. Loads are four-digit binary codes with southeast first. A positive drop_pct denotes a decrease from the reference on the same grid and grading. For the two regional means, bearing_grading.csv reports signed changes, the negative of the drops. Projected area weights are calculated from the grid coordinates and used with the same taper as in the regional averages.

## Energy-only optimization and independent verification

The energy comparison extends the archived base model. The initial cubic profile approximates a parabola. The initial tie prestrain is assumed to be 0.56 mm/m. Both searches optimize three variables without a stress cap. Start in the extracted directory and use a fresh output directory. Independent verification requires OpenSeesPy.

    python energy_only.py 4 case --out energy_new
    python energy_only.py 4 envelope --out energy_new
    python energy_verify.py energy_new
    python validate_design.py energy_new
    python branch_check.py energy_new

Compare against energy_reference. The case search takes the maximum over whole-vault energies. The envelope search integrates the pointwise maximum. Its continuous endpoint is the starting estimate for the discrete search. When the load governing a local maximum changes, a single branch gradient may differ in sign from the unrestricted central difference. This happens at the continuous estimate. The branch_check script distinguishes these effects. The article uses the discrete design in discrete.json, checked against all 26 immediate neighbours at the parameter precision of the published study. No global optimality is claimed.

Use discrete_profile.csv for 1,001 paired locations. Compare pointwise_envelope_N_m in lattice_fe_16, lattice_fe_24 and lattice_fe_32 with results/fe_reference.json on the corresponding meshes. The file fe_envelope_4 refers only to the continuous estimate. The published percentage improvement was not reproduced. Results in adjustable concern separate searches with additional constraints.
