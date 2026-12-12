# Joint and hatch verification records

These tables support the T- and L-joint benchmarks and the ship hatch example. The lightweight checks use Python 3, NumPy and SciPy. From the extracted directory run the following commands.

    python verify.py tables_recomputed
    python joint_verification/check_model.py

The first command rebuilds the six joint and corner verification tables (excluding the separate extended-path table) from recorded responses and the supplied geometry map. The second checks the T-joint geometry, restraint indices and volumes. Neither command solves the structural problem. The underlying shell, joint and hatch replication archive is https://doi.org/10.5281/zenodo.24770547. Its older internal figure and table numbers need not match those in the manuscript. The T-joint evaluation history supplied here supplements that archive.

## T and L joints

T_search_records.json lists each actual evaluation in chronological order within each search. Entries were extracted from the 237 recorded solver calls and checked against their SHA-256 digests. The two hash fields identify the original evaluation and solver output. The stored scalar responses, coefficients, evaluation type and right-hand-side counts are sufficient to reconstruct the totals without those files. Repeated requests served from the optimization cache do not count as new factorizations.

The analytic search used one starting assessment, 32 search evaluations and two final checks. The centered search used one starting assessment, 31 additional unperturbed evaluations, 168 perturbations and two final checks. The first unperturbed point could be reused for the centered search. The finite difference step was 0.0025 mm in each of three design coefficients. For both searches, the extra stress adjoint used a dimensional aggregation parameter of 0.2 per MPa and three direct sensitivity solves checked the component derivatives. Final optimality checks refer to the objective with aggregation parameter 1 per MPa. The effective external force remains fixed.

L_calibration.json gives two-sided trace calibration and central difference errors at the straight and curved edges. The receiving panel uses the lower half of its original parameter domain. Both patches use the global x direction to define the local frame. The free coefficients on the two sides have dimensions 36 and 24. For both connection types the implementation divides the shared parameter interval at 0.5 and uses 16 Gauss points on each half. Signed endpoint forces enter the consistency work. In the calibration norm, endpoint power is distributed to the Gauss points through their degree-15 cardinal polynomials. Jump penalties are integrated at the Gauss points. This differs from using separate weighted endpoint entries for the norm and penalty.

## Hatch

hatch_geometry.py implements the original reference profile and the fixed material-coordinate map. Four numerical constants for the deck and opening are included directly to avoid loading a separate finite element model. The after-optimization geometries at 100 and 200 mm in corner_definitions.json are the profiles used for the independent finite element comparisons. They are distinct from the two final profiles in the matched-gradient test. The largest sampled difference between the archived 200 mm local profile and the adjoint endpoint is given in matched_profile_check.json.

The reference longitudinal coordinate follows the twice integrated piecewise-linear interpolant of cos(πq/2), using zero acceleration at both ends. Integration starts at zero with zero slope. The result is normalized to unity at q = 1. The transverse distance uses the same function at 1 − q. A separate cubic basis controls each local change. For tracking the path, each deck station is initially placed 90 mm from the reference profile along its inward normal and is then carried by the deck map. Both coaming faces are evaluated 100 mm above deck level.

hatch_design_comparison.csv compares the 100 and 200 mm designs on both meshes. For each design the 41 deck stresses and 82 coaming stresses give one unweighted log-sum-exp aggregate with a dimensional parameter of 0.5 per MPa. The junction nodal maxima are separate observations. The mapped path stations are listed in hatch_material_points.csv. The gradient table distinguishes the original and final states. A stress derivative with respect to the dimensionless longitudinal local coefficient is reported in MPa. The relative errors use the complete finite difference gradient at each listed step. The forward solve counts for the matched searches exclude the adjoint right-hand sides.

The table generator recalculates geometry and summary statistics from the archived values. Independent reruns of the optimization and the calculation of structural responses require the corresponding analysis models and solvers. The sampling intervals and load cases bound the reported comparisons.
## Additional path checks

The extended_path directory preserves the two refined IGA analyses and their results for the five profiles. Both coaming faces were evaluated 100 mm above deck level. Level 1 has 3,321 free displacement coefficients and level 2 has 7,195. These analyses use the same profile coefficients as the independent finite element comparisons. The displacement fields and stresses in the extended-path check were computed entirely by IGA.

The sampled interval is −0.25 ≤ q ≤ 1.25. The rounded corner occupies 0 ≤ q ≤ 1. The set of 621 stations per face is the union of a grid spaced at 0.0025 and the original 41 stations. Additional stations are for checking the location and magnitude of the local path maximum. They do not enter the 123-sample objective or either optimization. The script checks agreement at the original 41 stations and verifies the level 2 aggregate against the stored IGA results.

Neither straight segment contains the largest sample in any of the ten extended-path cases. On level 1, the maximum occurs at q = 0.995 for all profiles except the 200 mm two-axis design, whose maximum is at 0.975. On level 2 it occurs at 0.975 for the original and two axis-scaled profiles and at 0.995 for both local designs. The 200 mm local profile changes from 60.67 MPa on the original level 2 stations to 60.99 MPa on the extended set. These are sampled coaming-path maxima, distinct from junction nodal peaks.

To repeat these additional structural analyses, install NumPy, SciPy, gmsh, meshio and scikit-fem. The last three packages are imported by the bundled deck reference module. In a working copy of the extended_path directory, run the following commands. Each command regenerates the matching JSON and CSV files in place.

    python extended.py 1
    python extended.py 2

The supplied summary tables/hatch_extended_path.csv reports the maximum over both faces, the station, the change from the original coaming sample maximum and the largest sample outside the corner. For a check without equilibrium solves, use the full path CSV files and take the maximum of the two face stresses within each profile.

## Figure 2 and Table 1

The shell_error_ratios directory contains all 224 manufactured-shell records and the 112 comparison pairs used in Figure 2. Each ratio divides the comparison error by the present projection error at the same field, thickness and span counts. Install Matplotlib and Times New Roman for the optional plotting step. In that directory, run

    python plot_shell_error_ratios.py manufactured_shells.csv figure_output

The script writes the plot, individual panels and shell_error_ratios.csv. The 56 states in each arm are matched using the field, thickness and span counts. Table 1 selects the fastest tested mesh per method and group meeting 1% for both errors. Raw timings in seconds are retained as observations and depend on the hardware and solver.
