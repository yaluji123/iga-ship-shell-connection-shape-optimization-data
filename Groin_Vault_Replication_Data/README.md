# Groin vault with a free bearing rotation about the vertical axis

This linear elastic reconstruction follows the geometry, supports and quadrant pressures of Hawkins et al. (2019), Section 3.2, https://doi.org/10.1016/j.istruc.2018.10.006. The 14.1 mm effective tie diameter follows the caption of their Fig. 4. The reference profile has a=0.385 and b=0.326. The paired optimizations keep the tie prestrain at 0.56 mm/m. All stresses are sampled linear elastic responses. They do not establish the strength of a concrete section.

## Reproducing the paired comparison

Use Python 3 with NumPy, SciPy, Matplotlib and OpenSeesPy 3.8, with Times New Roman for the figure. The reported runs used one BLAS thread. On Windows the optional OPENSEES_PYTHON_DIR points to the directory containing openseespywin. Leave VAULT_CALIBRATION_CUTOFF unset. Run the commands in this directory. The example uses new output folders. The files already in results/ can also be read by the summary, verification, export and plotting scripts without repeating the optimizations.

    python epigraph.py 4 --rule segment --out replay
    python epigraph.py 4 --rule mean --out replay
    python epigraph.py 6 --rule segment --out replay
    python epigraph.py 6 --rule mean --out replay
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

Use the archived outputs for a quick numerical check from a working copy.

    python summarize.py
    python plot_vault.py --out figure

The support scripts exercise the bearing map and its derivatives, separately re-evaluate all 16 physical load patterns under four choices of position constraints and test a reversed edge parameter. Numerical roundoff affects the ordering of symmetry-related maxima and the final iterations. Compare physical quantities and tolerances rather than individual pivots or active multipliers.

## Matched search and geometry

All four searches start independently from the same reference geometry. For the cubic Bézier half-profile the in-plane control coordinates are 62.5, 312.5, 1000(1−b), 1000 mm, with elevations 0, 200a, 200, 200 mm. A scalar inversion maps a fixed plan distance 62.5+937.5(0.12ξ+0.88ξ²) to the curve parameter. Shell displacements use tensor-product cubic splines with 4 × 3, 6 × 4 or 8 × 6 spans per patch, 4 × 4 Gauss points per cell and five Gauss points per combined interface interval. The frame follows the first parametric tangent. Element loads use projected plan area.

The endpoint rule is either the actual integrated length of the segment or the average length of all segments on its edge. Both rules include signed endpoint forces, the corresponding endpoint terms of the squared traction measure and the jump penalty. The numerical positive-energy subspace uses a relative eigenvalue cutoff of 1e-13 after diagonal equilibration. In the cutoff check the published shape and the 6 × 4 segment design were each evaluated on three meshes. Halving and doubling the cutoff preserved the numerical ranks and responses. At 1e-12 the published 8 × 6 case discarded an additional mode and the maximum whole-vault bending energy changed by about 2.19e-6 in relative terms. The reported ranks count numerical modes, not exact reproduction of all six patch rigid motions.

The bearing map permits rotation about the vertical axis. It constrains tilt using the derivative at fixed physical transverse coordinate. This compensates for motion along the bearing edge when the parameter coordinate changes. Three horizontal constraints remove global translation and rotation in plan. The corrected support map is reassembled at every design perturbation, together with stiffness, stresses, endpoint terms and penalty calibration.

The normalized epigraph variable bounds each of the 16 pressure-specific peak von Mises stresses divided by the largest reference peak on that mesh and rule. The objective minimizes this upper bound. Each whole-vault bending energy is constrained to at most 0.99 times the largest reference energy for that same discretization. Bounds are 0.15 to 0.85 for a and 0.07 to 0.62 for b. SLSQP uses ftol=2e-8. All four searches met the normalized constraint tolerances, with minimum slack above −2.88e-9. Local stationarity is assessed separately using nonnegative least-squares multipliers fitted to rows within 1e-6 of activity. The largest residual in the normalized epigraph coordinates was 1.34e-5 or less. These local checks are not evidence of global optimality.

## Results index

In filenames, 4x3 and 6x4 denote the two searches using individual segment lengths. mean_4x3 and mean_6x4 denote the paired mean-length searches. The same profile is called published in the IGA checks and reference in the independent FE files. All load vectors use lexicographic masks from 0000 through 1111, with bits for southeast, northeast, northwest and southwest. A one indicates 10.31 kN/m² and a zero indicates 3.75 kN/m².

* search_*.json contains the four search histories and stationarity checks. The 32 inequality rows are energy by load, then stress by load. Fixed-state perturbations of 1e-4 in a and b supply operator derivatives. Transposed solves use the same factorization as equilibrium. Five load basis vectors span all 16 pressure patterns.
* checks_{rule}_{mesh}.json compares the five fixed geometries on each of three grids under both endpoint rules. iga_comparison.csv gives all 30 combinations. design_contrasts.csv gives maximum absolute elevation differences at 301 matched plan stations.
* branch_check_*.json compares the adjoint gradients with fresh equilibrium solutions at steps 2e-4 and 1e-4 along a, b and the unit vector (1,1)/√2. A spatial tag lists the load, patch, Gauss point, and face, all indexed from zero. All samples within 1e-6 of each load-specific peak are retained in sites. The subset near the overall peak is near_global_sites. The diagonal-direction error is scaled by the gradient norm. sensitivity_comparison.csv and finite_step_slopes.csv distinguish near-active predictions from the actual one-sided secants. They do not assert exact equality of the critical values or differentiability of the maximum.
* cutoff_check.json records spectral cutoff perturbations. The checks/ directory holds per-load bearing, derivative and orientation checks.
* fe_*.json and fe_comparison.csv give independent evaluations on 3,072, 6,912 and 12,288 conforming ShellMITC4 elements. load_cases_fe.csv lists all 240 FE combinations of design, grid and pressure pattern. The geometry files in models/ refer to the intermediate FE grid and label rigid plate cells.
* summary.json collects the checks and comparisons. A positive reduction_pct always means 100 times (1−current/reference). Each design and reference are evaluated on the same mesh.

## Independent finite elements and physical area windows

Eight curved half-panels and four rigid square plates form the FE mesh. The n × n subdivisions per half-panel and per plate give 8n² flexible and 4n² rigid elements. The rigid squares are kinematically linked to reference nodes. They are excluded from pressure, stress, bending energy and regional stress measures. The flexible pressure area is 3.984375 m². The tie stiffness uses E=210 GPa and diameter 14.1 mm, with outer-corner anchorage. The staged linear solver uses the base load, the prestrain increment and four quadrant increments. Vertical support reactions and force balance are checked for each combined load case.

For each corner and load, take the larger von Mises stress over the two shell faces at each Gauss station. The weight is the projected plan area weight times max(0,1−r²/R²)², with r the plan distance to the inner corner of that bearing and R equal to 100 or 200 mm. Divide the weighted sum by the sum of the weights on flexible cells only. Report the largest mean over four corners and 16 load cases. The 100 mm regional mean decreases for the refined segment profile. The 200 mm mean increases. Pointwise maxima depend on mesh resolution, and integrating the pointwise energy envelope can produce a different ranking from the constrained maximum of whole-vault energies.

## Kinematic, orientation and sensitivity tests

Use python summarize_support.py to regenerate the tables in checks/ from the archived per-case data. The two in-plane translations are 1 mm each and the rotation about the vertical is 0.001 rad. The rotation is tested before horizontal gauge constraints. The code evaluates the two translations and yaw at each of the 30 geometry, grid and weighting combinations. In support_motion, the last four unknowns equal the pad width times the individual yaw angles. The horizontal displacement derivative along the skew parameter line includes a component along the bearing edge. At fixed physical transverse coordinate, d/dξ must be replaced by ∂ξ − vX′/X ∂v. This gives the additional vertical coefficient in the first interior row, equal to Z_x v_j X′ θ/(3 nξ), where v_j is the Greville abscissa and nξ the span count. The derivative of the factor Z_x = −s 0.8 a with respect to a is −s 0.8. The plan map does not depend on the design. support_audit.py checks the derivative for each gauge, including the ungauged map, against two-sided differences of step 1e−5. The denominator for the scaled map error is max(1, the Frobenius norm of the corresponding derivative).

iga_gauge_cases.csv preserves 1,920 case records from five shapes, three grids, two endpoint rules, four gauges and 16 load patterns. Five independent right-hand sides span the 16 IGA loads. Comparisons at fixed load use gauge 0 as the reference. Displacements are compared after removal of the three in-plane rigid motions in control coordinates. The stress norm uses all signed stress components at corresponding quadrature stations and faces. The bearing reaction check uses the four vertical resultants. Rotation permutes the loads, patches and supports and rotates the displacement components. fe_rotations.csv contains 240 evaluations covering all five shapes, three FE grids and 16 loads. The FE reactions are rotated as vectors. The FE gauge is unchanged. All relative field differences and relative equilibrium residuals in the paired checks are below 1e−6.

support_variation.py verifies the contribution of the support map separately. It holds the full shell operators fixed, differentiates both reduction factors, solves the sensitivity equations and compares with fresh states obtained by perturbing only the support map. The largest relative errors at h=1e−4 across the 16-load vectors are below 0.001 for displacement, energy and stress at fixed controlling sample identities. The total derivatives used by the optimizer are verified separately in results/branch_check_*.json. orientation.py reverses a groin chart, permutes coefficients and checks nonzero signed endpoint work and stiffness equivalence.

## Auxiliary optimizations with adjustable tie prestrain

In addition to the paired fixed-prestrain study, two independent searches use the 6 × 4 segment formulation. Each starts at the published design. The prestrain varies between zero and 1.20 mm/m. To reproduce both controls use

    python adjustable.py stress --out aux_replay
    python adjustable.py energy --out aux_replay
    python adjustable_checks.py stress --out aux_replay --main replay
    python adjustable_checks.py energy --out aux_replay --main replay

The files in adjustable/ contain the optimizations, derivative checks, gauge comparisons and three-grid independent evaluations. The stress-minimizing case attains the energy constraint within the IGA search tolerance but yields FE energy ratios of 0.990139, 0.990031 and 0.990165, all above the 0.99 limit. It is excluded from the fixed-prestrain comparison and is not recommended as a feasible design. The energy-minimizing case limits peak stress to 0.995 times the IGA reference. It meets the corresponding peak limit on all three FE meshes. No post-search adjustment was made to the prestrain.
