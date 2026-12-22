# Joint and hatch verification

Work in a copy of this directory. The hatch calculations import the model from ../data/hatch_corner. The dependencies are listed there. The first two commands check recorded responses and geometry.

    python verify.py tables
    python joint_verification/check_model.py
    python cargo_geometry.py
    python hatch_ks_sensitivity.py
    python constant_area/verify.py constant_area_recomputed.csv

The commands rebuild six verification tables, check the T-joint model, compute cargo clearance, compare stress aggregation parameters and check the derivative along a constant-area change of shape. The extended_path records include 621 locations on each coaming face. From extended_path run python extended.py 1 and python extended.py 2 to regenerate them.

## Independent check of the T-joint gradients

In `joint_verification`, run

    python check_t.py --workers 0
    python check_t.py --workers 2

The first command uses the original responses in `T_signed_responses.csv`. The second also assembles the shell model and solves all 30 perturbed problems independently using NumPy and SciPy. Use `--output` with a new filename outside the archive to save the comparison. The calculations were checked with Python 3.12, NumPy 1.26 and SciPy 1.13.

The row with sign zero gives the initial coefficients (48, −96, 96) mm, the original responses and the analytical gradients. The columns ending in g1, g2 and g3 correspond to the three coefficients in order. The other rows give a positive or negative change in one coefficient. The KS stress, compliance and volume are in MPa, N·mm and mm³. Their derivatives are per mm. Each difference uses the two equilibrium solutions for that perturbation, with the penalty coefficients recalculated. Errors are Euclidean norms of gradient differences divided by the norm of the analytical gradient. The step is in mm.

The original solver stored the displacement as the sum of two floating-point vectors. It corrected the linear solution using the residual evaluated from the shell and interface operators. The normalized force residual was below 10⁻¹⁰. The independent calculation uses the same analytical gradients for comparison. Only the forward responses are recomputed.

| Calculation | Assembly and equilibrium solution |
|---|---|
| original | Original archived responses at five step sizes |
| binary64 | Double precision throughout |
| binary64_matrix_decimal_solve | Assemble in double precision, then solve the rounded system in 34-digit arithmetic |
| decimal_matrix_binary64_solve | Assemble with 34 digits, then use a double-precision factorization and solve |
| decimal_matrix_refined | Correct the preceding solution once using the residual of the 34-digit system |
| decimal | Assemble and solve with 34 digits |

The intermediate controls recover stress with 34-digit coefficients and displacement arithmetic. The independent decimal calculation refines double-precision starting values for the quadrature nodes and calibration eigenvectors. At a step of 0.0025 mm the original KS and compliance gradient errors are 5.08 × 10⁻¹⁰ and 3.88 × 10⁻¹⁰. The independent decimal calculation gives 1.78 × 10⁻¹⁰ and 1.16 × 10⁻¹⁰. Pure double precision gives errors of order 10⁻⁶ at that step. Exact double-precision values depend on the linear algebra library. Subtraction of closely spaced responses magnifies round-off errors in both stiffness assembly and equilibrium solution.

## T and L joints


T_search_records.json lists each actual evaluation in chronological order within each search. Entries were extracted from the 237 recorded solver calls and checked against their SHA-256 digests. The two hash fields identify the original evaluation and solver output. The stored scalar responses, coefficients, evaluation type and right-hand-side counts are sufficient to reconstruct the totals without those files. Repeated requests served from the optimization cache do not count as new factorizations.

The analytic search used one starting assessment, 32 search evaluations and two final checks. The centered search used one starting assessment, 31 additional unperturbed evaluations, 168 perturbations and two final checks. The first unperturbed point could be reused for the centered search. The finite difference step was 0.0025 mm in each of three design coefficients. For both searches, the extra stress adjoint used a dimensional aggregation parameter of 0.2 per MPa and three direct sensitivity solves checked the component derivatives. Final optimality checks refer to the objective with aggregation parameter 1 per MPa. The effective external force remains fixed.

L_calibration.json gives two-sided trace calibration and central difference errors at the straight and curved edges. The receiving panel uses the lower half of its original parameter domain. Both patches use the global x direction to define the local frame. The free coefficients on the two sides have dimensions 36 and 24. For both connection types the implementation divides the shared parameter interval at 0.5 and uses 16 Gauss points on each half. Signed endpoint forces enter the consistency work. In the calibration norm, endpoint power is distributed to the Gauss points through their degree-15 cardinal polynomials. Jump penalties are integrated at the Gauss points. This differs from using separate weighted endpoint entries for the norm and penalty.
