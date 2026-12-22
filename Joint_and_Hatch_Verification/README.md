# Joint and hatch verification

Work in a copy of this directory. The hatch calculations import the model from ../data/hatch_corner. The dependencies are listed there. The first two commands check recorded responses and geometry.

    python verify.py tables
    python joint_verification/check_model.py
    python cargo_geometry.py
    python hatch_ks_sensitivity.py
    python constant_area/verify.py constant_area_recomputed.csv

The commands rebuild six verification tables, check the T-joint model, compute cargo clearance, compare stress aggregation parameters and check the derivative along a constant-area change of shape. The extended_path records include 621 locations on each coaming face. From extended_path run python extended.py 1 and python extended.py 2 to regenerate them.

## T and L joints


T_search_records.json lists each actual evaluation in chronological order within each search. Entries were extracted from the 237 recorded solver calls and checked against their SHA-256 digests. The two hash fields identify the original evaluation and solver output. The stored scalar responses, coefficients, evaluation type and right-hand-side counts are sufficient to reconstruct the totals without those files. Repeated requests served from the optimization cache do not count as new factorizations.

The analytic search used one starting assessment, 32 search evaluations and two final checks. The centered search used one starting assessment, 31 additional unperturbed evaluations, 168 perturbations and two final checks. The first unperturbed point could be reused for the centered search. The finite difference step was 0.0025 mm in each of three design coefficients. For both searches, the extra stress adjoint used a dimensional aggregation parameter of 0.2 per MPa and three direct sensitivity solves checked the component derivatives. Final optimality checks refer to the objective with aggregation parameter 1 per MPa. The effective external force remains fixed.

L_calibration.json gives two-sided trace calibration and central difference errors at the straight and curved edges. The receiving panel uses the lower half of its original parameter domain. Both patches use the global x direction to define the local frame. The free coefficients on the two sides have dimensions 36 and 24. For both connection types the implementation divides the shared parameter interval at 0.5 and uses 16 Gauss points on each half. Signed endpoint forces enter the consistency work. In the calibration norm, endpoint power is distributed to the Gauss points through their degree-15 cardinal polynomials. Jump penalties are integrated at the Gauss points. This differs from using separate weighted endpoint entries for the norm and penalty.
