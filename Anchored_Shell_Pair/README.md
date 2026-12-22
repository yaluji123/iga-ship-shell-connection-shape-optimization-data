# Shape optimization of two non-coplanar shells with a fixed attachment

## Files and units

These scripts and numerical records reproduce the shell pair in Section 4.5 and Figure 7. Lengths are in mm, forces in N, stresses in MPa and compliance in N·mm. Calculations use NumPy and SciPy, the finite element check uses OpenSeesPy, and the optional plot uses Matplotlib and Times New Roman. See software.json. On Windows, OPENSEES_PYTHON_DIR can be set to the directory containing the extracted openseespywin package.

Minimum-norm runs have no prefix. The quadratic_ prefix denotes an alternative transverse extension on B. The same scripts handle both. File suffixes 0 and 1 refer to optimization mesh levels 1 and 2. Keys 0, 1, 2 in the cross_iga files denote evaluation levels 1, 2, 3. fe_40, fe_80 and fe_120 use 40, 80 and 120 elements along the joint. The variable beta_mm in the scripts denotes the pair (p1,p2). The maximum displacement entry max_u_mm in solver records refers to control coefficients.

## Reproduction in a working copy

Rebuild the verification tables (shape_solutions, gradient_checks, interface_checks and common_checks) from the archived responses.

    python verify_pair.py

To reproduce the complete study, use the following commands in order from an extracted working copy. They overwrite results in that copy. Use one BLAS thread. Do not mix additional trial optimizations into this working directory. Changes in numerical libraries may slightly affect the stopping point.

    python search_joint.py --mesh 0 --extension minimum
    python search_joint.py --mesh 1 --extension minimum
    python search_joint.py --mesh 0 --extension quadratic
    python search_joint.py --mesh 1 --extension quadratic
    python search_joint.py --cross --extension minimum
    python search_joint.py --cross --extension quadratic
    python fe_check.py minimum
    python fe_check.py quadratic
    python cross_profile.py
    python orientation.py
    python geometry_checks.py
    python line_sampling.py
    python verify_pair.py
    python plot_pair.py --out figure

The four independently optimized designs, positive and negative perturbation responses, adjoints and histories are in the four opt_C files. geometry_checks.json and shape_solutions.csv document the geometric consequences. common_checks.csv combines both solvers, all grid levels and the two optimized profiles for each extension. Rows marked cross impose the other extension's level 2 profile on this surface map. fixed_profile_cross.csv isolates the effect of changing the surface away from each prescribed level 2 joint. orientation.json, interface_checks.csv and line_sampling.csv concern reparameterization, work, equilibrium and step sensitivity. The plotting command exports the Figure 7 coordinates to figure/. The files in this archive retain full numerical precision.

## Geometry, constraints and orientation

The shared cubic edge is at v=0. The initial transverse coefficients on A and B are independent of the displacement grids. Both shell outer edges v=1 retain their geometry. The interior attachment on B at v=1/3 also retains its position. For a unit change of elevation of the joint, the cubic Bernstein coefficients on A are (1,0,0,0). Equation (6) gives (1,−8/15,−4/15,0) on B in the minimum coefficient norm construction. The second rule uses (1−v)(1−3v), equivalently (1,−1/3,−2/3,0), in the same basis. Neither rule fixes the normal at the attachment. Figure 7(c) uses the same joint coefficients from the level 2 minimum-norm search and the midspan station q=0.5. The unconstrained line and insertion comparison in this panel are geometric checks only. The maximum unconstrained drift is computed along the entire attachment.

geometry_checks.py inserts a single knot at v=0.5. Exact transfer of the original extension retains the entire surface. Recomputing the minimum coefficient norm extension in the enlarged space preserves the same joint, outer edge and interior line, but changes the interior. The stored height difference of 2.757 mm at v=0.5 is the maximum over q on this line for the original level 2 minimum-norm coefficients.

In the equilibrium problem all translations are zero at v=1/3 and v=1 on B. Rotations are free. The outer edge of A carries a load of −0.45(0.7+0.6q) N per mm of projected x length along z. Thickness is 8 mm, modulus 210000 MPa and Poisson ratio 0.30. The first local axis is the normalized first covariant tangent. The skew Nitsche formulation uses the physical length of each segment on the combined knot partition for its two endpoint entries. The positive energy subspace uses the relative cutoff 1e−11 after diagonal scaling. The interior line force operator uses a fourth-order centred difference of the local fields at shifts ±h and ±2h with h=2e−4/(n+1) for n parametric knot spans. Endpoint entries approach the ends from within each segment with offset 1e−10. line_sampling.py varies these parameters on level 2 at the initial and both selected geometries.

## Optimization and checks

The two unitless variables are x=(p1,p2)/36 with a unit Euclidean norm bound. The 36 mm radius is a prescribed numerical design budget. Both searches start from x=0. The scaled objective is 10(C/C0−1), with SLSQP ftol 1e−9. The inequality margins are 1−xᵀx, 1−KS/KS0 and 1−area/area0. The initial values refer to the same search mesh. The area and stress margins are positive at all reported optima. Only the norm limit is active. A scaled margin below 1e−6 is treated as active for the nonnegative multiplier fit. The separate stationarity metric is the Euclidean norm of the scaled Lagrangian gradient. shape_solutions.csv also gives it for the normalized objective without the factor of ten. No claim of global optimality is made.

The discrete adjoint uses centred perturbations of the reassembled operators at fixed displacement coefficients, with a step of 0.002 mm. The area derivative is taken by centred differences. Each gradient is compared with fully re-solved differences at 0.08, 0.04, 0.02 and 0.01 mm per coefficient at the initial state, coefficient midpoint and endpoint. Rows of the saved plus and minus arrays are compliance, aggregate stress and area, and columns correspond to p1,p2. Relative errors use the Euclidean norm of the re-solved difference. The error levels should not be interpreted as asymptotic convergence rates. The 401 positions in shape_diag supplement the Bernstein residual tests along the complete constrained lines.

The matching independent FE grids use 2000, 8000 and 18000 ShellMITC4 elements. Their coordinates come from explicit polynomials without an IGA import in fe_check.py. Each formulation evaluates both faces at v=0.1 on 17 stations from q=0.10 to 0.90 on each shell. The FE calculation averages the von Mises stresses at the four Gauss points in each of the four neighbouring elements on a given face before aggregation. The aggregate uses all 68 values with coefficient 0.5 per MPa. Face order can differ across models because of orientation. Peak and sample changes in common_checks.csv use each model's own face order and its corresponding reference. The two-sided aggregates and compliance are comparable across formulations. Section 4.5 uses the level 2 profiles on all three evaluation levels.

## Reversal and equilibrium

For the reverse test, shell B is described by the parameter 1−q with its first and mixed derivatives transformed accordingly. The second patch's endpoint twisting-force operator is converted once to the common orientation before multiplication by the common endpoint signs. The interior derivative remains in the local parameter. To compare full matrices and physical fields we permute the B coefficients and swap its face labels. The control labelled omission deliberately disables only this orientation correction during a test assembly. The virtual displacement jump (0.3+q, 0.2−0.6q, 1−0.4q) mm weights the signed endpoint contributions of the original equilibrium state in both parameterizations. Nine checks cover the common initial state and the two level 2 designs on each grid.

Six rigid translation and rotation tests on each shell extract the wrench associated with the complete assembled interface matrix, including consistency work, penalty and endpoint terms. The applied force is (0,0,−270) N and its moment about the origin is (59400,89100,0) N·mm. With interface contributions on the left side of equilibrium, the shell A interface wrench equals the applied wrench and the shell B contribution is opposite. The relative force and moment errors use the larger of the two residual norms divided by the norm of the corresponding applied vector. Separately, the recorded RMS moment per unit length is a weighted consistency flux diagnostic, excluding the penalty.

## Midspan section in Figure 7(c)

The plotted section fixes q = 0.5 and varies v across shell B. Multiplying the change in the transverse extension by the midspan joint displacement of 18.94029 mm gives a maximum elevation difference of 3.46851 mm near v = 0.63141 after knot insertion and refitting. The entry inserted_refit_at_half_mm in geometry_checks.json fixes v = 0.5 instead and takes the maximum along q. It describes a different section.
