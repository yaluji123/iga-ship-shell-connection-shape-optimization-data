# Biaxially loaded hole benchmark

The example is Section 5.1 of the manuscript. It matches the positive-stress, fixed-hole-area, minimum-compliance problem of [Bandara, Rüberg and Cirak (2016), Section 5.1.2](https://doi.org/10.1016/j.cma.2015.11.015). The independent finite element implementation is a separate code.

## Problem definition

- The full square width is L. The initial circular hole diameter is D = 1 and the hole area is π/4 throughout the search. The model is in plane strain, with E = 100 and ν = 0.4, and unit thickness.
- Positive outer-edge traction magnitudes are σyy = 1 and σxx = α. The hole is traction-free. The quarter plate is symmetric along the two coordinate axes. The first quadrant is partitioned on the diagonal ray, which keeps the square corner exact.
- The hole is described by a normalized log-radius series with the five coefficients of cos(2mφ), with m = 1,…,5 and φ measured from the horizontal axis. The exponential factor is scaled by the area integral. The bounds are ±0.65 for the first mode and ±0.18 for every other mode.
- The two plate widths are 4 and 7, and the two traction ratios are 0.50 and 0.70. The ellipse for the infinite-domain limit has ratio rₓ/rᵧ = α. The finite-plate optima are compared to that limit and the approximate trace values reported in the article. The latter come from Fig. 17 for L/D = 4 (cell size 1/100) and Fig. 16 for L/D = 7 (cell size 1/25). The source article does not tabulate compliance for this benchmark. See [Cherkaev et al. (1998), Section 3](https://doi.org/10.1016/S0020-7683(97)00214-X) for the optimal infinite-plate cavity shape.

## Reproduce Table 4 and Figure 8

The four rows of same_resolution_compliance.csv link each IGA record to its independent Q2 calculation. Grid counts in the last two columns of the mesh description refer to the radial and total angular element counts in a quadrant. The Q2 command uses half the total angular count for --na. The archive stores the final grid for each case. Use a separate working copy for new calculations.

    python compare_numeric.py

This command re-evaluates both optimized contours on each case's Q2 mesh. For example, to repeat the first pair of optimizations, run

    python numerical/hole_benchmark.py output_IGA.json --length 4 --alpha 0.50 --spans 30 24
    python independent_q2.py output_FE.json --length 4 --alpha 0.50 --nr 24 --na 16

The other IGA grids are 30 × 24 for L/D = 4 and α = 0.70, 20 × 18 for L/D = 7 and α = 0.50, and 18 × 16 for L/D = 7 and α = 0.70. Add --ftol 1e-12 only for the last case. The other three use the default 4e-15. The file contours.csv supplies the plotted coordinates.
