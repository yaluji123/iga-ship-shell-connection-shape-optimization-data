# Biaxially loaded hole benchmark

The example is Section 5.1 of the manuscript. It matches the positive-stress, fixed-hole-area, minimum-compliance problem of [Bandara, Rüberg and Cirak (2016), Section 5.1.2](https://doi.org/10.1016/j.cma.2015.11.015). The independent finite element implementation is a separate code.

## Problem definition

- The full square width is L. The initial circular hole diameter is D = 1 and the hole area is π/4 throughout the search. The model is in plane strain, with E = 100 and ν = 0.4, and unit thickness.
- Positive outer-edge traction magnitudes are σyy = 1 and σxx = α. The hole is traction-free. The quarter plate is symmetric along the two coordinate axes. The first quadrant is partitioned on the diagonal ray, which keeps the square corner exact.
- The hole is described by a normalized log-radius series with the five coefficients of cos(2mφ), with m = 1,…,5 and φ measured from the horizontal axis. The exponential factor is scaled by the area integral. The bounds are ±0.65 for the first mode and ±0.18 for every other mode.
- The two plate widths are 4 and 7, and the two traction ratios are 0.50 and 0.70. The ellipse for the infinite-domain limit has ratio rₓ/rᵧ = α. The finite-plate optima are compared to that limit and the approximate trace values reported in the article. The latter come from Fig. 17 for L/D = 4 (cell size 1/100) and Fig. 16 for L/D = 7 (cell size 1/25). The source article does not tabulate compliance for this benchmark. See [Cherkaev et al. (1998), Section 3](https://doi.org/10.1016/S0020-7683(97)00214-X) for the optimal infinite-plate cavity shape.

## Reproduce

Use Python 3 with NumPy and SciPy. The optional figure script also uses Matplotlib.

Run the projected IGA membrane solution and adjoint search using the dimensions and per-chart span counts in benchmark_summary.json. For example, an IGA refinement at L/D = 4 and α = 0.50 runs as follows.

    python numerical/hole_benchmark.py output_IGA.json --length 4 --alpha 0.50 --spans 20 18

The L/D = 7 and α = 0.70 record in Table 4 uses 18 × 16 spans per chart and an SLSQP function tolerance of 10⁻¹². Both archived L/D = 7 records with 18 × 16 spans use this tolerance. Pass it explicitly because the default tolerance is 4 × 10⁻¹⁵.

    python numerical/hole_benchmark.py output_L7_a07_n18x16.json --length 7 --alpha 0.70 --spans 18 16 --ftol 1e-12
    python numerical/hole_benchmark.py output_L7_a05_n18x16.json --length 7 --alpha 0.50 --spans 18 16 --ftol 1e-12

For L/D = 7 and α = 0.50 the tabulated run is the 20 × 18 case, with the default function tolerance. For L/D = 4 both tabulated cases use 30 × 24 spans per chart. Original archive paths recorded in tables and JSON files use Windows separators. The solver and comparison scripts read relative paths on each platform.

Run the independent Q2 finite element optimization with the element counts listed in the summary. The first is radial and the second is the total angular count across the quadrant. The CLI expects half of the total angular count.

    python independent_q2.py output_FE.json --length 4 --alpha 0.50 --nr 24 --na 16

The packaged q2_final_*.json and numerical/verify_*.json contain initial and terminal compliance, shape coefficients and search records. Run python compare_numeric.py to reevaluate both optimized shapes with the independent finite element solver on the same resolution, fitting the mesh to each shape. same_resolution_compliance.csv records axis ratios and the compliance of each contour divided by that of the circle on the same resolution. benchmark_summary.json supplies the rounded values printed in the manuscript.

Table 4 reports horizontal-to-vertical intercept ratios and compliance re-evaluated using an independent finite element mesh of the same resolution for both shapes. The last two columns are normalized by the circular-hole compliance. For Figure 8 use article_figures/make_plots.py from the archive root as described in ARTICLE_MAP.md. The following optional command replays the earlier hole-only layout.

    python figure6.py figure_out figure_vectors.json

The data in fig6/Figure_06_contours.csv give the plotted coordinates normalized by the initial diameter. For identical typography use Times New Roman. The figure numbers in the cited article are those of Bandara et al.
