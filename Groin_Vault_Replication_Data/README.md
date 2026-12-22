# Groin vault with four non-coplanar shell panels

The geometry, supports and quadrant pressures follow Hawkins et al. (2019), Section 3.2, https://doi.org/10.1016/j.istruc.2018.10.006. The effective tie diameter is 14.1 mm. The reference profile has a = 0.385, b = 0.326 and tie prestrain 0.56 mm/m. Each mask gives the pressures on the southeast, northeast, northwest and southwest quadrants in order. The low and high values are 3.75 and 10.31 kN/m². The arrays run from 0000 to 1111.

Use a working copy of this directory and the versions in software.json. On Windows, OPENSEES_PYTHON_DIR may point to the directory containing openseespywin. The commands write results into the indicated directories. Run with a single BLAS thread.

## Bending energy and profile comparison

    python profile_fe.py reference --out results
    python energy_only.py 4 envelope --out energy_reference
    python validate_design.py energy_reference
    python branch_check.py energy_reference

The envelope integrates the largest bending energy density over the 16 pressure patterns at each point. The continuous solution initializes a search over 26 neighbours. The two profile coefficients vary in increments of 0.001 and prestrain in increments of 0.01 mm/m. Compare the discrete solution (0.385, 0.330, 0.55) with the reference using discrete_profile.csv and the three lattice_fe files under energy_reference. Each design uses its own prestrain.

## Stress optimization and sampling

    python matched_search.py
    python verify_matched.py
    python profile_fe.py 6x4 --out common_search
    python rank_evaluation.py --out common_search

Starting from the reference profile, minimize the maximum sampled von Mises stress with tie prestrain fixed at 0.56 mm/m. The bending constraint limits the largest of 16 whole-vault energy integrals to 99% of the reference maximum. This operation integrates each load case before taking the maximum.

Table 5 uses common_search/search_6x4.json. Table 6 compares results/fe_reference.json with common_search/fe_6x4.json on matching grids. The two station files in common_search compare native integration points with 32,768 fixed plan locations for the same 12 × 8 displacement solutions. Stresses are linear elastic and exclude the rigid bearings.
