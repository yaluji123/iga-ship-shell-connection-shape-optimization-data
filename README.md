# Replication data for “A shape optimization method for coupling interfaces between non-coplanar shells using a shared spline curve and isogeometric analysis”

Yuheng Ji, Yao Wang, Qingcai Wu, Anqing Ben, Deyu Wang and Chuntong Li

The archive contains model definitions, numerical results and scripts for the shell connections studied in the article. See [LICENSE](LICENSE) for terms of use and [Zenodo](https://doi.org/10.5281/zenodo.24490793) for the collection. Cite the record corresponding to the data used.

## Verify the archive

Run the following command from the extracted directory before modifying any file. It uses only the Python 3 standard library.

    python verify_data.py

The script verifies SHA-256 checksums and calculates the main differences in compliance, elevation, bending energy and stress from the stored numerical records. It also checks the 16 vault pressure cases, the ten hatch cases, the constant-area comparison and the equilibrium solve counts. For new analyses use a separate working copy. Some scripts overwrite results. The T-joint gradient check also has a separate implementation in Python. The original compiled shell solver and proprietary finite element software are external to this archive.

## Models and records

| Article | Sources and use |
|---|---|
| Sections 2 and 3 | article_figures/method_figures.py draws the geometry constructions and the optimization procedure. |
| Section 4.1, Table 1 | [Parabolic shell](data/manufactured_shell/README.md). Use data/manufactured_shells.csv for timings. The reference checks include the stiffness kernel, energy and strain projection. |
| Sections 4.2–4.4, Table 2 | [T and L joints](Joint_and_Hatch_Verification/README.md). The [T-joint check](Joint_and_Hatch_Verification/joint_verification/check_t.py) compares analytical gradients with independent equilibrium solutions at five step sizes. For endpoint work run check_stability.py in data/forward_joint. See [fixed surfaces](data/joint_gradient/README.md) and [moving surfaces](data/moving_carriers_joint/README.md) for the gradient tests. |
| Sections 4.5 and 6.1, Table 3 | [Shell pair](Anchored_Shell_Pair/README.md). The four combinations of shell extension and prescribed edge are in fixed_profile_cross.csv. |
| Section 5.1, Table 4 | [Biaxially loaded plate](Biaxial_Hole_Replication_Data/README.md). Compare optimized contours on equal-resolution finite element meshes. |
| Sections 5.2 and 6.2, Tables 5 and 6 | [Groin vault](Groin_Vault_Replication_Data/README.md). The energy and stress optimizations start from different shapes. |
| Sections 5.3 and 6.2–6.3, Table 7 | [Deck opening and coaming](data/hatch_corner/README.md). The ten cases cover five shapes at two mesh sizes. See the [Table 7 results](data/hatch_corner/table7_responses.csv) and the [stress profiles for Figure 11(a,b)](data/hatch_corner/figure11_stress_profiles.csv). The sector area uses the coaming midsurface. Cargo clearance accounts for half the 12 mm thickness. |
| Section 5.3.3 | [Projection derivatives](data/hatch_corner/junction_and_projection/README.md) and the [constant-area check](Joint_and_Hatch_Verification/constant_area/verify.py). |
| Section 5.3.4, Table 8 | [Matched searches](data/hatch_corner/matched_search/README.md). Each count includes one final equilibrium check. The searches are separate from the Local 200 design in Table 7. |

## Recover the Abaqus inputs

With NumPy installed, run the following command to recover the input decks and shape metadata in a separate directory. The writer checks each mesh and each input deck against the archived checksums. For reanalysis in the model directories follow the hatch instructions.

    python data/hatch_corner/write_decks.py ../decks

## Recreate the plots

Use Python 3.12 with NumPy, SciPy, Matplotlib and Times New Roman. The scripts read stored results. The hatch models also use Gmsh, scikit-fem, meshio and threadpoolctl. The shell pair and vault instructions specify the OpenSeesPy version for new finite element analyses.

    python article_figures/method_figures.py ../plots
    python Joint_and_Hatch_Verification/shell_error_ratios/plot_shell_error_ratios.py data/manufactured_shells.csv ../plots
    python Anchored_Shell_Pair/plot_pair.py --out ../plots
    python article_figures/make_plots.py . ../plots
    python article_figures/plot_hatch_stresses.py ../plots

The commands cover Figures 1, 2, 4 and 7–11. The geometry and loading data describe the schematics in Figures 3, 5 and 6.
