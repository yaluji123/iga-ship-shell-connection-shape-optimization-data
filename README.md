# Replication data for Isogeometric shape optimization of shell connections using a shared spline curve

Yuheng Ji, Yao Wang, Qingcai Wu, Anqing Ben, Deyu Wang and Chuntong Li

[GitHub release v1.8.0](https://github.com/yaluji123/iga-ship-shell-connection-shape-optimization-data/releases/tag/v1.8.0) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.24490793)

This release contains the calculations for the main figures and tables, Supplementary Tables S1–S6 and Figure S1. The [earlier collection](https://doi.org/10.5281/zenodo.25115107) predates the projected rotational penalty study. Use this release for the sampling and clearance comparisons.

## File verification

Extract the archive, open a terminal at the directory containing this README and run python verify_data.py. The manifest covers all 394 files other than SHA256SUMS.txt itself. Run computational scripts only in a separate working copy.

## Study map

| Manuscript | Directory and evidence |
|---|---|
| Sections 4.1–4.4, Figs. 1–4, Tables 1–2 | data/ has the manufactured fields and joint checks. Joint_and_Hatch_Verification/ supplements these records with the T-joint evaluation history, L-joint calibration and Fig. 2 data. |
| Section 4.5, Fig. 5, Table 3 | Anchored_Shell_Pair/ includes both surface extensions, four optimizations, centred gradient checks and three conforming FE meshes. |
| Section 5.1, Fig. 6, Table 4 | Biaxial_Hole_Replication_Data/ gives the projected IGA and independent Q2 finite element searches. |
| Section 5.2, Fig. 7, Tables 5–6 | Groin_Vault_Replication_Data/ contains the four integration-point searches and the fixed-station search, per-load gauge tests, two auxiliary searches with adjustable prestrain and the independent FE checks. |
| Section 5.3, Fig. 8, Tables 7–8 | data/hatch_corner/ includes earlier model inputs and results. Joint_and_Hatch_Verification/extended_path/ adds postprocessing on the full corner and parts of both adjacent straight edges. |

Each case has its own README. The underlying source program is included for the new coupled-shell and vault calculations. Some older cases contain recorded responses from a compiled solver, not the compiled solver itself.

The baseline shell and hatch records originate from https://doi.org/10.5281/zenodo.24770547. That identifier applies only to the earlier release. The present collection contains the records relevant to the listed cases and the four current supplements. File names within baseline scripts were kept to preserve reproducibility. The rights notice in data/LICENSE identifies the six authors of the current manuscript for this collection. Rights for third-party materials remain with their respective owners.

The groin searches use a quadratic projection in the rotational penalty at each folded edge. The 16 load comparisons include the original unprojected control, common sampling locations, bearing stress windows and bending energy under alternating pressures. The stress envelope falls, but the peak at uniform low pressure increases. Refer to Groin_Vault_Replication_Data/README.md for the load order, reference profiles and sign conventions.

For the non-coplanar shell pair, the position of the interior attachment is fixed, but the normal may rotate. The compliance comparison distinguishes changes to the joint profile from changes in its extension. The orientation checks compare a reversed parameter with the original physical model.

The hatch comparison counts forward equilibrium solves. The 8 and 64 solves do not measure wall-clock speedup. Independent FE comparisons and the postprocessing of extended paths use different sampling definitions, as indicated in their data directories.

## Supplementary material

| Item | Files within the archive |
|---|---|
| Tables S1 and S2 | Groin_Vault_Replication_Data/diagnostics/ contains the matched load comparisons and the fixed-profile penalty controls. |
| Tables S3 and S4 | Groin_Vault_Replication_Data/common_search/ includes the fixed-station search, gradient checks and independent finite element evaluations. |
| Table S5 | Groin_Vault_Replication_Data/sampling/ contains the grading comparison and load-specific results. |
| Table S6 and Figure S1 | Joint_and_Hatch_Verification/ contains cargo_geometry.csv, path_comparison.csv, the figure files and the geometry and plotting scripts. |

## Additional stress sampling comparison

The groin vault files include the seven profiles in Tables S3 and S4, matched stress recovery locations, a separate optimization on fixed plan stations, comparisons across three independent FE grids and a load-by-load check. See Groin_Vault_Replication_Data/common_search/ and the reproduction instructions in the vault README. The public baseline record is separate from the accompanying analyses.

## Station sensitivity and hatch geometry

See Groin_Vault_Replication_Data/sampling for Table S5, including load-specific responses and six-candidate rankings. See Joint_and_Hatch_Verification/cargo_geometry.csv and path_comparison.csv for Table S6 and Figure S1. The fixed-distance response file is also included in the hatch supplement. The four supplementary directories correspond to the accompanying study files.
