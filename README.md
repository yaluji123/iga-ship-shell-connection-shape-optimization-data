# Replication data for Isogeometric shape optimization of shell connections using a shared spline curve

Yuheng Ji, Yao Wang, Qingcai Wu, Anqing Ben, Deyu Wang and Chuntong Li

[Download this release](https://github.com/yaluji123/iga-ship-shell-connection-shape-optimization-data/releases/tag/v1.7.0) · [Zenodo record for all versions](https://doi.org/10.5281/zenodo.24490793)

## Study map

| Manuscript | Directory and evidence |
|---|---|
| Sections 4.1–4.4, Figs. 1–4, Tables 1–2 | data/ has the manufactured fields and joint checks. Joint_and_Hatch_Verification/ supplements these records with the T-joint evaluation history, L-joint calibration and Fig. 2 data. |
| Section 4.5, Fig. 5, Table 3 | Anchored_Shell_Pair/ includes both surface extensions, four optimizations, centred gradient checks and three conforming FE meshes. |
| Section 5.1, Fig. 6, Table 4 | Biaxial_Hole_Replication_Data/ gives the projected IGA and independent Q2 finite element searches. |
| Section 5.2, Fig. 7, Tables 5–6 | Groin_Vault_Replication_Data/ contains the four matched minimum-stress searches, per-load gauge tests, two auxiliary searches with adjustable prestrain and the independent FE checks. |
| Section 5.3, Fig. 8, Tables 7–8 | data/hatch_corner/ includes earlier model inputs and results. Joint_and_Hatch_Verification/extended_path/ adds postprocessing on the full corner and parts of both adjacent straight edges. |

Each case has its own README. Run computational scripts in a separate working copy. Use python verify_data.py to check the archive without running a solver. The underlying source program is included for the new coupled-shell and vault calculations. Some older cases contain recorded responses from a compiled solver, not the compiled solver itself.

The baseline shell and hatch records originate from https://doi.org/10.5281/zenodo.24770547. That identifier applies only to the earlier release. The present collection contains the records relevant to the listed cases and the four current supplements. File names within baseline scripts were kept to preserve reproducibility. The rights notice in data/LICENSE identifies the six authors of the current manuscript for this collection. Rights for third-party materials remain with their respective owners.

The groin comparisons use a bearing that can rotate about the vertical axis. The four paired searches cover two meshes and two endpoint weighting rules with the same tie prestrain and normalized objective. The archive includes paired gradient tests, individual-load checks and area-weighted stress measures. Refer to Groin_Vault_Replication_Data/README.md for file names and interpretation. A positive reduction indicates an improvement relative to the reference computed on the same mesh. At a 200 mm sampling radius the maximum regional mean increases even though the local maximum decreases in the independent FE checks.

For the non-coplanar shell pair, the position of the interior attachment is fixed, but the normal may rotate. The compliance comparison distinguishes changes to the joint profile from changes in its extension. The orientation checks compare a reversed parameter with the original physical model.

The hatch comparison counts forward equilibrium solves. The 8 and 64 solves do not measure wall-clock speedup. Independent FE comparisons and the postprocessing of extended paths use different sampling definitions, as indicated in their data directories.
