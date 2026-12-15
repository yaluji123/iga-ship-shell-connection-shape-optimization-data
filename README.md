# Replication data for Isogeometric shape optimization of coupling interfaces between non-coplanar shells

Yuheng Ji, Yao Wang, Qingcai Wu, Anqing Ben, Deyu Wang and Chuntong Li

This release contains model inputs, numerical results and verification scripts for the article. It includes the groin vault energy comparisons, the constant-area hatch sensitivity test and stress profiles for the shell connections. Some benchmarks provide model inputs and recorded responses without a compiled structural solver. See LICENSE for terms of use.

Cite the [Zenodo record for the release used](https://doi.org/10.5281/zenodo.24490793). The link resolves to the latest version of the collection. The [GitHub release](https://github.com/yaluji123/iga-ship-shell-connection-shape-optimization-data/releases/tag/v1.10.0) identifies this snapshot.

## Checking the files

Run python verify_data.py from this directory after extraction. SHA256SUMS.txt covers all files except itself. Use a separate working copy for numerical calculations. Python, NumPy and SciPy are used for the shell analyses. The model-specific instructions describe optional finite element and plotting requirements.

## Article figures and results

The [article map and plotting commands](ARTICLE_MAP.md) link the current figure and equation numbers to the calculation records. See article_figures for the method diagrams and example plots. Identifiers in the archived raw outputs are retained for traceability.

## Study map

| Location in article | Files |
|---|---|
| Sections 4.1 to 4.4 | data and Joint_and_Hatch_Verification contain shell and joint benchmarks, exact fields, gradient checks and individual response records. |
| Section 4.5 | Anchored_Shell_Pair contains the prescribed attachment, two surface extensions, independent FE results and joint angle measurements. |
| Section 5.1 | Biaxial_Hole_Replication_Data contains the plate geometry and independent optimization of a hole of fixed area. |
| Section 5.2 | Groin_Vault_Replication_Data/common_search contains the optimization at fixed plan stations. Use results/fe_reference.json as the FE reference, common_search/fe_6x4.json for the stress-optimized design, and the plotting instructions in ARTICLE_MAP.md for Figure 9. |
| Section 5.3 | data/hatch_corner contains the hatch models and matched searches. Joint_and_Hatch_Verification contains stress paths, nodal peaks, cargo clearance and the constant-area sensitivity test. |
| Additional calculations | response_checks contains comparison data and calculation notes. Groin_Vault_Replication_Data/energy_reference contains the energy reconstruction. These are separate from the main stress search. |

Data for each model are retained at their native precision. Historical script filenames and diagnostic plots use their own numbering. Use the study map above to identify the quantities in the article.
