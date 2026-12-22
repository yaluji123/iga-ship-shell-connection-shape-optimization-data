# Projection derivative and junction stresses

The derivative comparison uses the initial shape and the 200 mm matched adjoint
endpoint on the published 1,328 unknown hatch model. All derivative variants share
the same equilibrium and adjoints at each contour. The bulk stiffness derivative
is retained in all arms. The changed terms are the implicit variation of the
projection coefficients in stress recovery, in deck traction including its effect
on penalty calibration, or in both. The reference differences assemble and
recalibrate both perturbed configurations. The coefficient order is beta_x,
beta_y, gamma_x, gamma_y. The response order is KS (MPa) and reaction (N).

The nodal results use the same five shapes and two meshes as Table 7.
For the deck, first average the two stress values at a common node and then
take the maximum over the shared nodes. For the coaming, take the largest
face value over the same nodes at deck elevation. Element nodal von Mises
values are averaged within each member before these operations. The two measures
remain distinct from the path samples. The compressed coaming array contains
the two root face values and node labels for every case. The deck values are
in the existing fixed distance directory.

From this directory in a working copy:

    python -B check_projection_derivatives.py --hatch-root .. --output projection_replay.json
    python -B check_junction_peaks.py --hatch-root .. --coaming-root-fields coaming_root_nodal_faces.npz --output peaks_replay.csv

The projection script uses NumPy, SciPy, threadpoolctl and the hatch model
dependencies specified in the [parent README](../README.md). The first command
recomputes the derivatives and fresh equilibria. The second uses the stored
finite element stress values. The plotting command for Figure 11 is in the main README.

The search records retain the source checksum at the time of computation. The distributed Fukuda reference script separates the two vertex labels of edge A-I in the citation. The verification script checks the updated checksum for that source and the original checksums for the remaining sources.
