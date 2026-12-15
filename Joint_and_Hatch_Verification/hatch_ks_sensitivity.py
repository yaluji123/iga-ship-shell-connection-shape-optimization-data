"""Sensitivity of Eq. (32) for the fixed FE contours in Table 7."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp


ROOT = Path(__file__).resolve().parent
STRESS = ("deck_vm_MPa", "coaming_face_1_vm_MPa", "coaming_face_2_vm_MPa")
MESH = (32.5, 16.25)
RHO = (0.1, 0.25, 0.5, 1, 2, 4, 8, 20, float("inf"))


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def key(row):
    return float(row["corner_target_size_mm"]), row["shape"]


def aggregate(stress, rho):
    """For infinite rho use the limiting value, the largest stress sample."""
    if np.isinf(rho):
        return max(stress)
    return logsumexp(rho * stress) / rho


def load_fields(directory):
    groups = {}
    for row in read(directory / "stress_profiles.csv"):
        groups.setdefault(key(row), []).append(row)
    fields = {}
    for identifier, group in groups.items():
        group.sort(key=lambda r: int(r["station_1based"]))
        if [int(r["station_1based"]) for r in group] != list(range(1, 42)):
            raise ValueError(f"Stations missing or repeated in {identifier}")
        q = [float(r["q"]) for r in group]
        np.testing.assert_allclose(q, np.linspace(0.025, 0.975, 41), atol=1e-12, rtol=0)
        fields[identifier] = np.asarray([float(r[k]) for r in group for k in STRESS])
    reference = read(directory / "path_responses.csv")
    if len(reference) != 10 or len(fields) != 10 or {key(r) for r in reference} != set(fields):
        raise ValueError("Expected five fixed contours on each of two FE meshes")
    for r in reference:
        ks = aggregate(fields[key(r)], 0.5)
        np.testing.assert_allclose(ks, float(r["ks_MPa"]), atol=1e-10, rtol=0)
    return fields


def compare(fields):
    for mesh in MESH:
        for limit in (100, 200):
            axis, local = (fields[mesh, f"{name}_{limit}"] for name in ("axis", "local"))

            def difference(rho):
                return aggregate(local, rho) - aggregate(axis, rho)

            grid = np.geomspace(0.01, 50, 151)
            roots = [brentq(difference, x, y) for x, y in zip(grid[:-1], grid[1:])
                     if difference(x) * difference(y) < 0]
            for rho in RHO:
                a = aggregate(axis, rho)
                b = aggregate(local, rho)
                yield mesh, limit, rho, a, b, b - a, roots[0] if roots else ""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "hatch_verification")
    parser.add_argument("--output", type=Path, default=Path("hatch_ks_recomputed.csv"))
    args = parser.parse_args()
    records = list(compare(load_fields(args.input)))
    with args.output.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["mesh_mm", "limit_mm", "rho_per_MPa", "KS_axis_MPa",
                         "KS_local_MPa", "local_minus_axis_MPa",
                         "first_crossing_in_scanned_interval"])
        writer.writerows(records)
    print(f"Checked 10 reported KS values and wrote {len(records)} comparisons.")
