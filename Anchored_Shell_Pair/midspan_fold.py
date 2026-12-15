"""Fold angle at fixed level-2 joint profiles for the two extensions in Eqs. (41)-(43)."""
import csv
import json
import math
from pathlib import Path
import argparse


def midspan_angle(p, derivative):
    # At q = 1/2, v = 0, the longitudinal tangent is common to both shells.
    height_change = 3 * (p[0] + p[1]) / 8
    slope = 0.75 * (p[1] - p[0]) / 600
    line_factor = math.hypot(1, slope)
    transverse_a = (8 - 3 * height_change) / (-220)
    transverse_b = (252 + derivative * height_change) / 160
    return math.degrees(math.atan2(transverse_b, line_factor) -
                        math.atan2(transverse_a, line_factor))


def run(folder):
    for curve, file in (("minimum", "opt_C_1.json"), ("quadratic", "quadratic_opt_C_1.json")):
        p = json.loads((folder / file).read_text(encoding="utf-8-sig"))["final"]["beta_mm"]
        for mode, derivative in (("minimum", -4.6), ("quadratic", -4.0)):
            yield curve, *p, mode, derivative, midspan_angle(p, derivative)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--output", type=Path, default=Path("midspan_fold_recomputed.csv"))
    args = parser.parse_args()
    with args.output.open("w", encoding="utf-8", newline="") as file:
        w = csv.writer(file)
        w.writerow(["level_2_profile", "p1_mm", "p2_mm", "extension_B", "wB_prime_at_zero",
                    "fold_angle_deg_at_q_0.5"])
        w.writerows(run(args.input))
