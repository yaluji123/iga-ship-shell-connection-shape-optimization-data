"""Check file integrity and reproduce the main comparisons from stored values."""
from collections import defaultdict
import csv
from hashlib import sha256
import json
from math import exp, fsum, hypot, isclose, log
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def verify_files():
    lines = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf8").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        file = (ROOT / name).resolve()
        require(ROOT in file.parents and file.is_file(), name)
        require(sha256(file.read_bytes()).hexdigest() == digest, name)
    print("Verified", len(lines), "file checksums.")


def rows(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load(file):
    return json.loads(file.read_bytes())


def drop(before, after):
    return 100 * (1 - after / before)


def shell_checks():
    records = rows(ROOT / "Anchored_Shell_Pair/fixed_profile_cross.csv")
    for method in ("IGA", "FE"):
        C = {(r["extension_B"], r["joint_from_level_2_search"]): float(r["C_Nmm"])
             for r in records if r["level"] == "3" and r["method"] == method}
        for x in ("minimum", "quadratic"):
            require(abs(C[x, "minimum"] - C[x, "quadratic"]) < 0.005, method)
            require(round(C["minimum", x] - C["quadratic", x], 1) == 2.4, method)
    cases = rows(ROOT / "Biaxial_Hole_Replication_Data/same_resolution_compliance.csv")
    gap = max(abs(float(r["IGA_contour_C_over_C0"]) - float(r["FE_contour_C_over_C0"]))
              for r in cases)
    require(len(cases) == 4 and gap < 1e-9, "Hole comparison")
    print(f"Shell pair verified. Maximum normalized compliance difference for the hole: {gap:.3g}.")



def t_joint_gradients():
    """Check five difference steps against the original analytical gradients."""
    folder = ROOT / "Joint_and_Hatch_Verification/joint_verification"
    points = rows(folder / "T_signed_responses.csv")
    require(len(points) == 31, "T joint: expected one centre and 30 perturbations")
    centre = next(row for row in points if row["sign"] == "0")
    data = {(float(row["step_mm"]), int(row["component"]), int(row["sign"])): row for row in points}
    require(len(data) == len(points), "Repeated T-joint perturbation")
    archived = load(folder / "T_penalty_gradients.json")["responses"]
    trio = ("ks", "compliance", "volume")
    for h in (0.04, 0.02, 0.01, 0.005, 0.0025):
        errors = []
        for field in trio:
            g = [float(centre[f"{field}_g{j}"]) for j in (1, 2, 3)]
            if field in archived:
                require(g == archived[field]["full_gradient"], "Analytical T-joint gradient")
            diff = []
            for j in (1, 2, 3):
                lo, hi = [data[(h, j, s)] for s in (-1, 1)]
                for row, sign in ((lo, -1), (hi, 1)):
                    for i in (1, 2, 3):
                        key = f"beta{i}_mm"
                        expected = float(centre[key]) + (sign*h if i == j else 0)
                        require(float(row[key]) == expected, "Perturbed T-joint geometry")
                diff.append((float(hi[field])-float(lo[field]))/(2*h))
            error = hypot(*(x-y for x, y in zip(g, diff)))/hypot(*g)
            errors.append(error)
        require(max(errors) < 5e-8, "T-joint difference check")
    for e, target in zip(errors, (5.08e-10, 3.88e-10, 1.05e-11)):
        require(isclose(e, target, rel_tol=0.002), "T-joint errors at h = 0.0025 mm")
    print("T joint, relative errors at 0.0025 mm (KS, compliance, volume):",
          *[f"{e:.2e}" for e in errors])


def midspan_elevation():
    """Compare the two cubic splines on the plotted section q = 0.5."""
    pair = ROOT / "Anchored_Shell_Pair"
    p1, p2 = load(pair / "opt_C_1.json")["final"]["beta_mm"]
    z = 3*(p1+p2)/8
    rec = load(pair / "geometry_checks.json")
    knots = rec["inserted_knots"]
    delta = [a-b for a, b in zip(rec["recomputed_coefs"], rec["transported_coefs"])]

    def difference(v):
        active = 3 if v < 0.5 else 4
        work = delta[active-3:active+1]
        for r in range(1, 4):
            for k in range(3, r-1, -1):
                i = active+k-3
                a = (v-knots[i])/(knots[i+4-r]-knots[i])
                work[k] = (1-a)*work[k-1]+a*work[k]
        return z*abs(work[3])

    peak = max(difference(i/10000) for i in range(10001))
    require(round(peak, 2) == 3.47, "Figure 7(c) midspan elevation")
    print(f"Figure 7(c), maximum difference at midspan: {peak:.5f} mm.")


def vault_checks():
    vault = ROOT / "Groin_Vault_Replication_Data"
    archive = vault / "energy_reference"
    common = vault / "common_search"
    height = load(archive / "discrete.json")["delta_max_mm"]
    require(round(height, 2) == 0.38, "Groin elevation")
    search = load(common / "search_6x4.json")
    before, after = search["reference"], search["final"]
    require(after["bending_Nm"] <= 0.99 * before["bending_Nm"] + 1e-7, "Energy constraint")
    print(f"Groin difference {height:.4f} mm. IGA stresses {before['vm_MPa']:.2f} and {after['vm_MPa']:.2f} MPa.")
    ref = load(vault / "results/fe_reference.json")
    opt = load(common / "fe_6x4.json")
    require(ref["case_order"] == opt["case_order"], "Load sequence")
    require(ref["a_b"] == before["x"][:2] and opt["a_b"] == after["x"][:2], "Profiles")
    for n in ("16", "24", "32"):
        a, b = [r["mesh_results"][n]["0.56"] for r in (ref, opt)]
        lattice = load(archive / f"lattice_fe_{n}.json")
        deviation = abs(drop(a["pointwise_envelope_N_m"], lattice["pointwise_envelope_N_m"]))
        require(deviation < 0.05, "Bending energy envelope")
        u, v = a["energy_by_case_Nm"], b["energy_by_case_Nm"]
        p, q = a["peak_by_case_MPa"], b["peak_by_case_MPa"]
        require(len(u) == len(v) == len(p) == len(q) == 16, "Pressure combinations")
        require(max(v) <= 0.99 * max(u), "Whole-vault energy constraint")
        require(max(q) < max(p), "Maximum stress")
        print(f"FE grid {n}: energy envelope difference {deviation:.4f}%, maximum stress reduction {drop(max(p), max(q)):.2f}%.")
    require([i for i in range(16) if q[i] > p[i]] == [0], "Individual stress changes")
    for r in (a, b):
        x, y = r["max_von_mises"]["coordinate_mm"][:2]
        distance = hypot(abs(x-1000)-937.5, abs(y-1000)-937.5)
        print(f"Finest grid: peak at {distance:.1f} mm from the bearing, case 0000 stress {r['peak_by_case_MPa'][0]:.2f} MPa.")
    sites = [rows(common / f"station_{name}.csv") for name in ("reference", "matched")]
    for col in ("native_peak_MPa", "peak_MPa"):
        for table in sites:
            require({r["load"] for r in table} == {f"{i:04b}" for i in range(16)}, col)
        maxima = [max(float(r[col]) for r in table) for table in sites]
        print(f"12 x 8 grid, {col}: {drop(*maxima):.2f}% reduction.")


def hatch_checks():
    hatch = ROOT / "data/hatch_corner"
    samples = defaultdict(list)
    for r in rows(hatch / "figure11_stress_profiles.csv"):
        samples[r["shape"], r["corner_target_size_mm"]].append(r)
    results = {}
    for r in rows(hatch / "table7_responses.csv"):
        key = r["shape"], r["corner_target_size_mm"]
        group = samples[key]
        require(len(group) == 41 and len({x["station_1based"] for x in group}) == 41, key)
        deck = [float(x["deck_vm_MPa"]) for x in group]
        faces = [float(x[f"coaming_face_{i}_vm_MPa"]) for i in (1, 2) for x in group]
        peak = max(deck + faces)
        ks = peak + 2 * log(fsum(exp((s-peak)/2) for s in deck + faces))
        values = [max(deck), max(faces), ks]
        for col, value in zip(("deck_peak_MPa", "coaming_peak_MPa", "ks_MPa"), values):
            require(isclose(value, float(r[col]), abs_tol=1e-9, rel_tol=0), (key, col))
        results[key] = values
    require(len(results) == len(samples) == 10, "Hatch cases")
    reductions = [round(drop(x,y), 2) for x,y in zip(results["initial","16.25"], results["local_200","16.25"])]
    require(reductions == [9.75, 3.24, 6.58], "Hatch reductions")
    print("Hatch, fine mesh. Reductions in maximum sampled deck stress, maximum sampled coaming stress and KS (%):", *reductions)
    for r in rows(ROOT / "Joint_and_Hatch_Verification/constant_area/results.csv"):
        require(float(r["freeze_stress"]) < 0 < float(r["complete"]), "Projection sensitivity")
    solves = []
    for name in ("adjoint", "difference"):
        rec = load(hatch / f"matched_search/{name}_200mm.json")
        count = len(rec["physical_search_evaluation_history"])
        require(count == rec["search_equilibrium_solves"] and rec["verified_endpoint"], name)
        solves.append(count + 1)
    require(solves == [8, 64], "Equilibrium solve counts")
    print("Adjoint and central-difference solves including the endpoint check:", *solves)


if __name__ == "__main__":
    verify_files()
    shell_checks()
    midspan_elevation()
    t_joint_gradients()
    vault_checks()
    hatch_checks()
