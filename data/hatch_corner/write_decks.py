from pathlib import Path
import argparse
import csv
import hashlib
import json
import numpy as np


def _node_set(handle, name, labels):
    handle.write(f"*Nset,nset={name}\n")
    for start in range(0, len(labels), 12):
        handle.write(", ".join(str(x) for x in labels[start:start+12]) + "\n")


def write_input(file, coord, triangles, quads, deck_t=14.0, coaming_t=12.0,
                right=12960.0):
    """Write the longitudinal-displacement problem in mm, N and MPa."""
    with file.open("x", encoding="ascii", newline="\r\n") as f:
        f.write("*Heading\nCoamed hatch shape\n*Node\n")
        for n, (x,y,z) in enumerate(coord, 1):
            f.write(f"{n},{x:.14g},{y:.14g},{z:.14g}\n")
        count = 1
        for name, elements, kind in (("Deck", triangles, "S3"), ("Coaming", quads, "S4")):
            f.write(f"*Element,type={kind},elset={name}\n")
            for element in elements + 1:
                f.write(str(count)+","+",".join(map(str,element))+"\n")
                count += 1
        f.write("*Material,name=Steel\n*Elastic\n206000.,0.3\n"
                f"*Shell Section,elset=Deck,material=Steel\n{deck_t},3\n"
                f"*Shell Section,elset=Coaming,material=Steel\n{coaming_t},3\n")
        tol = 1e-7
        _node_set(f,"Left",np.flatnonzero(abs(coord[:,0]) < tol)+1)
        _node_set(f,"Bottom",np.flatnonzero(abs(coord[:,1]) < tol)+1)
        _node_set(f,"Right",np.flatnonzero(abs(coord[:,0]-right) < tol)+1)
        anchor = np.flatnonzero(np.linalg.norm(coord,axis=1) < tol)
        if len(anchor)!=1:
            raise ValueError("A single out-of-plane anchor is required.")
        _node_set(f,"Anchor",anchor+1)
        f.write("*Boundary\nLeft,XSYMM\nBottom,YSYMM\nRight,5,6,0.\nAnchor,3,3,0.\n"
                "*Step,name=Axial,perturbation\n*Static\n*Boundary\nRight,1,1,2.\n"
                "*Output,field\n*Node Output\nRF,U\n*Element Output\nS\n*End Step\n")


def restore(destination):
    """Recover archived Abaqus inputs from the full-precision meshes."""
    folder = Path(__file__).resolve().parent
    with (folder/"table11_responses.csv").open(encoding="utf-8-sig",newline="") as file:
        rows = list(csv.DictReader(file))
    if len(rows) != 10:
        raise ValueError("Expected five geometries on two meshes.")
    for row in rows:
        case = row["shape"] + "_h" + row["corner_target_size_mm"].replace(".", "p")
        source = folder/"finite_element"/case/"mesh.npz"
        output = destination / case / "case.inp"
        output.parent.mkdir(exist_ok=True,parents=True)
        if not output.exists():
            with np.load(source,allow_pickle=False) as arrays:
                write_input(output,arrays["xyz"],arrays["triangles"],arrays["quads"])
        if hashlib.sha256(output.read_bytes()).hexdigest() != row["input_sha256"]:
            raise ValueError(f"Input differs from the archived case: {case}")
        data = json.loads(source.with_name("result.json").read_bytes())
        if hashlib.sha256(source.read_bytes()).hexdigest() != data["mesh_sha256"]:
            raise ValueError(f"Mesh differs from the archived case: {case}")
        keys = ("shape", "near_size_mm", "elements_deck", "elements_coaming", "nodes",
                "pcurve_max_gap_mm", "seat_shift_limit_mm", "fit")
        meta = {k: data[k] for k in keys if k in data}
        settings = output.with_name("input.json")
        if not settings.exists():
            with settings.open("x", encoding="utf-8", newline="\r\n") as fp:
                fp.write(json.dumps(meta, indent=2)+"\n")
        if json.loads(settings.read_bytes()) != meta:
            raise ValueError(f"Shape metadata differ for {case}")
        print("Verified", case)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=restore.__doc__)
    parser.add_argument("output",type=Path,help="Destination directory for the ten input files")
    restore(parser.parse_args().output)
