"""Generate a synthetic demo manifest; unrelated to any biological structure."""
import argparse
import json
from pathlib import Path


def pdb_text(chains):
    lines = []
    for chain, points in chains.items():
        for residue, (x, y, z) in enumerate(points, 1):
            lines.append(f"ATOM  {len(lines)+1:5d}  CA  ALA {chain}{residue:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C  ")
    return "\n".join(lines) + "\nEND\n"


def selector(chain, residue):
    return {"chain": chain, "residue": residue, "atom": "CA"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New directory for synthetic inputs")
    root = parser.parse_args().directory
    root.mkdir(parents=True, exist_ok=False)
    points = [[0,0,0], [1,0,0], [0,1,0], [0,0,5]]
    (root/"reference.pdb").write_text(pdb_text({"R": points}), encoding="utf-8")
    (root/"prediction.pdb").write_text(pdb_text({"B": points, "T": [[80+x,-y,140-z] for x,y,z in points]}), encoding="utf-8")
    def side(chain):
        return {"reference_file": "reference.pdb", "plane": {"point": [0,0,0], "outward_normal": [0,0,1], "source": "synthetic exact geometry"},
                "matches": [{"reference": selector("R", i), "predicted": selector(chain, i)} for i in range(1,5)],
                "reference_anchor": selector("R", 1), "predicted_anchor": selector(chain, 1)}
    config = {"protocol_version": "synthetic-demo", "surface_convention": "synthetic exact planes", "surface_tolerance_A": 0.01,
              "samples": [{"sample_id": "synthetic-only", "prediction_file": "prediction.pdb", "prediction_provenance": "synthetic coordinates; not a biological model",
                           "extracellular_chains": ["B","T"], "b_cell": side("B"), "t_cell": side("T")}]}
    (root/"manifest.json").write_text(json.dumps(config, indent=2)+"\n", encoding="utf-8")
    print(f"Wrote synthetic demo in {root}")


if __name__ == "__main__":
    main()
