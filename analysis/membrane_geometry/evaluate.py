"""Run Phase 0 from a manifest of explicitly reviewed structural inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import statistics

import numpy as np

from .geometry import Plane, behind_surface, measure, rigid_fit
from .structures import load_atoms, select_atom

TARGET_BAND = (130.0, 150.0)  # CUBE 2027 Challenge 04, problem statement.


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require_text(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be nonempty text")
    return value


def evaluate_side(spec, predicted, root):
    ref_path = root / spec["reference_file"]
    refs = load_atoms(ref_path)
    plane_spec = spec["plane"]
    source = require_text(plane_spec["source"], "plane.source")
    plane = Plane(plane_spec["point"], plane_spec["outward_normal"])
    reference_points, target_points = [], []
    ref_keys, target_keys = set(), set()
    for pair in spec["matches"]:
        r, p = select_atom(refs, pair["reference"]), select_atom(predicted, pair["predicted"])
        if r.key in ref_keys or p.key in target_keys:
            raise ValueError("Duplicate reference or predicted atom in alignment matches")
        if r.name != p.name or r.residue_name != p.residue_name:
            raise ValueError(f"Non-equivalent alignment atoms: {r.key} {r.residue_name} vs {p.key} {p.residue_name}")
        ref_keys.add(r.key); target_keys.add(p.key)
        reference_points.append(r.xyz); target_points.append(p.xyz)
    fit = rigid_fit(reference_points, target_points)
    transformed_plane = plane.transformed(fit)
    r_anchor = select_atom(refs, spec["reference_anchor"])
    anchor_spec = spec.get("predicted_anchor")
    transferred_anchor = fit.point(r_anchor.xyz)
    # Missing anchor coordinates are inferential, never treated as observed.
    if anchor_spec is None:
        anchor = transferred_anchor
        mode = "reference_transferred"
        discrepancy = None
    else:
        p_anchor = select_atom(predicted, anchor_spec)
        if p_anchor.name != r_anchor.name or p_anchor.residue_name != r_anchor.residue_name:
            raise ValueError("Reference and predicted anchors must be equivalent atoms")
        anchor = p_anchor.xyz
        mode = "predicted_atom"
        discrepancy = float(np.linalg.norm(anchor-transferred_anchor))
    return transformed_plane, anchor, {
        "reference_file": spec["reference_file"], "reference_sha256": sha256(ref_path),
        "plane_source": source, "alignment_matched_atoms": len(reference_points),
        "alignment_rmsd_A": fit.rmsd, "rotation": fit.rotation.tolist(),
        "translation_A": fit.translation.tolist(), "plane_point": transformed_plane.point.tolist(),
        "outward_normal": transformed_plane.normal.tolist(), "anchor": anchor.tolist(),
        "anchor_mode": mode, "anchor_discrepancy_A": discrepancy,
        "reference_anchor_signed_height_A": plane.signed_height(r_anchor.xyz),
        "predicted_anchor_signed_height_A": transformed_plane.signed_height(anchor),
    }


def evaluate_sample(spec, root, tolerance):
    sample_id = require_text(spec["sample_id"], "sample_id")
    path = root / spec["prediction_file"]
    predicted = load_atoms(path)
    b_plane, b_anchor, b = evaluate_side(spec["b_cell"], predicted, root)
    t_plane, t_anchor, t = evaluate_side(spec["t_cell"], predicted, root)
    geometry = measure(b_plane, t_plane, b_anchor, t_anchor)
    gap = geometry["local_projected_gap_A"]
    # The band is a numerical comparison only, conditional on a facing pair.
    band = bool(TARGET_BAND[0] <= gap <= TARGET_BAND[1]) if gap is not None and geometry["local_facing"] else None
    chains = spec["extracellular_chains"]
    if not isinstance(chains, list) or not chains or len(chains) != len(set(chains)):
        raise ValueError("extracellular_chains must be a nonempty unique list of chain IDs")
    existing = {atom.chain for atom in predicted.values()}
    if not set(chains) <= existing:
        raise ValueError(f"Unknown extracellular chain IDs: {set(chains)-existing}")
    xyz = [atom.xyz for atom in predicted.values() if atom.chain in chains]
    diagnostic = {"b_surface": behind_surface(b_plane, xyz, tolerance),
                  "t_surface": behind_surface(t_plane, xyz, tolerance)}
    return {
        "sample_id": sample_id, "prediction_file": spec["prediction_file"],
        "prediction_sha256": sha256(path), "prediction_provenance": require_text(spec["prediction_provenance"], "prediction_provenance"),
        "b_cell": b, "t_cell": t, "geometry": geometry,
        "local_gap_in_target_band_numeric_only": band,
        "extracellular_chains": chains, "half_space_diagnostics": diagnostic,
    }


def evaluate_manifest(config, root):
    protocol = require_text(config["protocol_version"], "protocol_version")
    convention = require_text(config["surface_convention"], "surface_convention")
    tolerance = float(config["surface_tolerance_A"])
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("surface_tolerance_A must be finite and nonnegative")
    samples = config["samples"]
    if not isinstance(samples, list) or not samples:
        raise ValueError("At least one sample required")
    identifiers = [x["sample_id"] for x in samples]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("Duplicate sample IDs")
    rows = [evaluate_sample(spec, root, tolerance) for spec in samples]
    valid = [row for row in rows if row["geometry"]["local_facing"] and row["geometry"]["local_projected_gap_A"] is not None]
    gaps = [row["geometry"]["local_projected_gap_A"] for row in valid]
    return {
        "schema_version": 1, "protocol_version": protocol, "surface_convention": convention,
        "target_band_A": list(TARGET_BAND),
        "interpretation": "Conditional geometric diagnostics only; not a measured membrane separation or predicted biological function. The band comparison is not a biological pass/fail test. Samples are not calibrated probabilities.",
        "summary": {"n_samples": len(rows), "n_locally_facing": len(valid),
                    "n_local_gap_in_target_band": sum(row["local_gap_in_target_band_numeric_only"] is True for row in valid),
                    "local_gap_A_min": min(gaps) if gaps else None,
                    "local_gap_A_median": statistics.median(gaps) if gaps else None,
                    "local_gap_A_max": max(gaps) if gaps else None},
        "samples": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True, help="New JSON result path (will not overwrite)")
    args = parser.parse_args()
    config = json.loads(args.manifest.read_text(encoding="utf-8"))
    result = evaluate_manifest(config, args.manifest.resolve().parent)
    result["manifest_sha256"] = sha256(args.manifest)
    # Refuse overwrites and nonfinite JSON values.
    encoded = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    with args.output.open("x", encoding="utf-8") as output:
        output.write(encoded)
    print(f"Wrote {args.output} ({result['summary']['n_samples']} supplied samples)")


if __name__ == "__main__":
    main()
