"""Read-only audit of the Phase 0 public membrane references against bound antigens.

Input: OPM-oriented 7JIC/6JXR PDBs, original RCSB PDBs, and official clean
6AL5/1SY6 (or derived CA-only copies). No ternary prediction is inferred.
The mapping below uses the deposited author residue numbers and 1SY6 DBREF.
All matched CA residue identities are verified rather than assumed.
"""
import argparse
import json
from pathlib import Path
import numpy as np

from .evaluate import sha256
from .geometry import Plane, rigid_fit
from .structures import load_atoms


PLANE_TOLERANCE_A = 1e-3  # PDB coordinate precision check, not biology.


def read_opm_surface(path):
    """Only the documented planar OPM format: O=OUT, N=IN, normal along Z.

    Fail closed on missing, reversed, nonplanar or multi-depth markers.
    The reported boundary is the OPM model boundary, not an outer lipid-head
    surface or a measurement of an actual cell membrane.
    """
    markers = {"N": [], "O": []}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("HETATM") or line[17:20] != "DUM":
            continue
        marker = line[12:16].strip()
        if marker not in markers:
            raise ValueError(f"Unknown OPM DUM marker: {marker}")
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        if not np.all(np.isfinite(xyz)):
            raise ValueError("Non-finite DUM coordinates")
        markers[marker].append(xyz)
    heights = {}
    for marker, values in markers.items():
        if len(values) < 3:
            raise ValueError(f"At least three DUM markers each for N and O required: {marker}")
        coords = np.asarray(values)
        if np.ptp(coords[:,2]) > PLANE_TOLERANCE_A or np.linalg.matrix_rank(coords[:,:2]-coords[:,:2].mean(axis=0)) < 2:
            raise ValueError(f"DUM {marker} markers do not describe one planar XY boundary")
        heights[marker] = float(np.median(coords[:,2]))
    if not heights["N"] < 0 < heights["O"]:
        raise ValueError("Expected OPM N=negative-Z IN and O=positive-Z OUT")
    plane = Plane([0,0,heights["O"]], [0,0,1])
    return plane, {"n_inner_markers": len(markers["N"]), "n_outer_markers": len(markers["O"]),
                   "inner_z_A": heights["N"], "outer_z_A": heights["O"],
                   "boundary_separation_A": heights["O"]-heights["N"],
                   "source_convention": "OPM DUM N=IN / O=OUT, model boundary (lipid carbonyl level)"}


def pick_ca(atoms, chain, lo=None, hi=None):
    return sorted([a for a in atoms.values() if a.chain==chain and a.name=="CA" and
                   (lo is None or a.residue>=lo) and (hi is None or a.residue<=hi)], key=lambda a:(a.residue,a.insertion))


def mapped_pairs(source, target, target_chain, lo, hi, source_chain, offset):
    """Explicit numbered range and offset documented in the phase protocol."""
    candidates = pick_ca(target, target_chain, lo, hi)
    if not candidates:
        raise ValueError(f"No CA in target interval {target_chain}:{lo}-{hi}")
    pairs, missing, mismatches = [], [], []
    for t in candidates:
        key = (source_chain, t.residue+offset, t.insertion, "CA")
        s = source.get(key)
        if s is None:
            missing.append(t.residue)
        elif s.residue_name != t.residue_name:
            mismatches.append({"target_residue": t.residue, "source_residue": s.residue,
                               "target_name": t.residue_name, "source_name": s.residue_name})
        else:
            pairs.append((s,t))
    if mismatches:
        raise ValueError(f"Residue identity mismatch in explicit mapping: {mismatches}")
    return pairs, {"target_chain": target_chain,"target_range": [lo,hi],"source_chain":source_chain,"source_offset":offset,
                   "target_observed_ca":len(candidates),"matched_ca":len(pairs),"missing_source_residues_target_numbering":missing,
                   "identity_mismatches":mismatches}


def fit_report(pairs, plane):
    x, y = np.asarray([s.xyz for s,t in pairs]), np.asarray([t.xyz for s,t in pairs])
    fit = rigid_fit(x,y)
    new_plane = plane.transformed(fit)
    residual = np.linalg.norm(x @ fit.rotation.T + fit.translation - y,axis=1)
    return new_plane, {"matched_ca":len(pairs),"rmsd_A":fit.rmsd,"median_residual_A":float(np.median(residual)),
                       "p95_residual_A":float(np.quantile(residual,0.95)),"max_residual_A":float(residual.max()),
                       "plane_point":new_plane.point.tolist(),"outward_normal":new_plane.normal.tolist(),
                       "rotation":fit.rotation.tolist(),"translation_A":fit.translation.tolist()}


def original_frame_check(opm, original, plane):
    """Confirm the oriented structure really is a rigid transform of its RCSB original."""
    pairs = [(s,original[k]) for k,s in opm.items() if s.name=="CA" and k in original and s.residue_name==original[k].residue_name]
    _, report = fit_report(pairs,plane)
    report["opm_observed_ca"] = sum(a.name=="CA" for a in opm.values())
    report["rcsb_observed_ca"] = sum(a.name=="CA" for a in original.values())
    return report


def bound_ca_diagnostic(bound, plane, antigen_ranges):
    """One-sided reference sanity check. CA centers only, not actual clashes.

    Antigen intervals are explicit, so a purification tag from a full PDB
    is not silently interpreted as part of the target ectodomain.
    """
    result = {}
    for chain in ("A","H","L"):
        atoms = pick_ca(bound,chain)
        if chain=="A":
            atoms = [a for a in atoms if any(lo<=a.residue<=hi for lo,hi in antigen_ranges)]
        if not atoms:
            continue
        heights = np.array([plane.signed_height(a.xyz) for a in atoms])
        result[chain] = {"n_ca":len(atoms),"min_signed_height_A":float(heights.min()),
                         "negative_height_ca":[{"residue":a.residue,"name":a.residue_name,"height_A":float(h)}
                                               for a,h in zip(atoms,heights) if h < -1e-7]}
    return result


def audit(b_opm_path,t_opm_path,b_rcsb_path,t_rcsb_path,b_bound_path,t_bound_path):
    b_plane,b_markers=read_opm_surface(b_opm_path); t_plane,t_markers=read_opm_surface(t_opm_path)
    b,t=load_atoms(b_opm_path),load_atoms(t_opm_path)
    b_bound,t_bound=load_atoms(b_bound_path),load_atoms(t_bound_path)
    b_pairs,b_map=mapped_pairs(b,b_bound,"A",21,277,"A",0)
    b_in_bound,b_fit=fit_report(b_pairs,b_plane)
    g_pairs,g_map=mapped_pairs(t,t_bound,"A",1,81,"g",22)
    _,g_fit=fit_report(g_pairs,t_plane)
    eps={}
    for chain in ("e","f"):
        pairs,mapping=mapped_pairs(t,t_bound,"A",108,203,chain,-85)
        _,single=fit_report(pairs,t_plane)
        joint_plane,joint=fit_report(g_pairs+pairs,t_plane)
        eps[chain]={"mapping":mapping,"epsilon_only_fit":single,"joint_gamma_epsilon_fit":joint,
                    "bound_ca_half_space":bound_ca_diagnostic(t_bound,joint_plane,[(1,81),(108,203)])}
    paths={"cd19_opm":b_opm_path,"tcr_opm":t_opm_path,"cd19_original":b_rcsb_path,"tcr_original":t_rcsb_path,
           "cd19_bound":b_bound_path,"cd3_bound":t_bound_path}
    return {"schema_version":1,"scope":"Independent single-sided reference alignment; no ternary model or membrane gap is inferred.",
            "file_sha256":{k:sha256(v) for k,v in paths.items()},
            "cd19":{"markers":b_markers,"opm_to_original":original_frame_check(b,load_atoms(b_rcsb_path),b_plane),
                    "mapping":b_map,"fit_to_bound":b_fit,"bound_ca_half_space":bound_ca_diagnostic(b_bound,b_in_bound,[(21,277)])},
            "tcr":{"markers":t_markers,"opm_to_original":original_frame_check(t,load_atoms(t_rcsb_path),t_plane),
                   "gamma_mapping":g_map,"gamma_only_fit":g_fit,"epsilon_options":eps},
            "limitations":"Residue mapping checks are specific to deposited author numbering and the official antigen ranges. All plane heights depend on OPM boundary convention and rigid fits. Negative CA height is not proof of a physical clash. Evaluate both epsilon alternatives and review the data; no automatically selected biological threshold."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for option in ("cd19-opm","tcr-opm","cd19-rcsb","tcr-rcsb","cd19-bound","cd3-bound","output"):
        p.add_argument("--"+option, type=Path, required=True)
    a=p.parse_args()
    report=audit(a.cd19_opm,a.tcr_opm,a.cd19_rcsb,a.tcr_rcsb,a.cd19_bound,a.cd3_bound)
    with a.output.open("x",encoding="utf-8") as handle:
        json.dump(report,handle,indent=2,allow_nan=False);handle.write("\n")
    print(f"Wrote single-sided reference audit: {a.output}")


if __name__=="__main__":
    main()
