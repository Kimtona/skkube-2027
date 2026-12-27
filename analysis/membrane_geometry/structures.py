"""Structure reading with explicit chain/residue/atom selectors.

PDB is supported without Biopython. mmCIF uses Biopython when installed.
The caller supplies chain mappings; there is deliberately no automatic chain
assignment based on sequence order or last-residue anchor heuristic.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np


@dataclass(frozen=True)
class Atom:
    chain: str
    residue: int
    insertion: str
    name: str
    residue_name: str
    xyz: np.ndarray

    @property
    def key(self):
        return self.chain, self.residue, self.insertion, self.name


def _pdb(path):
    atoms = []
    seen_model = False
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("MODEL "):
                if seen_model:
                    raise ValueError(f"Multiple models in {path}; split into separate files")
                seen_model = True
            if not line.startswith("ATOM  "):
                continue
            # Reject any alternate conformer at a selected protein location,
            # rather than silently picking an occupancy or treating it twice.
            if line[16:17].strip():
                raise ValueError(f"Alternative atom locations in {path}; select and document a single conformer")
            try:
                atoms.append(Atom(line[21:22].strip(), int(line[22:26]), line[26:27].strip(),
                                  line[12:16].strip(), line[17:20].strip(),
                                  np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
            except ValueError as exc:
                raise ValueError(f"Invalid PDB ATOM record in {path}: {line.rstrip()}") from exc
    return atoms


def _cif(path):
    try:
        from Bio.PDB import MMCIFParser
    except ImportError as exc:
        raise RuntimeError("mmCIF support requires biopython; install requirements.txt") from exc
    structure = MMCIFParser(QUIET=True, auth_chains=True, auth_residues=True).get_structure("input", str(path))
    models = list(structure.get_models())
    if len(models) != 1:
        raise ValueError(f"Multiple models in {path}; split into separate files")
    atoms = []
    for chain in models[0]:
        for residue in chain:
            if residue.id[0] != " ":
                continue
            if residue.is_disordered():
                raise ValueError(f"Alternative atom locations in {path}; select and document a single conformer")
            for atom in residue:
                if atom.is_disordered():
                    raise ValueError(f"Alternative atom locations in {path}; select and document a single conformer")
                atoms.append(Atom(chain.id, residue.id[1], residue.id[2].strip(), atom.name,
                                  residue.resname, np.asarray(atom.coord, float)))
    return atoms


def load_atoms(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        atoms = _cif(path)
    elif suffix == ".pdb":
        atoms = _pdb(path)
    else:
        raise ValueError(f"Unsupported structure format: {path}")
    indexed = {}
    for atom in atoms:
        if atom.key in indexed:
            raise ValueError(f"Duplicate atom identifier {atom.key} in {path}")
        indexed[atom.key] = atom
    if not indexed:
        raise ValueError(f"No protein ATOM coordinates in {path}")
    return indexed


def select_atom(atoms, selector):
    """Explicit object: {chain, residue, insertion (optional), atom (optional)}."""
    key = (str(selector["chain"]), int(selector["residue"]), str(selector.get("insertion", "")),
           str(selector.get("atom", "CA")))
    try:
        return atoms[key]
    except KeyError as exc:
        raise ValueError(f"Atom not found: {key}") from exc
