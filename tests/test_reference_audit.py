"""Synthetic tests of OPM parsing/explicit chain mapping; no biological claims."""
import tempfile
from pathlib import Path
import unittest
import numpy as np
from analysis.membrane_geometry.reference_audit import read_opm_surface, mapped_pairs
from analysis.membrane_geometry.structures import Atom


def marker(atom, number, x,y,z):
    return f"HETATM{number:5d} {atom:>4} DUM Z{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}                          \n"


def make_markers(out=(15.3,15.3,15.3), inner=(-15.3,-15.3,-15.3)):
    xy=[(0,0),(2,0),(0,2)]
    return ''.join(marker(name,i+1,x,y,z) for i,(name,(x,y),z) in enumerate([(a,p,h) for a,hs in [('N',inner),('O',out)] for p,h in zip(xy,hs)]))


class RefAuditTests(unittest.TestCase):
    def test_opm_boundary(self):
        with tempfile.TemporaryDirectory() as root:
            file=Path(root)/'opm.pdb'; file.write_text(make_markers())
            plane,meta=read_opm_surface(file)
            np.testing.assert_allclose(plane.normal,[0,0,1]);np.testing.assert_allclose(plane.point,[0,0,15.3])
            self.assertAlmostEqual(meta['boundary_separation_A'],30.6)

    def test_nonplanar_outer_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            file=Path(root)/'opm.pdb';file.write_text(make_markers(out=(15.3,16.3,15.3)))
            with self.assertRaisesRegex(ValueError,'planar'):
                read_opm_surface(file)

    def test_reversed_sides_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            file=Path(root)/'opm.pdb';file.write_text(make_markers(out=(-15.3,)*3,inner=(15.3,)*3))
            with self.assertRaisesRegex(ValueError,'OUT'):
                read_opm_surface(file)

    def test_explicit_number_offset_requires_identity(self):
        source=Atom('g',23,'','CA','ALA',np.array([0,0,0])); target=Atom('A',1,'','CA','ALA',np.array([1,1,1]))
        pairs,report=mapped_pairs({source.key:source},{target.key:target},'A',1,81,'g',22)
        self.assertEqual(report['matched_ca'],1); self.assertEqual(pairs[0][0].residue,23)
        wrong=Atom('A',1,'','CA','GLY',np.array([1,1,1]))
        with self.assertRaisesRegex(ValueError,'identity mismatch'):
            mapped_pairs({source.key:source},{wrong.key:wrong},'A',1,81,'g',22)

if __name__=='__main__':
    unittest.main()
