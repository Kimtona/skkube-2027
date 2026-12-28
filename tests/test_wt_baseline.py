import tempfile
from pathlib import Path
import unittest
import numpy as np
from analysis.membrane_geometry.structures import Atom
from analysis.membrane_geometry.wt_baseline import verify_model, heavy_contacts, pae_blocks


def atom(chain,residue,name,xyz,residue_name='ALA'):
    return Atom(chain,residue,'',name,residue_name,np.array(xyz,float))


class WTTests(unittest.TestCase):
    def test_sequence_and_numbering(self):
        a=atom('A',1,'CA',[0,0,0]); b=atom('B',1,'CA',[0,1,0],'GLY')
        verify_model({a.key:a,b.key:b},{'A':'A','B':'G'})
        with self.assertRaises(ValueError): verify_model({a.key:a,b.key:b},{'A':'A','B':'A'})

    def test_contact_threshold_and_heavy_atom(self):
        a=[atom('A',1,'CA',[0,0,0]), atom('A',2,'H',[10,0,0])]
        b=[atom('B',1,'CA',[4.5,0,0]),atom('B',2,'CA',[10,0,0])]
        self.assertEqual(heavy_contacts(a,b),{(('A',1),('B',1))})

    def test_asymmetric_pae(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'pae.npz'; m=np.zeros((932,932));m[0:250,255:498]=12;m[255:498,0:250]=17
            np.savez(p,pae=m)
            row=pae_blocks(p)['arm1_arm2']
            self.assertEqual(row['row_first_col_second_mean_A'],12)
            self.assertEqual(row['row_second_col_first_mean_A'],17)
            np.savez(p,pae=np.zeros((2,2)))
            with self.assertRaises(ValueError): pae_blocks(p)
