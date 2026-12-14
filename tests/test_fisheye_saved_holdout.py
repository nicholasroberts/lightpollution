import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from spider_fisheye_registration import fit_correspondences
class SavedHoldoutTests(unittest.TestCase):
    def test_saved_partition_and_identity(self):
        p=np.array([[x,y] for x in [400,700,1000,1300,1600] for y in [250,450,650,850,1050]],float)
        held=np.arange(len(p))%3==0
        _,q,errors=fit_correspondences(p,p,[1000,650],650,heldout_mask=held)
        self.assertEqual(q['heldout_matches'],int(held.sum()))
        self.assertLess(np.max(errors),1e-5)
        with self.assertRaisesRegex(ValueError,'Held-out mask shape'):
            fit_correspondences(p,p,[1000,650],650,heldout_mask=[True])
if __name__=='__main__':unittest.main()
