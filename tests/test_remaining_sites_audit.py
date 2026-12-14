import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from audit_paper1_remaining_sites import candidate,disposition,digest

class AuditTests(unittest.TestCase):
    def record(self,root):
        site='Waitrose'
        dest=root/site/'registration';dest.mkdir(parents=True)
        np.savez(dest/'linear_stokes.npz',I=np.ones((4,4)),Q=np.zeros((4,4)),U=np.ones((4,4))*.2)
        transforms=[]
        for n,angle in enumerate([0,45,90,135],1):
            a=np.deg2rad(angle)
            transforms.append(dict(filename=str(n)+'.tif',quality={'numerical_pass':True},
                source_to_reference_xy=[[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0]]))
        lock=dict(status='numerically_locked_awaiting_visual_review',
            radiometry_status='black_subtracted_linear_camera_green',
            transforms=transforms,analyzer_groups=[[1,2,3,4]],
            astronomical_anchor={'utc':'2019-01-01T00:00:00'},moon_pixel_xy=None)
        path=root/'locked_site_references.json';path.write_text(json.dumps({'sites':{site:lock}}))
        checks={path.name:digest(path),site+'/registration/linear_stokes.npz':digest(dest/'linear_stokes.npz')}
        (root/'reference_sha256.json').write_text(json.dumps(checks))
        return path,lock
    def test_reuse_and_no_array_changes(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);path,lock=self.record(root)
            sp=root/'Waitrose/registration/linear_stokes.npz';before=sp.read_bytes()
            c=candidate(path,'Waitrose',lock)
            self.assertTrue(c['reusable']);self.assertEqual(c['analyzer_sign'],1)
            self.assertEqual(disposition([c]),'reuse_registration_needs_moon_or_stars')
            self.assertEqual(sp.read_bytes(),before)
    def test_tampering_is_not_reusable(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);path,lock=self.record(root)
            (root/'Waitrose/registration/linear_stokes.npz').write_bytes(b'changed')
            self.assertFalse(candidate(path,'Waitrose',lock)['reusable'])
    def test_pending_not_hidden_by_valid_other_candidate(self):
        with tempfile.TemporaryDirectory() as d:
            path,lock=self.record(Path(d));c=candidate(path,'Waitrose',lock)
            self.assertEqual(disposition([{'reusable':False},c]),'reuse_registration_needs_moon_or_stars')
            other=dict(c,moon_pixel_xy=[1,2])
            self.assertEqual(disposition([c,other]),'choose_between_registered_versions')
    def test_missing(self):
        self.assertEqual(disposition([]),'no_saved_registration')

if __name__=='__main__':unittest.main()
