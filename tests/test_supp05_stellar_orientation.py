"""Check accepted stellar orientations and timestamp guards for Supp Figure 5."""
import json
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from run_paper1_supp05 import calculate_orientation

ROOT=Path(__file__).resolve().parents[1]
class OrientationTests(unittest.TestCase):
    def test_accepted_solutions_and_changed_timestamp(self):
        candidates=json.loads((ROOT/'config/paper1/remaining_celestial_candidates_20261214.json').read_text())
        for site in ('Waitrose','southhorrington'):
            with self.subTest(site=site):
                points=json.loads((ROOT/'config/paper1/remaining_picks_20261214'/(site+'_reference_star_points.json')).read_text())
                utc=candidates[site]['capture_utc'].replace('/','-').replace(' ','T')
                result=calculate_orientation(points,candidates[site],{'utc':utc},site)
                self.assertEqual(result['solution']['handedness'],'reversed')
                self.assertLess(result['solution']['rms_position_deg'],1.4)
                with self.assertRaisesRegex(ValueError,'Capture UTC differs'):
                    calculate_orientation(points,candidates[site],{'utc':'2000-01-01T00:00:00'},site)
if __name__=='__main__':unittest.main()
