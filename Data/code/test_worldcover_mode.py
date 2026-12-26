"""Run with python test_worldcover_mode.py from the original code directory."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import numpy as np
from worldcover_mode import prepare
import wc_strict

SOURCE=Path(__file__).resolve().parent

class StrictTests(unittest.TestCase):
    def test_modes(self):
        with TemporaryDirectory() as folder:
            root=Path(folder)
            for mode in ("legacy","native40","overview40"):
                run=root/mode
                prepare(SOURCE,run,mode)
                with self.assertRaises(FileExistsError):
                    prepare(SOURCE,run,mode)
                for source in ("fin_census.py","fin_erosion.py","job_path.py","job_path2.py",
                               "fin_roads.py","p_factor_all_fields.py","rusle.py","agglib.py"):
                    current=(run/source).read_bytes()
                    self.assertEqual(current==(SOURCE/source).read_bytes(),mode=="legacy")
                if mode=="legacy":continue
                # Exercise both the handoff and the actual country mask filter.
                fixture=run/"census2025"
                fixture.mkdir()
                (run/"ne").mkdir()
                np.save(run/"ne"/"country_002.npy",np.array([[1]],dtype="u1"))
                d=np.zeros(5,dtype=[("s45","u2"),("lon","f8"),("lat","f8")])
                d['s45']=[330,460,500,100,65535]
                src=fixture/"test.npy"
                np.save(src,d)
                code="""import numpy as np
from unittest.mock import patch
import wc_strict as w
import agglib
from pathlib import Path
with patch.object(w,'_read',return_value=np.array([40,0,30],dtype='u1')):
    w.run(2025)
    w.run(2025,True)
E,W=agglib.load(Path('census2025/test.npy'),smin=3)
assert W.tolist()==[40,0,30]
crop=(W==40)
assert crop.tolist()==[True,False,False]
with patch.object(w,'_read',side_effect=OSError('offline')):
    try:w.wclass(np.array([1.]),np.array([1.]))
    except w.WorldCoverFailure:pass
    else:raise AssertionError('Lookup failure was swallowed')
"""
                subprocess.run([sys.executable,"-c",code],cwd=run,check=True)
                target=run/"census2025_wc"/"test.npy"
                self.assertEqual(np.load(target).tolist(),[40,0,30,0,0])
                np.save(target,np.zeros(5,dtype='u1'))
                p=subprocess.run([sys.executable,"job_wc.py","2025","--verify"],cwd=run,capture_output=True)
                self.assertNotEqual(p.returncode,0)
                self.assertIn(b"manifest",p.stderr)
                target.rename(target.with_suffix('.missing'))
                for command in (["job_wc.py","2025","--verify"],["-c","import agglib; agglib.load('census2025/test.npy')"]):
                    p=subprocess.run([sys.executable,*command],cwd=run,capture_output=True)
                    self.assertNotEqual(p.returncode,0)
                    self.assertIn(b"Missing WorldCover mask",p.stderr)

    def test_load_masks(self):
        with TemporaryDirectory() as folder:
            p=Path(folder)/"input.npy"
            with self.assertRaises(FileNotFoundError):wc_strict.read_mask(p,2)
            for a in (np.array([40],dtype='u1'),np.array([40,255],dtype='u1'),np.array([40,40],dtype='i4')):
                np.save(p,a)
                with self.assertRaises(wc_strict.WorldCoverFailure):wc_strict.read_mask(p,2)
            np.save(p,np.array([40,0],dtype='u1'))
            self.assertEqual(wc_strict.read_mask(p,2).tolist(),[40,0])

    @unittest.skipUnless(os.environ.get("WC_ONLINE_TEST")=="1","Set WC_ONLINE_TEST=1 for public tile reads")
    def test_live_points(self):
        # Two points from the US table. The second changes class across levels.
        for mode,expected in (("overview40",[40,40]),("native40",[40,30])):
            with patch.object(wc_strict,"mode",return_value=mode):
                a=wc_strict.wclass(np.array([-95.25826,-95.15722]),np.array([41.83830,40.80079]))
            self.assertEqual(a.tolist(),expected)

if __name__=="__main__":unittest.main()

