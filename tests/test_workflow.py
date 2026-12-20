# Codex | 2026-12-20 08:51 Montréal | Small fixtures and deliberate damage
import sys,unittest,tempfile,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import numpy as np
# Codex | 2026-12-20 09:10 Montréal | Test importing without datasets
import inputs,external
from study import median_scenarios,km,symbol
from curves import curve
from spatial import mask_counts
from pilot import raster,mask,distance

# Codex | 2026-12-20 14:53 Montréal | Exercise workbook retrieval without network access
import hashlib
from unittest.mock import patch

class Workbooks(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path=Path(tmp.name)/'mmc2.xlsx'
        self.payload=b'expected workbook'
        row=dict(file=self.path.name,sha256=hashlib.sha256(self.payload).hexdigest(),url='https://example.org/')
        for mock in (patch.object(inputs,'data',self.path.parent),patch.object(inputs,'config',return_value=[row])):
            mock.start()
            self.addCleanup(mock.stop)

    def test_unexpected_response(self):
        with patch.object(inputs,'fetch',side_effect=lambda url,path:path.write_bytes(b'<html>')):
            with self.assertRaisesRegex(ValueError,'Nothing was installed'):
                inputs.verified(self.path.name)
        self.assertEqual(list(self.path.parent.iterdir()),[])

    def test_reuse(self):
        with patch.object(inputs,'fetch',side_effect=lambda url,path:path.write_bytes(self.payload)) as fetch:
            for _ in range(2):
                self.assertEqual(inputs.verified(self.path.name).read_bytes(),self.payload)
            fetch.assert_called_once()

    def test_concurrent_install_preserves_existing_file(self):
        def race(url,path):
            path.write_bytes(self.payload)
            self.path.write_bytes(b'other copy')
        with patch.object(inputs,'fetch',side_effect=race):
            with self.assertRaisesRegex(ValueError,'Checksum differs'):
                inputs.verified(self.path.name)
        self.assertEqual(self.path.read_bytes(),b'other copy')

class Workflow(unittest.TestCase):
    def test_checksum(self):
        saved=inputs.data
        try:
            with tempfile.TemporaryDirectory() as tmp:
                inputs.data=Path(tmp)
                (inputs.data/'mmc2.xlsx').write_bytes(b'wrong source')
                with self.assertRaises(ValueError):inputs.verified('mmc2.xlsx')
        finally:inputs.data=saved
    def test_dates(self):
        self.assertEqual(symbol({'A':'46084','_date':'A8'}),'MARCH3')
        self.assertEqual(symbol({'A':'46082','_date':'A5'}),'UNRESOLVED_A5')
        with self.assertRaises(AssertionError):symbol({'A':'1','_date':'A7'})
    def test_survival(self):
        self.assertEqual(km([1,2,3,4],[1,1,1,0]),(2,2.5))
        self.assertEqual(km([3,1,4,2],[1,1,0,0]),(3,3))
        self.assertEqual(km([1,2],[0,0]),(None,None))
        self.assertEqual(curve([(2,0),(1,1)])[2:],([2],[.5]))
        with self.assertRaises(AssertionError):km([2,2],[0,1])
        with self.assertRaises(AssertionError):median_scenarios([1],['unknown'])
    def test_grid(self):
        vals=mask_counts(np.array([9,10,11]),np.array([True,False,True]))
        self.assertEqual(vals['both_images'].tolist(),[False,False,True])
        self.assertEqual(vals['all_retained'].tolist(),[False,True,True])
        x=np.array([0,0])
        with self.assertRaises(AssertionError):raster(x,x,x,0)
        row,col=np.indices((9,9)).reshape(2,-1)
        area,edge,_,_=mask(row,col,((row>1)&(row<7)&(col>1)&(col<7)).astype(float))
        self.assertTrue(edge.any() and np.all(area[edge]) and not edge[40])
        with self.assertRaises(AssertionError):mask(row,col,np.zeros(81))
        d=distance(np.array([[0,0],[3,4]],dtype=float),np.array([True,False]))
        self.assertEqual(d.tolist(),[0,5])
        with self.assertRaises(AssertionError):distance(np.zeros((2,2)),np.array([False,False]))

if __name__=='__main__':unittest.main()
