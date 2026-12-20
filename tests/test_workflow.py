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
