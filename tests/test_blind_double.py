import unittest

import numpy as np
import pandas as pd

from src.blind_double import RES, SearchFit, assess, pair_template, poses, threshold
from src.blind_control import elongated
from src.blind_summary import cell_check


class BlindDoubleTests(unittest.TestCase):
    def test_signal_and_one_peak_control_moments(self):
        y,x=np.mgrid[-52:53,-52:53].astype(float)
        pos=(.4,-1.1,23.)
        pair=pair_template(x,y,*pos)
        one=elongated(x,y,*pos)
        for weight in (1,x,y,x*x,y*y,x*y):
            self.assertAlmostEqual(np.sum(weight*pair),np.sum(weight*one),places=7)
        self.assertGreater(one.max(),one[52,40])
        self.assertFalse(np.allclose(pair,one))

    def test_joint_amplitude_matches_explicit_least_squares(self):
        y,x=np.mgrid[-12:13,-12:13].astype(float)
        x,y=x.ravel(),y.ravel()
        grid=poses()[[19,32,189]]
        t=pair_template(x,y,*grid[1])
        nuis=np.column_stack([np.ones_like(x),x,y,np.exp(-(x*x+y*y)/45)])
        q=np.linalg.qr(nuis)[0]
        obs=2.3*t+np.sum(nuis*np.array([.2,.007,.02,.3]),axis=1)
        residual=obs-np.einsum('ij,j->i',q,np.einsum('ij,i->j',q,obs))
        values=SearchFit(residual,q,x,y,1.).scores(grid)
        for k,p in enumerate(grid):
            design=np.column_stack([nuis,pair_template(x,y,*p)])
            coeff=np.linalg.lstsq(design,obs,rcond=None)[0][-1]
            self.assertAlmostEqual(coeff,values['projected'][k,1],places=10)
        self.assertEqual(np.argmax(values['projected'][:,0]),1)
        self.assertAlmostEqual(values['projected'][1,1],2.3,places=10)

    def test_threshold_and_periodic_angles(self):
        self.assertEqual(len(poses()),300)
        self.assertEqual(threshold(range(24)),22)
        self.assertEqual(threshold(range(6)),np.inf)
        frame=pd.DataFrame([dict(id=1,strength=0,method='ordinary',score=3.,cx=0.,cy=0.,angle=0.)])
        self.assertFalse(assess(frame,{'ordinary':3.}).alert.iloc[0])

    def test_split_and_leave_cell_out(self):
        inv=pd.read_csv(RES/'blind_inventory.csv')
        cal=pd.read_csv(RES/'blind_calibration.csv')
        scan=pd.read_csv(RES/'blind_outcomes.csv')
        ctl=pd.read_csv(RES/'blind_elongated_outcomes.csv')
        self.assertTrue(set(cal.id).isdisjoint(scan.id))
        self.assertEqual(set(ctl.id),set(scan.id))
        self.assertTrue(set(inv[inv.reason=='protected footprint'].id).isdisjoint(scan.id))
        check=cell_check(scan,ctl,inv)
        null=check[check.scene=='untouched']
        for r in null.itertuples():
            other=null[(null.method==r.method)&((null.cell_x!=r.cell_x)|(null.cell_y!=r.cell_y))]
            self.assertEqual(r.n_other,len(other))
            self.assertAlmostEqual(r.cell_cut,threshold(other.score))


if __name__=='__main__':
    unittest.main()
