import unittest
import numpy as np
import pandas as pd
from src.galsim_guard import guard_masks
from src.galsim_response import linear_response
from src.galsim_transfer import RES, aggregate, distance, double_templates, protected_sky, stamp_grid


class ExternalValidationTests(unittest.TestCase):
    def test_original_center_survives_edge_trim(self):
        a,x,y=stamp_grid(np.zeros((53,99)))
        self.assertEqual(a.shape,(52,96))
        self.assertEqual((x[26,49],y[26,49]),(0,0))
        self.assertAlmostEqual(distance([10,0],[10.1,0]),360.)

    def test_frozen_controls_and_complete_inventory(self):
        inv=pd.read_csv(RES/'external_inventory.csv')
        self.assertEqual(len(inv),inv.id.nunique())
        self.assertEqual(len(inv),100)
        scores=pd.read_csv(RES/'external_subtraction_folds.csv')
        d=aggregate(inv,scores).sort_values('id')
        saved=pd.read_csv(RES/'external_subtraction.csv').sort_values('id')
        np.testing.assert_allclose(d.rms_gain_percent,saved.rms_gain_percent,atol=1e-8)
        self.assertEqual(set(d.id),set(inv.loc[inv.reason=='accepted','id']))
        for r in d.itertuples():
            self.assertTrue(all(distance([r.ra,r.dec],q)>441 for q in protected_sky()))

    def test_known_template_responses(self):
        y,x=np.mgrid[-40:40,-40:40].astype(float)
        t=double_templates(x,y,6,17,1.)
        self.assertEqual(set(t),{'center','outside'})
        np.testing.assert_allclose(t['center'].sum(),t['outside'].sum(),rtol=1e-11)
        # A signal in the fitted space disappears; an orthogonal signal survives.
        j=np.array([[1.],[1.],[1.],[1.]])
        signal=np.column_stack([j[:,0],np.array([-1.,1.,-1.,1.])])
        prediction=linear_response(j,j,signal,signal)
        np.testing.assert_allclose(prediction[:,0],0,atol=1e-12)
        np.testing.assert_allclose(prediction[:,1],signal[:,1],atol=1e-12)

    def test_spatial_guard(self):
        y,x=np.mgrid[-48:48,-48:48]
        for parity in (0,1):
            train,core,ring=guard_masks(x,y,8.,parity)
            yy,xx=np.indices(x.shape)
            held=(xx//12+yy//12)%2==parity
            self.assertTrue(train.any() and core.any() and ring.any())
            expanded=np.pad(held,2)
            for dy in range(5):
                for dx in range(5):
                    self.assertFalse((train & expanded[dy:dy+96,dx:dx+96]).any())


if __name__=='__main__':
    unittest.main()
