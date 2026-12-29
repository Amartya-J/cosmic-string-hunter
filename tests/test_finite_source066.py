import unittest

import numpy as np
import pandas as pd

from src.finite_source066 import RES, duplicated_fraction, render_stamp
from src.subtraction066 import fit_stamp, gaussian


class FiniteSourceTests(unittest.TestCase):
    def test_exact_flux_and_sign(self):
        n = np.array([.6,.8])
        for u in (0.,2.,5.,15.):
            a = render_stamp(3.,6.,n,u,phase=(.12,-.32))
            b = render_stamp(3.,6.,-n,-u,phase=(.12,-.32))
            np.testing.assert_allclose(a,b,atol=1e-13)
            self.assertAlmostEqual(a.sum(), 1 + duplicated_fraction(u,6.,3.), delta=.002)

    def test_zero_split_identity(self):
        a = render_stamp(3.,0.,(1.,0.),-8.)
        b = render_stamp(3.,0.,(0.,1.),5.)
        np.testing.assert_allclose(a,b,atol=1e-14)
        self.assertAlmostEqual(a.sum(),1.,places=9)

    def test_separation_and_astrometry(self):
        # A compact centered galaxy gives two well-separated peaks.
        a = render_stamp(1.,12.,(1.,0.),0.)
        mid = len(a)//2
        self.assertEqual(np.argmax(a[mid,:mid]),mid-6)
        self.assertEqual(mid+np.argmax(a[mid,mid:]),mid+6)
        y,x = np.indices(a.shape)
        self.assertAlmostEqual((a*x).sum()/a.sum(),mid,places=8)
        self.assertAlmostEqual((a*y).sum()/a.sum(),mid,places=8)

    def test_pilot_totals_and_subthreshold_splits(self):
        t = pd.read_csv(RES/'finite_source066.csv')
        self.assertFalse(t.duplicated(['field','model','id']).any())
        self.assertTrue((t.extra_flux_fraction.between(0,1)).all())
        for name, count in [('lp',18),('ez',15)]:
            d = t[t.model==name]
            self.assertEqual(d.field.nunique(),10)
            self.assertEqual(d.center_inside.sum(),count)
            wing = d[(~d.center_inside) & (d.extra_flux_fraction>=.1)]
            self.assertEqual((len(wing),wing.field.nunique()),(8,5))
            self.assertTrue((wing.width_px * .03 < .2).any())
            np.testing.assert_allclose(d.rendered_extra,d.extra_flux_fraction,atol=.00018)

    def test_heldout_model_on_known_ellipse(self):
        y,x = np.mgrid[-40:40,-40:40]
        noise = np.random.default_rng(98).normal(0,.01,x.shape)
        image = .1 + x*.001 + 1.2*gaussian(x,y,(.5,-.8,6,3,.35)) + noise
        circular,_ = fit_stamp(image,x,y,5.,False)
        ellipse,_ = fit_stamp(image,x,y,5.,True)
        self.assertFalse(circular['passes'])
        self.assertTrue(ellipse['passes'])

    def test_boundary_stamp_screen_is_retained(self):
        table = pd.read_csv(RES/'subtraction066.csv')
        failed = table[(table.model=='fitted_ellipse') & ~table.passes]
        self.assertEqual(failed.id.tolist(),[12353])
        self.assertEqual(len(table),6)


if __name__ == '__main__':
    unittest.main()
