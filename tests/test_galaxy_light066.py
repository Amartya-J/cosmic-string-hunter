import unittest

import numpy as np
from src.galaxy_light066 import LightModel, fit_components, model_and_jacobian, zones


class LightModelTests(unittest.TestCase):
    def test_jacobian_matches_numerical_changes(self):
        x = np.array([-2.,.3,4.2])
        y = np.array([1.,-.7,3.])
        params = np.array([.4,.2,-.1,.33,-.14,.8,.5,1.2,-.35])
        _, jac = model_and_jacobian(params,x,y,4.,1.25,True)
        for j in range(len(params)):
            step = np.zeros_like(params)
            step[j] = 1e-5
            hi,_ = model_and_jacobian(params+step,x,y,4.,1.25,False)
            lo,_ = model_and_jacobian(params-step,x,y,4.,1.25,False)
            np.testing.assert_allclose(jac[:,j],(hi-lo)/2e-5,atol=1e-8)

    def test_flux_survives_blurring(self):
        y,x = np.mgrid[-50:51,-50:51]
        model = LightModel(np.array([.1,.1,.1]),np.array([[.4,-.3,1.2,.4,.7,-.2]]),8.,1.25)
        before = model.predict(x,y,include_sky=False,intrinsic=True)
        after = model.predict(x,y,include_sky=False)
        self.assertGreater(before.max(),after.max())
        self.assertAlmostEqual(before.sum(),after.sum(),places=8)

    def test_held_pixels_do_not_affect_fit(self):
        y,x = np.mgrid[-24:24,-24:24]
        train,_,_ = zones(x,y,5.,1)
        truth = LightModel(np.array([.007,.001,-.002]),
            np.array([[.2,.1,.4,.6,.2,.1],[-.1,.1,1.6,1.3,.7,-1.]]),5.,1.25)
        clean = truth.predict(x,y)
        corrupted = np.where(train,clean,clean+.85)
        m = fit_components(clean,x,y,5.,train,count=2,knots=1)
        second = fit_components(corrupted,x,y,5.,train,count=2,knots=1)
        np.testing.assert_allclose(m.predict(x,y),second.predict(x,y),atol=1e-12)
        self.assertLess(np.std((m.predict(x,y)-clean)[~train]),.001)


if __name__=='__main__':
    unittest.main()
