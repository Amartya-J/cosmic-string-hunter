"""PSF-blurred positive Gaussian components for development-field light subtraction."""
from dataclasses import dataclass
import json

import numpy as np
import pandas as pd

from .finite_source066 import PSF_SIGMA, RES, read_sizes
from .subtraction066 import BLOCK, fit_stamp, load_window, stamps


@dataclass
class LightModel:
    sky: np.ndarray
    # Per component: catalog-relative x, y, log intrinsic widths, angle, log blurred peak.
    components: np.ndarray
    size: float
    psf_sigma: float

    def predict(self, x, y, include_sky=True, intrinsic=False):
        """Translate integrated flux between intrinsic and observed Gaussian profiles."""
        result = np.zeros_like(x, dtype=float)
        for dx, dy, log_a, log_b, angle, log_peak in self.components:
            a, b = np.exp([log_a, log_b])
            a_obs, b_obs = np.hypot([a, b], self.psf_sigma)
            peak = np.exp(log_peak)
            if intrinsic:
                peak *= a_obs*b_obs/(a*b)
            else:
                a, b = a_obs, b_obs
            u, v = rotate(x-dx, y-dy, angle)
            result += peak * np.exp(-.5*((u/a)**2 + (v/b)**2))
        if include_sky:
            result += self.sky[0] + (self.sky[1]*x + self.sky[2]*y)/self.size
        return result


def rotate(x, y, angle):
    c, s = np.cos(angle), np.sin(angle)
    return x*c + y*s, -x*s + y*c


def model_and_jacobian(params, x, y, size, psf_sigma, derivatives):
    prediction = params[0] + (params[1]*x + params[2]*y)/size
    jac = [np.ones_like(x), x/size, y/size] if derivatives else []
    for dx, dy, log_a, log_b, angle, log_peak in params[3:].reshape(-1,6):
        avar, bvar = np.exp(2*np.array([log_a, log_b]))
        A, B = avar+psf_sigma**2, bvar+psf_sigma**2
        u, v = rotate(x-dx, y-dy, angle)
        profile = np.exp(log_peak - .5*(u*u/A + v*v/B))
        prediction += profile
        if derivatives:
            c, s = np.cos(angle), np.sin(angle)
            jac.extend([profile*(u*c/A - v*s/B), profile*(u*s/A + v*c/B),
                        profile*u*u*avar/A**2, profile*v*v*bvar/B**2,
                        profile*u*v*(1/B - 1/A), profile])
    return prediction, np.column_stack(jac) if derivatives else None


def fit_components(image, x, y, size, train, count=4, psf_sigma=PSF_SIGMA, knots=0):
    if not np.all(np.isfinite(image[train])) or train.sum() <= 3+6*count:
        raise ValueError('Insufficient finite training pixels')
    xf, yf, values = x[train], y[train], image[train]
    outer = values[np.hypot(xf,yf) > 3*size]
    if not len(outer):
        raise ValueError('Missing sky reference')
    sky = np.median(outer)
    peak = max(np.percentile(values,99.9)-sky, 1e-8)
    scales = np.geomspace(max(1.,.1*size),1.6*size,count)
    params = [sky,0.,0.]
    lower, upper = [-np.inf]*3, [np.inf]*3
    for scale in scales:
        params.extend([0.,0.,np.log(scale),np.log(.84*scale),0.,np.log(peak/count)])
        lower.extend([-3.,-3.,np.log(.35),np.log(.35),-np.inf,np.log(peak)-18])
        upper.extend([3.,3.,np.log(3*size),np.log(3*size),np.inf,np.log(peak)+3])
    def optimize(initial):
        return optimize_components(np.asarray(initial), lower, upper, xf, yf, values, size, psf_sigma)

    params = optimize(params)
    for _ in range(knots):
        # Seed broad, positive substructure from training residuals only. Use a
        # normalized Gaussian average so missing checkerboard blocks create no edges.
        current = LightModel(params[:3],params[3:].reshape(-1,6),size,psf_sigma)
        inside = train & (np.hypot(x,y) <= 2*size)
        smooth = max(2., size/5)
        residual = np.where(inside, image-current.predict(x,y), 0.)
        weights = gaussian_smooth(inside.astype(float), smooth)
        excess = gaussian_smooth(residual,smooth)/np.maximum(weights,.05)
        excess[~inside] = -np.inf
        iy,ix = np.unravel_index(np.argmax(excess),excess.shape)
        if excess[iy,ix] <= 0:
            break
        u,v = x[iy,ix],y[iy,ix]
        extra = [u,v,np.log(smooth),np.log(smooth),0.,np.log(excess[iy,ix])]
        lower.extend([u-smooth,v-smooth,np.log(1.),np.log(1.),-np.inf,np.log(peak)-18])
        upper.extend([u+smooth,v+smooth,np.log(size),np.log(size),np.inf,np.log(peak)+3])
        params = optimize(np.r_[params,extra])
    return LightModel(params[:3],params[3:].reshape(-1,6),size,psf_sigma)


def gaussian_smooth(image, width):
    grid = np.arange(-int(np.ceil(4*width)), int(np.ceil(4*width))+1)
    kernel = np.exp(-.5*(grid/width)**2)
    kernel /= kernel.sum()
    for axis in (0,1):
        image = np.apply_along_axis(np.convolve,axis,image,kernel,'same')
    return image


def optimize_components(params, lower, upper, xf, yf, values, size, psf_sigma):
    damping = .01
    for _ in range(120):
        pred, jac = model_and_jacobian(params,xf,yf,size,psf_sigma,True)
        residual = values-pred
        loss = np.sum(residual**2)
        gram = np.einsum("ni,nj->ij",jac,jac)
        rhs = np.einsum("ni,n->i",jac,residual)
        scale = np.maximum(np.diag(gram), 1e-10)
        for _ in range(14):
            delta = np.linalg.solve(gram + np.diag(damping*scale), rhs)
            trial = np.clip(params+delta,lower,upper)
            fit, _ = model_and_jacobian(trial,xf,yf,size,psf_sigma,False)
            new_loss = np.sum((values-fit)**2)
            if new_loss < loss:
                break
            damping *= 5.
        else:
            break
        params = trial
        damping = max(damping/3., 1e-9)
        if loss-new_loss < 1e-9*max(loss,1e-16):
            break
    return params


def zones(x, y, size, parity):
    yy, xx = np.indices(x.shape)
    r = np.hypot(x,y)
    block_id = (xx//BLOCK + yy//BLOCK) % 2
    held = block_id[::BLOCK,::BLOCK] == parity
    view = block_view(r)
    core = held & (view.max(axis=(1,3)) <= 2*size)
    ring = held & (view.min(axis=(1,3)) >= 3*size) & (view.max(axis=(1,3)) <= 4.5*size)
    return (block_id != parity) & (r <= 4*size), core, ring


def block_view(image):
    h,w = image.shape
    return image.reshape(h//BLOCK,BLOCK,w//BLOCK,BLOCK)


def measure(residual, core, ring):
    means = block_view(residual).mean(axis=(1,3))
    reference = means[ring]
    if len(reference) < 12 or not core.any():
        raise ValueError('Insufficient evaluation blocks')
    median = np.median(reference)
    scatter = 1.4826*np.median(abs(reference-median))
    if scatter <= 0:
        raise ValueError('Invalid reference scatter')
    errors = means[core]-median
    peak = np.max(abs(errors))
    return dict(peak_mad=peak/scatter,peak_abs=peak,core_rms=np.sqrt(np.mean(errors**2)),
                ring_scatter=scatter,core_blocks=int(core.sum()),ring_blocks=int(ring.sum()))


def evaluate(image, sizes):
    """Repeat the previous test, swap the blocks, and retain both residual metrics."""
    rows, models, panels = [], {}, {}
    for source_id, stamp, x, y, size in stamps(image,sizes):
        for parity in (1,0):
            train, core, ring = zones(x,y,size,parity)
            baseline, residual = fit_stamp(stamp,x,y,size,True,held_parity=parity)
            score = measure(residual,core,ring)
            if not np.isclose(baseline['peak_residual_mad'],score['peak_mad']):
                raise ValueError('Baseline metric changed')
            common = dict(id=source_id,held_parity=parity)
            rows.append(dict(**common,model='ellipse',**score))
            if source_id==12353 and parity==1:
                panels['observed'] = stamp
                panels['ellipse'] = residual
            for knots in ((0,2,4) if source_id==12353 else (0,)):
                model = fit_components(stamp,x,y,size,train,knots=knots)
                resid = stamp-model.predict(x,y)
                rows.append(dict(**common,model=f'mixture_{4+knots}',**measure(resid,core,ring)))
                if not knots:
                    models[f'{source_id}_{parity}'] = dict(
                        size=size,psf_sigma=model.psf_sigma,sky=model.sky.tolist(),
                        components=model.components.tolist())
                    if source_id==12353 and parity==1:
                        panels['mixture'] = resid
                        panels['mask'] = np.repeat(np.repeat(core,BLOCK,0),BLOCK,1)
    return pd.DataFrame(rows),models,panels


def save_results(table, models):
    table.to_csv(RES/'galaxy_light066.csv',index=False,float_format='%.10g')
    (RES/'galaxy_light_models066.json').write_text(json.dumps(
        dict(tile='066',field=281,coordinates='native pixels relative to the catalog center',
             component_order=['dx','dy','log_sigma_a','log_sigma_b','angle_radians','log_observed_peak'],
             sky_order=['constant','x_over_size','y_over_size'],fits=models),
        indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    results,models,_ = evaluate(load_window(),read_sizes())
    save_results(results,models)
