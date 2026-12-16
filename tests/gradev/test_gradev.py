#!/usr/bin/python
import allantools as at
import numpy as np
import os.path

# Taken from examples
f = 1
x = np.loadtxt(os.path.join(os.path.dirname(__file__), "x.dat"))
y = np.loadtxt(os.path.join(os.path.dirname(__file__), "y.dat"))
y_gap = np.loadtxt(os.path.join(os.path.dirname(__file__), "y_gap.dat"))


def test_gradev():
    x_ax, y_ax, (el, eh), ns = at.gradev(
        y, data_type='phase', rate=f, taus=x)
    x_ax_gap, y_ax_gap, (el_gap, eh_gap), ns_gap = at.gradev(
        y_gap, data_type='phase', rate=f, taus=x)
    for i in range(len(x_ax)):
        i_gap = np.where(x_ax_gap == x_ax[i])
        if len(i_gap[0]) > 0:
            # Seems like a loose condition
            assert(np.log(y_ax[i]/y_ax_gap[i_gap[0][0]]) < 1)


def test_gradev_noisetype_edf():
    # error bars are distances from dev, using each noisetype's alpha
    alphas = {'wp': 2, 'fp': 1, 'wf': 0, 'ff': -1, 'rf': -2}
    phase = np.cumsum(np.random.default_rng(1).standard_normal(1000))
    for noisetype, alpha in alphas.items():
        taus, devs, (el, eh), ns = at.gradev(
            phase, rate=1.0, taus=[1, 4, 16], noisetype=noisetype)
        for tau, dev, lo, hi in zip(taus, devs, el, eh):
            edf = at.ci.edf_simple(len(phase), tau, alpha)
            dmin, dmax = at.ci.confidence_interval(dev, edf, ci=0.9)
            np.testing.assert_allclose([lo, hi], [dev - dmin, dmax - dev])


if __name__ == "__main__":
    test_gradev()
    test_gradev_noisetype_edf()
