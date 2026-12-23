import numpy as np
import pytest

import allantools as at
from allantools import ci


@pytest.mark.parametrize("ratio", [ci.rn, ci.b1])
@pytest.mark.parametrize("rate", [0.1, 2.0, 10.0])
def test_noise_id_ratio_does_not_depend_on_rate(ratio, rate):
    np.random.seed(0)
    x = at.noise.white(1000)
    assert ratio(x, 8, rate) == pytest.approx(ratio(x, 8, 1.0))


def test_edf_greenhall_random_run_fm():
    """ alpha=-4 is the last row of Table 2 in [Greenhall2004]_ """
    m = 32
    N = 4096
    edf = ci.edf_greenhall(alpha=-4, d=3, m=m, N=N, overlapping=True)
    r = (1 + N - (1 + 3*m)) / m
    assert edf == pytest.approx(r / (1.302 - 0.535/r))
