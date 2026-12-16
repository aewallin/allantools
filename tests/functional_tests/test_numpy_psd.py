import numpy as np
import pytest

from allantools.noise import numpy_psd


def test_numpy_psd_odd_length_last_bin():
    # Five samples at 10 Hz have bins at 0, 2 and 4 Hz, not at Nyquist.
    x = np.cos(2 * np.pi * 2 * np.arange(5) / 5)
    frequencies, density = numpy_psd(x, f_sample=10)
    np.testing.assert_allclose(frequencies, [0, 2, 4])
    np.testing.assert_allclose(density, [0, 0, 0.25], atol=1e-14)


@pytest.mark.parametrize("x", [[3], [1] * 8, [1, -1] * 4, [1, 2, 3, 4, 5]])
def test_numpy_psd_mean_square(x):
    # Integrating the one-sided spectrum must count DC and Nyquist once.
    fs = 12.8
    _, density = numpy_psd(x, f_sample=fs)
    np.testing.assert_allclose(density.sum() * fs / len(x),
                               np.mean(np.square(x)))
