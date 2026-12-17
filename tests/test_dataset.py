from allantools.dataset import Dataset
from allantools import noise
import tempfile
import pytest
import os


@pytest.fixture
def dataset():
    return Dataset(noise.white(10))


def test_no_function_in_allantools(dataset):
    with pytest.raises(AttributeError):
        dataset.compute("nosuchfunction")


def test_blacklisted_function(dataset):
    with pytest.raises(RuntimeError):
        dataset.compute("calc_mtotdev_phase")


def test_compute_functions(dataset):
    types = ["adev", "oadev", "mdev", "hdev", "ohdev", "tdev", "totdev",
             "mtotdev", "ttotdev", "htotdev", "theo1", "mtie", "tierms"]
    for calc in types:
        result = dataset.compute(calc)
        assert isinstance(result, dict)
        # Also test output for all types
        tmpfile = tempfile.NamedTemporaryFile(mode="w", delete=False)
        # Windows needs the file to be closed but not deleted
        tmpfile.close()
        # dataset.write_results(tmpfile.name)
        dataset.write_results(tmpfile.name,
                              digits=10,
                              header_params={"test": 1, "test2": "foo"}
                              )
        os.unlink(tmpfile.name)


def test_dataset_parameters():
    ds = Dataset()
    ds.set_input(noise.white(10), rate=1.234, data_type="frequency",
                 taus=[1, 3, 4])


@pytest.mark.parametrize("function, rate, taus, expected", [
    ("theo1", 1.0, [2, 4, 8], [2, 4, 8]),
    ("oadev", 1.0, [4, 8, 16], [4, 8, 16]),
    ("oadev", 10.0, [0.1, 0.3, 0.7], [1, 3, 7]),
])
def test_write_results_averaging_factor(tmp_path, function, rate, taus,
                                        expected):
    # the AF column is tau / tau0, not tau / taus[0]
    ds = Dataset(noise.white(100), rate=rate, taus=taus)
    ds.compute(function)
    fn = tmp_path / "out.txt"
    ds.write_results(str(fn))
    rows = [line.split() for line in fn.read_text().splitlines()
            if not line.startswith("#")][1:]
    assert [int(row[0]) for row in rows] == expected
