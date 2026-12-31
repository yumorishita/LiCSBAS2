"""Step 13 CPU gap counts can be chunked independently of the inversion."""
import importlib.util
import shutil

import h5py
import numpy as np
import pytest

import LiCSBAS_inv_lib as inv_lib
import LiCSBAS_loop_lib as loop_lib
import synth


@pytest.fixture
def step13(repo_root):
    spec = importlib.util.spec_from_file_location(
        'step13', repo_root / 'bin' / 'LiCSBAS13_sb_inv.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_serial_gap_chunks(step13, monkeypatch):
    """Include missing IFGs, non-contiguous pixels and an uneven last chunk."""
    n = 50003
    step13.G = inv_lib.make_sb_matrix(synth.IFGDATES)
    step13.Aloop = loop_lib.make_loop_matrix(synth.IFGDATES)
    step13.unwpatch = np.ones((n, len(synth.IFGDATES)), dtype=np.float32)
    step13.unwpatch[::3, :2] = np.nan
    step13.unwpatch[1::4, -2:] = np.nan
    step13.n_gap_chunks = 1
    expected = step13.count_gaps_wrapper(0)

    valid = np.arange(0, 2*n, 2)
    outputs = [np.full(2*n, np.nan), np.zeros((len(synth.IMDATES)-1, 2*n),
                                              dtype=np.int8),
               np.full(2*n, np.nan)]
    calls = []
    run_pool = step13.tools_lib.run_pool

    def record(func, args, workers, **kwargs):
        calls.append((len(args), workers))
        return run_pool(func, args, workers, **kwargs)

    monkeypatch.setattr(step13.tools_lib, 'run_pool', record)
    step13.count_gaps_cpu(valid, *outputs, n_para=4, n_para_gap=1)
    assert calls == [(3, 1)]
    for out, ref in zip(outputs, expected):
        np.testing.assert_array_equal(out[..., valid], ref)
    assert np.isnan(outputs[0][1::2]).all()
    assert not outputs[1][:, 1::2].any()


@pytest.mark.parametrize('value', ['0', '-2', 'bad'])
def test_invalid_gap_workers(step13, value, capsys):
    assert step13.main(['step13', '--n_para_gap', value]) == 2
    assert 'positive integer' in capsys.readouterr().err


@pytest.mark.smoke
def test_step13_gap_option(ts13, geocml, run_script):
    tsdir = geocml.workdir / 'TS_gap_serial'
    shutil.copytree(ts13, tsdir)
    run_script('LiCSBAS13_sb_inv.py', '-d', 'GEOCml1', '-t', tsdir.name,
               '--n_para', '1', '--n_para_gap', '1', cwd=geocml.workdir)
    with h5py.File(ts13 / 'cum.h5') as ref, h5py.File(tsdir / 'cum.h5') as got:
        for name in ('cum', 'vel', 'gap'):
            np.testing.assert_array_equal(got[name][()], ref[name][()])
