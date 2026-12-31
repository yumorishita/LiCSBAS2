"""Gap and loop counting of step 13 against a naive pixel-by-pixel count."""
import importlib.util

import numpy as np
import pytest

import LiCSBAS_inv_lib as inv_lib
import LiCSBAS_loop_lib as loop_lib
import synth

CHAIN = ['{}_{}'.format(a, b) for a, b in zip(synth.IMDATES,
                                              synth.IMDATES[1:])]


@pytest.fixture
def step13(repo_root):
    spec = importlib.util.spec_from_file_location(
        'step13', repo_root / 'bin' / 'LiCSBAS13_sb_inv.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def count_naive(valid, ifgdates):
    """Count at a pixel from the dates only, without G and Aloop."""
    ifgs = [tuple(ifgd.split('_')) for ifgd, v in zip(ifgdates, valid) if v]
    gap = [not any(p <= im1 and im2 <= s for p, s in ifgs)
           for im1, im2 in zip(synth.IMDATES, synth.IMDATES[1:])]
    inloop = set()
    for p, s in ifgs:
        for im in synth.IMDATES:
            if (p, im) in ifgs and (im, s) in ifgs:
                inloop |= {(p, s), (p, im), (im, s)}
    return sum(gap), gap, len(ifgs) - len(inloop)


@pytest.mark.parametrize('ifgdates', [synth.IFGDATES, CHAIN],
                         ids=['loops', 'no_loop'])
def test_count_gaps(step13, ifgdates):
    """Every combination of valid ifgs, split into uneven chunks."""
    n_ifg = len(ifgdates)
    valid = (np.arange(2**n_ifg)[:, None] >> np.arange(n_ifg)) & 1 == 1
    step13.G = inv_lib.make_sb_matrix(ifgdates)
    step13.Aloop = loop_lib.make_loop_matrix(ifgdates)
    assert (len(step13.Aloop) == 0) == (ifgdates is CHAIN)
    step13.unwpatch = np.where(valid, np.float32(1), np.float32(np.nan))
    step13.n_para_gap = 3

    chunks = [step13.count_gaps_wrapper(i) for i in range(3)]
    n_gap, gap, n_ifg_noloop = [np.concatenate(c, axis=-1)
                                for c in zip(*chunks)]

    expected = [count_naive(v, ifgdates) for v in valid]
    np.testing.assert_array_equal(n_gap, [e[0] for e in expected])
    np.testing.assert_array_equal(gap.T, [e[1] for e in expected])
    np.testing.assert_array_equal(n_ifg_noloop, [e[2] for e in expected])
