import itertools
import math

import numpy as np

from kintro.emission import detection, emission_ll, seg_fractions
from kintro.hmm import decode_hysteresis, forward_backward, log_transitions, runs


def brute_force(em, thetas, pi, rho):
    """Exact log-likelihood and posteriors by summing over every state path (tiny n only)."""
    n = em.shape[0]
    paths, lls = [], []
    for path in itertools.product(range(3), repeat=n):
        ll = math.log(pi[path[0]]) + em[0, path[0]]
        for t in range(1, n):
            ll += log_transitions(thetas[t], pi, [rho])[0, path[t - 1], path[t]] + em[t, path[t]]
        paths.append(path); lls.append(ll)
    lls = np.array(lls); tot = np.logaddexp.reduce(lls)
    post = np.zeros((n, 3))
    for p, l in zip(paths, lls):
        for t, s in enumerate(p):
            post[t, s] += math.exp(l - tot)
    return tot, post


def test_forward_backward_matches_brute_force():
    rng = np.random.default_rng(0)
    pi = [0.844, 0.0625, 0.0935]
    em = np.log(rng.random((5, 3)))
    thetas = np.array([0.0, 0.05, 0.2, 0.01, 0.1])
    ll, st = forward_backward(em[None], thetas, pi, [1.5, 3.0])
    for i, rho in enumerate([1.5, 3.0]):
        tot, post = brute_force(em, thetas, pi, rho)
        assert abs(ll[i, 0] - tot) < 1e-9
        assert (st[i, 0] == post.argmax(1)).all()


def test_transitions_rows_sum_to_one():
    A = np.exp(log_transitions(0.01, [0.844, 0.0625, 0.0935], [1.0, 8.0]))
    assert np.allclose(A.sum(2), 1.0)


def test_seg_fractions_and_detection():
    fs, fw = seg_fractions([6])
    assert len(fs) == 11 and abs(fw.sum() - 1) < 1e-12 and abs(fs[5] - 0.5) < 1e-12
    assert abs(detection(0.0, 0.36) - 1) < 1e-12 and abs(detection(1.0, 0.36)) < 1e-12


def test_emissions_prefer_the_right_state():
    fs, fw = seg_fractions([6])
    r = np.array([1.0, 0.66, 0.27])
    e = emission_ll(r, np.full(3, 0.09), np.full(3, 0.27), 0.36, fs, fw, 0.02)
    assert list(e.argmax(1)) == [0, 1, 2]


def test_hysteresis_and_runs():
    assert decode_hysteresis([0, 0, 2, 0, 0, 2, 2, 2, 0], 3) == [0, 0, 0, 0, 0, 2, 2, 2, 2]
    chrom = np.array(["chr1"] * 5); start = np.arange(5) * 100
    assert runs(np.array([0, 0, 2, -1, 0]), chrom, start, 100) == [("chr1", 0, 200, 0), ("chr1", 200, 400, 2), ("chr1", 400, 500, 0)]


def test_end_to_end_on_simulated_pools(tmp_path):
    from kintro.cli import accuracy
    from kintro.simulate import simulate
    from kintro.workflow import run_all
    d = tmp_path / "data"
    asm = simulate(str(d), seed=3, n_chr=2, win_per_chr=200, pools_per_taxon=8)
    calls = run_all(str(d / "pools.tsv"), str(d / "windows"), str(d / "reference"), asm, str(d / "maps"), str(tmp_path / "res"),
                    str(d / "informative" / "windows"), str(d / "informative" / "sets"), log=lambda *_: None,
                    rho_grid="0.5,1.5,3", scale_grid="0.8,1.0,1.2")
    acc, per = accuracy(calls, str(d / "truth" / "states.tsv.gz"))
    assert acc > 0.95, (acc, per)
