"""Three-state HMM (B73, SEG, DONOR) along a chromosome: transitions from the genetic map, forward-backward,
optional hysteresis decoding, and runs (tracts).

Transitions: between two neighbouring windows the state changes with probability s = rho * theta, where theta is
the Haldane recombination fraction between the windows and rho scales it for the several meioses of the cross
(clipped to 1e-12 - 0.25). After a change, the new state is chosen in proportion to the prior pi.
"""
import math

import numpy as np


def haldane_theta(d_morgan):
    return 0.5 * (1.0 - math.exp(-2.0 * d_morgan))


def _logsumexp(x, axis):
    m = np.max(x, axis=axis, keepdims=True)
    return np.squeeze(m, axis=axis) + np.log(np.sum(np.exp(x - m), axis=axis))


def log_transitions(theta, pi, rhos):
    """log transition matrices, shape (len(rhos), 3, 3), for one step with recombination fraction theta."""
    pi = np.asarray(pi, float)
    s = np.clip(np.asarray(rhos, float) * theta, 1e-12, 0.25)
    A = s[:, None, None] * (pi[None, None, :] / (1.0 - pi)[None, :, None])
    idx = np.arange(3)
    A[:, idx, idx] = (1.0 - s)[:, None]
    return np.log(A)


def forward_backward(em, thetas, pi, rhos):
    """Forward-backward for every rho and every emission set at once.

    em:     (P, n, 3) log emission probabilities for P parameter values (e.g. the per-pool scale grid)
    thetas: (n,) recombination fraction of the step into each window (thetas[0] is not used)
    pi:     prior / start probabilities (3,)
    rhos:   (R,) switch-rate scales
    Returns (loglik (R, P), states (R, P, n) int8 = most likely state per window).
    """
    em = np.asarray(em, float)
    P, n, _ = em.shape
    R = len(rhos)
    logpi = np.log(np.asarray(pi, float))
    alpha = np.empty((n, R, P, 3))
    c = np.empty((n, R, P))
    a0 = logpi[None, None, :] + em[None, :, 0, :]
    a0 = np.broadcast_to(a0, (R, P, 3))
    c[0] = _logsumexp(a0, 2)
    alpha[0] = a0 - c[0][..., None]
    logA = [None] * n
    for t in range(1, n):
        logA[t] = log_transitions(thetas[t], pi, rhos)                         # (R, 3, 3)
        x = alpha[t - 1][:, :, :, None] + logA[t][:, None, :, :]               # (R, P, i, j)
        at = _logsumexp(x, 2) + em[None, :, t, :]
        c[t] = _logsumexp(at, 2)
        alpha[t] = at - c[t][..., None]
    beta = np.zeros((n, R, P, 3))
    for t in range(n - 2, -1, -1):
        x = logA[t + 1][:, None, :, :] + (em[None, :, t + 1, :] + beta[t + 1])[:, :, None, :]
        beta[t] = _logsumexp(x, 3) - c[t + 1][..., None]
    states = np.argmax(alpha + beta, axis=3).astype(np.int8)                    # (n, R, P)
    return c.sum(0), np.moveaxis(states, 0, 2)


def decode_hysteresis(best_state, R):
    """Smooth a state path: a switch needs R windows in a row in the new state; the switch is then placed at the
    first window of that run."""
    best_state = list(best_state)
    n = len(best_state)
    if n == 0:
        return []
    if R <= 1:
        return best_state[:]
    out = [best_state[0]]
    cur, run_state, run_len = best_state[0], None, 0
    for t in range(1, n):
        s = best_state[t]
        if s == cur:
            run_state, run_len = None, 0
            out.append(cur)
            continue
        if run_state is None or s != run_state:
            run_state, run_len = s, 1
        else:
            run_len += 1
        if run_len >= R:
            cur = run_state
            for k in range(t - run_len + 1, t):
                out[k] = cur
            run_state, run_len = None, 0
        out.append(cur)
    return out


def runs(states, chrom, start, window):
    """Contiguous runs (tracts) per chromosome as (chrom, start, end, state); unscored windows (-1) take the state
    before them."""
    out = []
    for c in dict.fromkeys(chrom):
        idx = np.where(chrom == c)[0]
        x = np.asarray(states)[idx].copy()
        for k in range(len(x)):
            if x[k] < 0:
                x[k] = x[k - 1] if k > 0 else 0
        b0 = 0
        for k in range(1, len(x) + 1):
            if k == len(x) or x[k] != x[b0]:
                out.append((c, int(start[idx[b0]]), int(start[idx[k - 1]]) + window, int(x[b0])))
                b0 = k
    return out
