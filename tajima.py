"""Tajima's D: one number that compares two estimates of the same thing.

Under a neutral, constant-size population, the number of segregating sites and
the average pairwise difference both estimate theta = 4*Ne*mu. When they
disagree, something has happened — a sweep, a bottleneck, an expansion, or
balancing selection. D measures the disagreement; it does not say which.
"""
import numpy as np


# Population size histories, read backwards in time from the present, in
# units of 2*N0 generations. (end_of_epoch, relative size).
HISTORIES = {
    "neutral":   [(np.inf, 1.00)],
    "expansion": [(0.5, 1.00), (np.inf, 0.05)],   # 20x growth half a time unit ago
    "bottleneck": [(0.05, 1.00), (0.15, 0.02), (np.inf, 1.00)],
}


def coalescent_haplotypes(rng, n, theta, model="neutral", strength=4.0):
    """Simulate n sequences under a coalescent model; return an (n x S) matrix
    of derived alleles.

    model:
      neutral     constant-size Kingman coalescent
      expansion   recent 20-fold growth
      bottleneck  a brief, severe crash in the recent past
      sweep       star genealogy: every lineage coalesces at one recent point
      structure   two clades that only join `strength` time units ago, which is
                  what balancing selection and unrecognised population
                  structure both look like
    """
    leaves = [frozenset([i]) for i in range(n)]
    if model == "sweep":
        branches = [(leaf, 0.1) for leaf in leaves]
    elif model == "structure":
        half = n // 2
        groups = [list(range(half)), list(range(half, n))]
        branches = []
        for g in groups:
            branches += _coalesce(rng, [frozenset([i]) for i in g],
                                  HISTORIES["neutral"])[0]
            branches.append((frozenset(g), strength))
    else:
        branches, _ = _coalesce(rng, leaves, HISTORIES[model])

    cols = []
    for members, length in branches:
        for _ in range(rng.poisson(theta / 2 * length)):
            col = np.zeros(n, dtype=np.int8)
            col[sorted(members)] = 1
            cols.append(col)
    if not cols:
        return np.zeros((n, 0), dtype=np.int8)
    return np.array(cols).T


def _coalesce(rng, lineages, history):
    """Kingman's coalescent with a piecewise-constant population size.

    With k lineages and relative size N, pairs coalesce at rate
    k(k-1)/2 / N. A smaller N means a faster rate, which is why a bottleneck
    collapses a genealogy. The waiting time is drawn as a unit exponential and
    then "spent" epoch by epoch, which handles the rate changing mid-wait.
    """
    lineages = list(lineages)
    branches, clock = [], 0.0
    depth = {l: 0.0 for l in lineages}
    while len(lineages) > 1:
        k = len(lineages)
        budget, t = rng.exponential(1.0), clock
        while True:
            n_rel, t_end = _size_at(history, t)
            rate = k * (k - 1) / 2 / n_rel
            span = t_end - t
            if rate * span >= budget:
                t += budget / rate
                break
            budget -= rate * span
            t = t_end
        clock = t
        i, j = sorted(rng.choice(k, size=2, replace=False).tolist())
        a, b = lineages[i], lineages[j]
        branches.append((a, clock - depth[a]))
        branches.append((b, clock - depth[b]))
        merged = a | b
        depth[merged] = clock
        lineages = [l for m, l in enumerate(lineages) if m not in (i, j)] + [merged]
    return branches, clock


def _size_at(history, t):
    """(relative size, end of the epoch containing t)."""
    for t_end, size in history:
        if t < t_end:
            return size, t_end
    return history[-1][1], np.inf


def theta_pi(hap):
    """Average number of pairwise differences. Weighted towards variants at
    intermediate frequency."""
    n = hap.shape[0]
    if hap.shape[1] == 0:
        return 0.0
    counts = hap.sum(axis=0)
    # sum over sites of 2 * p * q * n/(n-1), summed as pair counts
    pair_diffs = counts * (n - counts)
    return float(2 * pair_diffs.sum() / (n * (n - 1)))


def theta_watterson(hap):
    """S / a1. Counts every segregating site equally, however rare."""
    n, s = hap.shape[0], _segregating(hap)
    if s == 0:
        return 0.0
    a1 = np.sum(1.0 / np.arange(1, n))
    return float(s / a1)


def _segregating(hap):
    if hap.shape[1] == 0:
        return 0
    counts = hap.sum(axis=0)
    return int(((counts > 0) & (counts < hap.shape[0])).sum())


def tajimas_d(hap):
    """Difference between the two estimators, divided by its standard
    deviation under neutrality. Returns nan when there is nothing to test."""
    n = hap.shape[0]
    s = _segregating(hap)
    if s < 2:
        return np.nan
    i = np.arange(1, n)
    a1, a2 = float(np.sum(1 / i)), float(np.sum(1 / i ** 2))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n ** 2 + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    var = e1 * s + e2 * s * (s - 1)
    if var <= 0:
        return np.nan
    return float((theta_pi(hap) - s / a1) / np.sqrt(var))


def site_frequency_spectrum(hap):
    """Count of derived alleles at each frequency 1..n-1."""
    n = hap.shape[0]
    counts = hap.sum(axis=0)
    counts = counts[(counts > 0) & (counts < n)]
    return np.bincount(counts, minlength=n)[1:n]
