"""Effect sizes and bootstrap confidence intervals that resample complexes."""

import numpy as np
from scipy import stats

N_BOOTSTRAP = 5000


def cliffs_delta(x, y):
    """P(X > Y) - P(X < Y), computed exactly as 2U / (n_x n_y) - 1 (U with tied pairs counted 1/2)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if len(x) == 0 or len(y) == 0:
        return np.nan
    ranks = stats.rankdata(np.concatenate([x, y]))
    u = ranks[: len(x)].sum() - len(x) * (len(x) + 1) / 2
    return 2 * u / (len(x) * len(y)) - 1


def bootstrap_by_group(groups, statistic, n=N_BOOTSTRAP, seed=0, require=None):
    """Percentile 95 % CI of `statistic(positions)`, resampling whole groups with replacement.

    groups: array of group labels, one per row. statistic and require receive the integer
    row positions of a resample (groups concatenated in drawn order).
    """
    groups = np.asarray(groups)
    labels = list(dict.fromkeys(groups))
    rows = {g: np.flatnonzero(groups == g) for g in labels}
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(n):
        picks = rng.choice(np.array(labels, dtype=object), len(labels), replace=True)
        positions = np.concatenate([rows[g] for g in picks])
        if require is not None and not require(positions):
            continue
        values.append(statistic(positions))
    return np.nanpercentile(values, [2.5, 97.5])
