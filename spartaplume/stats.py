"""Statistics for correlated DSMC samples."""
from __future__ import annotations

import numpy as np


def batch_mean(values, n_batches: int, axis: int = 0):
    """Mean and standard error from ``n_batches`` contiguous equal batches.

    Successive DSMC samples are correlated, so the error of their plain mean is
    too small. Averaging within batches long enough to be nearly independent,
    then taking the spread of the batch means, gives an honest error. The
    leading remainder (the oldest samples) is dropped so the batches are equal.

    Returns ``(mean, std(batch means, ddof=1) / sqrt(n_batches))``: floats for a
    1-D input, arrays otherwise.
    """
    x = np.moveaxis(np.asarray(values, dtype=float), axis, 0)
    if n_batches < 2:
        raise ValueError(f"need at least 2 batches for an error estimate, got {n_batches}")
    n = x.shape[0]
    if n < n_batches:
        raise ValueError(f"{n} values cannot fill {n_batches} batches")
    size = n // n_batches
    kept = x[n - size * n_batches:]
    means = kept.reshape(n_batches, size, *x.shape[1:]).mean(axis=1)
    mean = means.mean(axis=0)
    error = means.std(axis=0, ddof=1) / np.sqrt(n_batches)
    if np.ndim(mean) == 0:
        return float(mean), float(error)
    return mean, error


def halves_z(series) -> float:
    """How far the second half's mean sits from the first's, in standard errors.

    ``(mean2 - mean1) / sqrt(se1**2 + se2**2)``, each half's se being its
    ``std(ddof=1) / sqrt(m)``. For a stationary series of independent batches it is
    close to a Student t with ``len - 2`` degrees of freedom. An odd-length series
    drops its oldest value, so both halves are the same length.
    """
    x = np.asarray(series, dtype=float)
    if x.size < 4:
        raise ValueError(f"need at least 4 values to compare halves, got {x.size}")
    x = x[x.size % 2:]
    first, second = x[: x.size // 2], x[x.size // 2:]
    m = first.size
    se2 = first.var(ddof=1) / m + second.var(ddof=1) / m
    return float((second.mean() - first.mean()) / np.sqrt(se2))
