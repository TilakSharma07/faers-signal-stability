"""Reporting odds ratio and the signal rule, isolated so they can be tested.

2x2 contingency table for one drug-event pair in one time window:

                     event E      not E
    drug D               a          b
    not D                c          d

ROR = (a*d) / (b*c)
SE(ln ROR) = sqrt(1/a + 1/b + 1/c + 1/d)       (Woolf)
95% CI = exp(ln ROR +/- 1.96 * SE)

A pair is called a *signal* when the lower bound of the 95% CI exceeds 1 and
at least MIN_CASES reports support it. This is the criterion in common use for
spontaneous-reporting databases; the case floor exists because the CI is
unusable at very small a.
"""
import numpy as np

MIN_CASES = 3
Z = 1.96


def cells(a, n_drug, n_event, n_total):
    """Expand marginal counts into the four cells of the 2x2 table."""
    b = n_drug - a
    c = n_event - a
    d = n_total - n_drug - n_event + a
    return a, b, c, d


def ror(a, b, c, d):
    return (a * d) / (b * c)


def ci(a, b, c, d, z=Z):
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    point = np.log(ror(a, b, c, d))
    return np.exp(point - z * se), np.exp(point + z * se)


def is_signal(a, b, c, d, min_cases=MIN_CASES):
    lo, _ = ci(a, b, c, d)
    return bool((lo > 1) and (a >= min_cases))
