"""Two-state likelihood for block-end adjacencies on a fixed species tree."""

from __future__ import annotations

from math import expm1


def transition_probabilities(length, gain_rate, loss_rate):
    """Return P(absent→present) and P(present→absent) for one branch."""
    change = -expm1(-(gain_rate + loss_rate) * length)
    rate = gain_rate + loss_rate
    return gain_rate / rate * change, loss_rate / rate * change


def adjacency_posterior(target, postorder, transitions, present, absent, prior):
    """Prune a tree rooted at the target under a stationary, reversible model."""
    likelihood = {}
    for node in postorder:
        if node in present:
            likelihood[node] = (0.0, 1.0)
        elif node in absent:
            likelihood[node] = (1.0, 0.0)
        else:
            p0, p1 = 1.0, 1.0
            for child, gain, loss in transitions[node]:
                c0, c1 = likelihood.pop(child)
                p0 *= (1 - gain) * c0 + gain * c1
                p1 *= loss * c0 + (1 - loss) * c1
                scale = max(p0, p1)
                if scale:
                    p0, p1 = p0 / scale, p1 / scale
            likelihood[node] = (p0, p1)
    p0, p1 = likelihood[target]
    total = p0 * (1 - prior) + p1 * prior
    return p1 * prior / total if total else None
