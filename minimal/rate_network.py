"""The rate network: one solution of all direct and theory studies for the anchors of step 4, as in ATcT.

Active Thermochemical Tables (Ruscic et al., J. Phys. Chem. A 108 (2004) 9979) solve a network of redundant and
partly inconsistent determinations together. This module does the same for rate constants. rate_studies.py gives the
blocks (one source, one key, one kind).

The unknowns. For each rate (key and kind) with a block, the unknowns x are ln k at the anchors of step 4. Between
and near the anchors, ln k(T) is the mean published shape plus one Arrhenius-form change, as in step 4:
    ln k(T) = shape(T) + sum_a w_a(T) (x_a - shape(a)),   w(T) = [1, ln T, -1000/T] B^-1,
with B the same basis at the anchors and shape(T) the mean published ln k of the mechanisms that have the rate. Thus a
value of a block at T is linear in x, and the solution is exact.

The solution. Weighted least squares with the covariance C_b of each block (rate_studies.Block):
    M = sum_b A_b^T C_b^-1 A_b + W,   x = M^-1 (sum_b A_b^T C_b^-1 y_b + W x_0),   cov(x) = M^-1.
W is a weak term at the mean published value x_0 with the standard deviation WEAK_SIGMA (in ln k). It makes M
invertible when the blocks of a rate do not fix all three anchors. It has no visible effect where blocks cover an
anchor (the check measures this), and the network gives a value only at a covered anchor.

The worst offender. The test value of a block is q_b = r_b^T C_b^-1 r_b / chi2_95(n_b), with r_b its residuals and n_b
its number of values. q_b > 1 means that the block is outside its 95 % uncertainty. While the largest q_b is more than
1, the uncertainty of that block becomes OFFENDER_STEP times larger (C_b times OFFENDER_STEP^2), and the network is
solved again. OFFENDER_STEP = 1.02 is about the step of ATcT itself: in ECC/Adsorbate_TN/output2.txt, 101 adjustments
gave factors of 3.7 and 2.4, and 632 adjustments gave a factor of 920 to two offenders (about 2 % for each). The
report gives the factor of each block, thus each block that lost weight.

The provenance. The share of block b in the variance of x_j is (M^-1 A_b^T C_b^-1 A_b M^-1)_jj / (M^-1)_jj, with the
final C_b. The shares and the share of the weak term add up to 1, because M^-1 M M^-1 = M^-1. The same split holds for
a linear combination c . x, for example an apparent activation energy between two anchors (shares_along).

An anchor is covered by a rate when the temperatures of one used block of the rate go across it (lowest <= anchor <=
highest). The network gives a value and a standard deviation only at a covered anchor.
"""
from dataclasses import dataclass

import numpy as np
from scipy.stats import chi2

WEAK_SIGMA = 50.0                 # in ln k
OFFENDER_STEP = 1.02
MOST_ADJUSTMENTS = 20000


def anchor_weights(anchors, temperatures):
    """Return w(T) for each temperature (one row each): ln k(T) - shape(T) = w(T) (x - shape(anchors))."""
    anchors = np.asarray(anchors, dtype=float)
    t = np.atleast_1d(np.asarray(temperatures, dtype=float))
    basis = lambda temps: np.column_stack([np.ones_like(temps), np.log(temps), -1000 / temps])
    return basis(t) @ np.linalg.inv(basis(anchors))


@dataclass
class Network:
    """The solution of the network."""
    rates: list                   # (key, kind) of each rate, in the order of the unknowns
    anchors: np.ndarray
    value: np.ndarray             # x, 3 per rate
    covariance: np.ndarray
    factor: np.ndarray            # the final factor on the uncertainty of each used block
    test: np.ndarray              # the final q_b of each used block
    share: np.ndarray             # blocks x unknowns: the share of each used block in the variance of each unknown
    weak_share: np.ndarray
    covered: np.ndarray           # unknowns: True at a covered anchor
    used: list                    # the blocks with values, in the order of factor, test and share
    adjustments: int
    first_test: np.ndarray        # q_b of each used block before the first adjustment (all factors 1)
    information: list             # A_b^T C_b^-1 A_b of each used block, without its factor
    weak: np.ndarray              # the weak term W

    def index(self, key, kind):
        """Return the indices of the three unknowns of a rate, or None when the network has no block of it."""
        if (key, kind) not in self.rates:
            return None
        start = 3 * self.rates.index((key, kind))
        return np.arange(start, start + 3)


def solve(blocks, anchors, shape):
    """Solve the network of the blocks (module docstring). shape(key, kind, T) gives the mean published ln k."""
    used = [b for b in blocks if len(b.temperature)]
    rates = sorted({(b.key, b.kind) for b in used})
    count = 3 * len(rates)
    x0 = np.concatenate([shape(key, kind, anchors) for key, kind in rates])
    design, target, inverse = [], [], []
    for b in used:
        columns = slice(3 * rates.index((b.key, b.kind)), 3 * rates.index((b.key, b.kind)) + 3)
        w = anchor_weights(anchors, b.temperature)
        A = np.zeros((len(b.temperature), count))
        A[:, columns] = w
        anchor_shape = x0[columns]
        y = b.ln_k - shape(b.key, b.kind, b.temperature) + w @ anchor_shape
        design.append(A)
        target.append(y)
        inverse.append(np.linalg.inv(b.covariance()))
    weak = np.eye(count) / WEAK_SIGMA ** 2
    limit = np.array([chi2.ppf(0.95, len(b.temperature)) for b in used])
    factor = np.ones(len(used))
    information = [A.T @ Ci @ A for A, Ci in zip(design, inverse)]
    right = [A.T @ Ci @ y for A, Ci, y in zip(design, inverse, target)]
    adjustments = 0
    first_test = None
    while True:
        M = weak + sum(I / f ** 2 for I, f in zip(information, factor))
        covariance = np.linalg.inv(M)
        value = covariance @ (weak @ x0 + sum(r / f ** 2 for r, f in zip(right, factor)))
        test = np.array([(y - A @ value) @ Ci @ (y - A @ value) / f ** 2 / q
                         for A, Ci, y, f, q in zip(design, inverse, target, factor, limit)])
        if first_test is None:
            first_test = test.copy()
        worst = int(np.argmax(test)) if len(test) else None
        if worst is None or test[worst] <= 1 or adjustments >= MOST_ADJUSTMENTS:
            break
        factor[worst] *= OFFENDER_STEP
        adjustments += 1
    variance = np.diag(covariance)
    share = np.array([np.diag(covariance @ I @ covariance) / f ** 2 / variance for I, f in zip(information, factor)])
    weak_share = np.diag(covariance @ weak @ covariance) / variance
    covered = np.zeros(count, dtype=bool)
    for b in used:
        start = 3 * rates.index((b.key, b.kind))
        covered[start:start + 3] |= (b.temperature.min() <= anchors) & (anchors <= b.temperature.max())
    return Network(rates, np.asarray(anchors), value, covariance, factor, test, share, weak_share, covered, used,
                   adjustments, first_test, information, weak)


def shares_along(network, direction):
    """Return the share of each used block and the share of the weak term in the variance of direction . x. With
    v = cov(x) c, the share of block b is v^T I_b v / f_b^2 / (c^T cov(x) c), with I_b = A_b^T C_b^-1 A_b and f_b its
    factor, and the share of the weak term is v^T W v / (c^T cov(x) c). The shares add up to 1. With c = e_j, the
    shares are those of the variance of x_j (Network.share)."""
    c = np.asarray(direction, dtype=float)
    v = network.covariance @ c
    variance = c @ v
    blocks = np.array([v @ I @ v / f ** 2 for I, f in zip(network.information, network.factor)]) / variance
    return blocks, float(v @ network.weak @ v / variance)


def anchor_value(network, key, kind, anchor_index):
    """Return the value, the standard deviation and True when the anchor is covered, or None without a block."""
    index = network.index(key, kind)
    if index is None:
        return None
    j = index[anchor_index]
    return network.value[j], float(np.sqrt(network.covariance[j, j])), bool(network.covered[j])


def ratio_value(network, key, collider_kind, reference_kind, anchor_index):
    """Return the value and the standard deviation of ln k0(X) - ln k0(R) at one anchor, and True when both rates
    cover it, or None when one of them has no block."""
    first, second = network.index(key, collider_kind), network.index(key, reference_kind)
    if first is None or second is None:
        return None
    i, j = first[anchor_index], second[anchor_index]
    c = network.covariance
    return (network.value[i] - network.value[j], float(np.sqrt(c[i, i] + c[j, j] - 2 * c[i, j])),
            bool(network.covered[i] and network.covered[j]))
