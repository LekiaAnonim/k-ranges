"""This is the check of the rate network (minimal/rate_studies.py and minimal/rate_network.py).

1. A test network with known values: three rates, six consistent blocks and one wrong block (its values are 1.0 in
   ln k above the true k, with u_sys 0.2). The worst-offender loop must give the wrong block the largest factor, and
   each covered value must agree with the true value within 2 standard deviations.
2. The weak term: with WEAK_SIGMA 10 times larger, each covered value of the test network moves by less than
   WEAK_LIMIT of its standard deviation.
3. Three ReSpecTh files, converted by hand: k00000001 (mol-1 cm3 s-1, the direction of the key), k00000003
   (molecule-1 cm3 s-1) and k00000023 (H + H2O = OH + H2, the reverse of the key H2 + OH <=> H + H2O). For the reverse
   file, the hand conversion takes Kc from Cantera's forward and reverse rate constants of the core reaction, not
   from parameter_space.ln_kc_of. Each value must agree with the code within SAME_LIMIT.
4. The screen must leave out the 43 values of k00000018 at 504, 558, 643, 741 and 932 K (k = 1.3e-09 at 504 K, about
   e^13 too high) and the 6 entry errors of k00000023 (for example 6.7e+014 at 1325 K), and nothing else from these
   two files. The single values of k00000018 at 880, 897 and 907 K are plausible and stay.
5. When results/network exists (a step 4 with rate_network: true), at each anchor with a network value, the allowed
   range must contain the network range and every published value, and low_from and high_from must name the end
   that sets it.
6. The provenance of the test network (rate_network.shares_along): for each covered anchor, the shares along the unit
   vector must equal Network.share within SAME_LIMIT, and for each covered anchor and each Ea between two covered
   anchors, the shares of the blocks and of the weak term must add up to 1 within SAME_LIMIT.
usage (from k_ranges): K_RANGES_JOB=<job file> python -m checks.check_rate_network
"""
import numpy as np
import pandas as pd

from minimal import core
from minimal import parameter_space as space
from minimal import rate_network
from minimal import rate_studies

SAME_LIMIT = 1e-9
WEAK_LIMIT = 0.01


def test_blocks(rng, anchors):
    """Return the blocks of the test network, the true ln k of each rate and the index of the wrong block."""
    truth = {("A", "ln k"): (30.0, 0.5, 2.0), ("B", "ln k"): (25.0, 1.0, 5.0), ("C", "ln k"): (28.0, 0.0, 1.0)}
    true_ln_k = lambda rate, t: truth[rate][0] + truth[rate][1] * np.log(t / 1000) - truth[rate][2] * (1000 / t - 1)
    blocks, wrong = [], None
    plan = [("A", 950, 2600, 0.0), ("A", 1100, 1800, 0.0), ("A", 1300, 2400, 1.0), ("B", 950, 1500, 0.0),
            ("B", 1200, 2600, 0.0), ("C", 900, 2600, 0.0), ("C", 1000, 2000, 0.0)]
    for number, (key, lowest, highest, shift) in enumerate(plan):
        t = np.linspace(lowest, highest, 12)
        point_sigma, u_sys = np.full(12, 0.05), 0.2
        level = rng.normal(0, u_sys / 2) if shift == 0 else shift
        ln_k = true_ln_k((key, "ln k"), t) + level + rng.normal(0, point_sigma)
        blocks.append(rate_studies.Block(f"test {number}", key, "ln k", "experiment", [f"t{number}"], "test", t,
                                         ln_k, point_sigma, np.full(12, u_sys / 2), "test"))
        if shift:
            wrong = number
    return blocks, true_ln_k, wrong


def check_test_network():
    """Items 1 and 2."""
    anchors = np.array([1000.0, 1437.2537985368597, 2554.0])
    blocks, true_ln_k, wrong = test_blocks(np.random.default_rng(1), anchors)
    shape = lambda key, kind, t: np.full(len(np.atleast_1d(t)), 27.0)           # a flat shape: the form alone
    network = rate_network.solve(blocks, anchors, shape)
    worst = int(np.argmax(network.factor))
    print(f"1. Joint fit of invented data with known true k ({len(blocks)} studies on {len(network.rates)} rate "
          f"constants). Study {wrong} is wrong on purpose (+1.0 in ln k).")
    print(f"   The fit enlarged the uncertainty of the studies by these factors: "
          f"{', '.join(f'{f:.2f}' for f in network.factor)} ({network.adjustments} steps). "
          f"The largest enlargement is on study {worst}.")
    assert worst == wrong, "the fit did not enlarge the uncertainty of the wrong study the most"
    largest = 0.0
    for r, rate in enumerate(network.rates):
        for a, anchor in enumerate(anchors):
            j = 3 * r + a
            if network.covered[j]:
                distance = abs(network.value[j] - true_ln_k(rate, anchor)) / np.sqrt(network.covariance[j, j])
                largest = max(largest, distance)
    print(f"   Every fitted k is within {largest:.2f} standard deviations of the true k (the limit is 2).")
    assert largest <= 2, "a fitted k is more than 2 standard deviations from the true k"
    saved = rate_network.WEAK_SIGMA
    rate_network.WEAK_SIGMA = 10 * saved
    wider = rate_network.solve(blocks, anchors, shape)
    rate_network.WEAK_SIGMA = saved
    move = np.max(np.abs(wider.value - network.value)[network.covered] / np.sqrt(np.diag(network.covariance))[network.covered])
    print(f"2. The loose prior at the mean of the mechanisms (standard deviation {rate_network.WEAK_SIGMA:g} in ln k) "
          f"does not set the fitted k: with a prior 10 times looser, each fitted k moves by at most {move:.2e} "
          f"standard deviations (the limit is {WEAK_LIMIT:g}).")
    assert move < WEAK_LIMIT
    check_provenance(network, anchors)


def check_provenance(network, anchors):
    """Item 6."""
    largest_difference, largest_sum_error, count = 0.0, 0.0, 0
    for r in range(len(network.rates)):
        for a in range(len(anchors)):
            j = 3 * r + a
            if not network.covered[j]:
                continue
            c = np.zeros(len(network.value))
            c[j] = 1.0
            shares, weak = rate_network.shares_along(network, c)
            largest_difference = max(largest_difference, np.max(np.abs(shares - network.share[:, j])))
            largest_sum_error = max(largest_sum_error, abs(shares.sum() + weak - 1))
            count += 1
            if a + 1 < len(anchors) and network.covered[j + 1]:
                c = np.zeros(len(network.value))
                c[j + 1], c[j] = 1.0, -1.0
                shares, weak = rate_network.shares_along(network, c)
                largest_sum_error = max(largest_sum_error, abs(shares.sum() + weak - 1))
                count += 1
    print(f"6. Contribution of each study to the uncertainty of a fitted k or Ea ({count} quantities): two ways of "
          f"computing it differ by at most {largest_difference:.1e}, and the contributions add up to 1 within "
          f"{largest_sum_error:.1e} (the limit is {SAME_LIMIT:g}).")
    assert largest_difference < SAME_LIMIT and largest_sum_error < SAME_LIMIT


def gases_of_cores():
    """Return {mechanism: (Cantera solution, core reactions by key)}."""
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    return {name: (space.load_core_with_atct(name), space.core_reactions_by_key(reactions, name))
            for name in core.MECHANISMS}, reactions


def check_conversions(gases, keys):
    """Item 3."""
    avogadro = 6.02214076e23
    one, _ = rate_studies.respecth_file(space.RESPECTH_FOLDER / "k00000001.xml", keys)
    three, _ = rate_studies.respecth_file(space.RESPECTH_FOLDER / "k00000003.xml", keys)
    reverse, _ = rate_studies.respecth_file(space.RESPECTH_FOLDER / "k00000023.xml", keys)
    code = lambda study: (np.log(study["k"]) + rate_studies.ln_unit_factor(study["units"])[1]
                          + (0 if study["direction"] == 1 else space.mean_ln_kc(gases, study["key"],
                                                                                 study["temperature"])))
    assert one["key"] == "H + O2 <=> O + OH" and one["direction"] == 1
    differences = [np.max(np.abs(code(one) - np.log(one["k"]))),
                   np.max(np.abs(code(three) - np.log(three["k"] * avogadro)))]
    assert reverse["key"] == "H2 + OH <=> H + H2O" and reverse["direction"] == -1
    by_hand = []
    for t, k in zip(reverse["temperature"], reverse["k"]):
        ln_kc = []
        for gas, by_key in gases.values():
            index, direction = by_key[reverse["key"]][0]
            gas.TP = t, 101325.0
            forward, backward = gas.forward_rate_constants[index], gas.reverse_rate_constants[index]
            ln_kc.append(direction * np.log(forward / backward))       # no change of moles: no unit factor
        by_hand.append(np.log(k * avogadro) + np.mean(ln_kc))
    differences.append(np.max(np.abs(code(reverse) - np.array(by_hand))))
    print(f"3. Unit and direction conversion of three ReSpecTh files, compared with a conversion by hand "
          f"(the limit is {SAME_LIMIT:g} in ln k): k00000001 (cm3/mol/s) {differences[0]:.1e}; k00000003 "
          f"(cm3/molecule/s) {differences[1]:.1e}; k00000023 (reverse reaction, through Kc) {differences[2]:.1e}")
    assert max(differences) < SAME_LIMIT
    return one, reverse


def check_screen(gases, keys, anchors, colliders):
    """Item 4."""
    studies = [rate_studies.respecth_file(space.RESPECTH_FOLDER / f"{f}.xml", keys)[0] for f in ("k00000018", "k00000023")]
    ln_k_in_key = lambda key, direction, t, ln_k: ln_k if direction == 1 else ln_k + space.mean_ln_kc(gases, key, t)
    published = lambda key, kind, t: space.published_of_each(gases, key, kind, t)
    blocks = rate_studies.make_blocks(studies, {}, {"experiment_u_sys": 0.262, "theory_barrier_kcal": 1.0}, colliders,
                                      ln_k_in_key, published, (1.0, 1e9))          # no window in this test
    screened = {(f, t) for b in blocks for f, t, reason in b.left_out if reason.startswith("screen")}
    eighteen = {t for f, t in screened if f == "k00000018"}
    twenty_three = sorted(t for f, t in screened if f == "k00000023")
    print(f"4. Values left out as suspected entry errors (far from every mechanism): k00000018 at "
          f"{', '.join(f'{t:.0f}' for t in sorted(eighteen))} K; k00000023, {len(twenty_three)} values at "
          f"{', '.join(f'{t:.0f}' for t in twenty_three)} K. These are the expected values, and no others.")
    count = sum(f == "k00000018" for b in blocks for f, t, reason in b.left_out if reason.startswith("screen"))
    assert eighteen == {504.0, 558.0, 643.0, 741.0, 932.0} and count == 43, "the screen of k00000018 is not right"
    assert twenty_three == [1325.0, 1340.0, 1369.0, 1417.0, 1429.0, 1818.0]


def check_allowed_ranges():
    """Item 5."""
    table = pd.read_csv(space.OUT / "parameters.csv")
    if "network_value" not in table:
        print("5. parameters.csv has no joint-fit columns (rate_network: false): nothing to check")
        return
    rows = table[table.network_value.notna()]
    published = rows[list(core.MECHANISMS)]
    assert np.all(rows.allowed_low <= np.fmin(rows.network_low, published.min(axis=1)) + 1e-12)
    assert np.all(rows.allowed_high >= np.fmax(rows.network_high, published.max(axis=1)) - 1e-12)
    assert np.all((rows.low_from == "network") == (rows.network_low <= published.min(axis=1)))
    assert np.all((rows.high_from == "network") == (rows.network_high >= published.max(axis=1)))
    print(f"5. Allowed ranges at the {len(rows)} fit temperatures where the joint fit gives k: each range contains "
          f"the joint fit +/- {space.NETWORK_SIGMAS:g} standard deviations and the value of every mechanism. At "
          f"{((rows.low_from == 'published') | (rows.high_from == 'published')).sum()} of them a mechanism value "
          f"is outside the joint fit range, and the allowed range is wider to contain it.")


def main():
    check_test_network()
    gases, reactions = gases_of_cores()
    keys = sorted(reactions.key.unique())
    measured = pd.read_csv(core.MEASUREMENTS)
    anchors = space.anchor_temperatures(measured)
    reference, others = space.colliders(measured)
    check_conversions(gases, keys)
    check_screen(gases, keys, anchors, [reference, *others])
    check_allowed_ranges()
    print("all checks pass")


if __name__ == "__main__":
    main()
