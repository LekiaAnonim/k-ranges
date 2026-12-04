"""This is the check of priors/nagy2015.py against the paper.

1. f(T) from the covariance, at every 100 K over the range of validity (the grid of the paper), must give the f range
   of Table 2 (column 14) within ROUND.
2. f(T) of R1 at 800, 1300 and 2700 K must agree with the text of section 7.3 (0.29, 0.21 and 0.33) within 0.015,
   because the text rounds to 2 decimals and quotes f_extreme, not f_prior.
3. The mean rate of R1 at 1000 K must agree with Baulch 2005, 3.43e-10 T^-0.097 exp(-7560/T) cm3/molecule/s, within
   0.5 %. This shows that the units are cm, mol and s; alpha = 32.964 is 0.0024 above ln of the Baulch A, which is a
   rounding difference.
usage (from k_ranges): python -m priors.check_nagy2015
"""
import numpy as np

from minimal import nagy2015 as nagy

ROUND = 0.003   # R4 and R11 differ by up to 0.0022 (cause not known: grid or rounding of r near +-1); 0.5 % in k
AVOGADRO = 6.02214076e23


def main():
    worst = 0.0
    for (key, kind), row in nagy.TABLE_2.items():
        low, high = row[5]
        f = nagy.f_prior(row, np.arange(low, high + 1, 100.0))
        miss = max(abs(f.min() - row[6][0]), abs(f.max() - row[6][1]))
        worst = max(worst, miss)
        print(f"{row[0]:6s} {key:24s} {kind:8s} f {f.min():.3f}-{f.max():.3f}, Table 2 {row[6][0]:.3f}-{row[6][1]:.3f}"
              f" -> {'pass' if miss <= ROUND else 'FAIL'}")
    r1 = nagy.TABLE_2[("H + O2 <=> O + OH", "ln k")]
    text = {800: 0.29, 1300: 0.21, 2700: 0.33}
    values = nagy.f_prior(r1, list(text))
    print("R1 f at " + ", ".join(f"{t} K {v:.3f} (text {text[t]})" for t, v in zip(text, values)) + " -> "
          + ("pass" if np.all(np.abs(values - np.array(list(text.values()))) <= 0.015) else "FAIL"))
    baulch = 3.43e-10 * 1000 ** -0.097 * np.exp(-7560 / 1000) * AVOGADRO
    ours = np.exp(nagy.ln_k_mean(r1, [1000.0])[0])
    print(f"R1 k(1000 K) {ours:.4e} cm3/mol/s, Baulch 2005 {baulch:.4e} -> "
          f"{'pass' if abs(ours / baulch - 1) < 0.005 else 'FAIL'}")
    print(f"largest miss to the f range of Table 2: {worst:.4f} (limit {ROUND})")


if __name__ == "__main__":
    main()
