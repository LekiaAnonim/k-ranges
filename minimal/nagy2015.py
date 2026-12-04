"""This module gives the prior uncertainty f(T) of Nagy et al. 2015 (Combust. Flame 162, 2059;
references/nagy2015.pdf), Table 2.

ln k = alpha + n ln T - eps / T, with A in cm, mol, s and eps = E/R in K (Eq. 2). A row with a normal distribution (N)
gives the covariance of (alpha, n, eps): sigma_alpha, sigma_n, sigma_eps, r_alpha_n, r_alpha_eps, r_n_eps. Then:
  sigma_kappa(T)^2 = theta^T Sigma theta, theta = (1, ln T, -1/T)                                   (Eq. 7)
  f(T) = 3 sigma_kappa(T) / ln 10                                                                 (Eq. 6, m = 3)
A row with a uniform distribution (U) gives a constant f (sigma_alpha = f ln 10 / 3). R13 and R19 are the sum of two
Arrhenius terms, and f is given for 800-2500 K. The prior range of ln k is ln k_mean -+ f ln 10, but only inside the
temperature range of the row.
The numbers are from the PDF page image, because the text layer of the R3 row has lost the minus signs of r_alpha_n
and r_n_eps. Only the reactions of the k_ranges core with k or k_inf are here. The low-pressure limits of Nagy 2015
(R2, R9LPL, R10, R12, R18) are for N2 as the bath gas, not Ar, so we do not use them.
"""
import numpy as np

LN10 = np.log(10)

# key (direction of results/core/reactions.csv), kind: (Nagy row, its direction relative to the key,
#   [(alpha, n, eps_K), ...] (summed), covariance (sigma_alpha, sigma_n, sigma_eps, r_an, r_ae, r_ne) or None,
#   uniform f or None, T range of validity (K), f range in Table 2 (for the check))
TABLE_2 = {
    ("H + O2 <=> O + OH", "ln k"): ("R1", +1, [(32.964, -0.097, 7560)],
                                 (5.272943, 0.656768, 800.271137, -0.999825, 0.994015, -0.995883), None,
                                 (800, 2700), (0.208, 0.321)),
    ("H2 + O <=> H + OH", "ln k"): ("R3", +1, [(10.832, 2.67, 3165)],
                                 (2.163163, 0.270921, 195.359196, -0.998598, 0.996922, -0.999675), None,
                                 (300, 2500), (0.152, 0.210)),
    ("H2 + OH <=> H + H2O", "ln k"): ("R4", +1, [(19.195, 1.52, 1740)],
                                   (2.143215, 0.286297, 171.362012, -0.996541, 0.991819, -0.977786), None,
                                   (300, 2500), (0.103, 0.308)),
    ("H + H2O2 <=> H2 + HO2", "ln k"): ("R5", +1, [(23.791, 1.00, 3019)], None, 0.6, (300, 2500), (0.6, 0.6)),
    ("H + HO2 <=> OH + OH", "ln k"): ("R6", +1, [(31.891, 0.0, 148)],
                                   (0.405607, 0.0, 97.899418, 0.0, 0.996676, 0.0), None,
                                   (500, 2000), (0.275, 0.465)),
    ("H + HO2 <=> H2 + O2", "ln k"): ("R7", +1, [(15.113, 2.09, -730)],
                                   (5.872579, 0.706624, 612.533182, -0.999948, 0.993870, -0.994472), None,
                                   (500, 2000), (0.277, 0.529)),
    ("HO2 + OH <=> H2O + O2", "ln k"): ("R8", +1, [(30.834, 0.0, -250)],
                                     (2.663322, 0.320701, 230.310542, -0.989621, 0.965621, -0.918243), None,
                                     (500, 2500), (0.387, 0.468)),
    ("H2O2 <=> OH + OH", "ln k_inf"): ("R9HPL", -1, [(32.236, -0.37, 0)],
                                    (9.709683, 1.263507, 868.633251, -0.997625, 0.899442, -0.867206), None,
                                    (500, 2000), (0.408, 0.703)),
    ("OH + OH <=> H2O + O", "ln k"): ("R11", +1, [(10.419, 2.42, -970)],
                                   (2.588877, 0.347312, 197.878874, -0.997980, 0.999998, -0.998115), None,
                                   (300, 2500), (0.177, 0.347)),
    ("HO2 + HO2 <=> H2O2 + O2", "ln k"): ("R13", +1, [(25.606, 0.0, -820), (33.676, 0.0, 6030)], None, 0.4,
                                       (800, 2500), (0.4, 0.4)),
    ("H + H2O2 <=> H2O + OH", "ln k"): ("R14", +1, [(30.813, 0.0, 1998)], None, 0.4, (300, 2500), (0.4, 0.4)),
    ("H2O2 + OH <=> H2O + HO2", "ln k"): ("R19", +1, [(28.185, 0.0, 160), (31.960, 0.0, 3658)], None, 0.3,
                                       (800, 2500), (0.3, 0.3)),
}


def f_prior(row, temperatures):
    """Return f(T) of a Table 2 row (Eqs. 6 and 7)."""
    t = np.asarray(temperatures, dtype=float)
    covariance, uniform = row[3], row[4]
    if covariance is None:
        return np.full_like(t, uniform)
    s_a, s_n, s_e, r_an, r_ae, r_ne = covariance
    ln_t, inv_t = np.log(t), 1 / t
    variance = (s_a ** 2 + (s_n * ln_t) ** 2 + (s_e * inv_t) ** 2 + 2 * r_an * s_a * s_n * ln_t
                - 2 * r_ae * s_a * s_e * inv_t - 2 * r_ne * s_n * s_e * ln_t * inv_t)
    return 3 * np.sqrt(variance) / LN10


def ln_k_mean(row, temperatures):
    """Return ln k of the mean Arrhenius parameters (the sum of the terms), in cm, mol and s, in the
    direction of the Nagy row."""
    t = np.asarray(temperatures, dtype=float)
    return np.log(sum(np.exp(alpha + n * np.log(t) - eps / t) for alpha, n, eps in row[2]))


def inside(row, temperatures):
    """Return True at the temperatures inside the range of validity of the row."""
    low, high = row[5]
    t = np.asarray(temperatures, dtype=float)
    return (t >= low) & (t <= high)
