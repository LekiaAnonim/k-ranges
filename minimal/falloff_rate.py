"""This module gives the Troe fall-off rate of step 5 as a Cantera Python rate, because Cantera's own Troe form cannot
take a change of F_cent.

Each Troe reaction of a core is written in the model without (+M) and with the type "k-ranges-troe". Its rate is the
effective rate constant of Cantera's Troe form:
  k = k_inf Pr / (1 + Pr) F,  Pr = k0 [M] / k_inf,  [M] = sum of efficiency_i C_i,
  log10 F = log10 F_cent / (1 + ((log10 Pr + c) / (n - 0.14 (log10 Pr + c)))^2),
  c = -0.4 - 0.67 log10 F_cent,  n = 0.75 - 1.27 log10 F_cent.
At the published point it gives the same k as Cantera's Troe rate. 
A point of the parameters changes the rate through CHANGES[label], which simulate.Mechanism.set_point writes: the Arrhenius-form changes of k0 and k_inf, a factor on the efficiency of each species, and the change of F_cent (the same Arrhenius-form basis, F_cent inside FCENT_LIMITS).
"""
import cantera as ct
import numpy as np
from minimal import job

FCENT_LIMITS = tuple(float(v) for v in job.setting("parameters", "fcent_limits"))
CHANGES = {}                                     # label -> the change at the current point; no entry means no change


def arrhenius(parameters, change, t):
    """Return A T^b exp(-Ea / RT) times exp(d_alpha + d_n ln T - d_eps / T), in SI units."""
    a, b, ea = parameters
    d_alpha, d_n, d_eps = change
    return a * t ** b * np.exp(-ea / (ct.gas_constant * t) + d_alpha + d_n * np.log(t) - d_eps / t)


def troe_fcent(troe, t):
    """Return F_cent(T) = (1-a) exp(-T/T3) + a exp(-T/T1) + exp(-T2/T); a term with T3 or T1 = 0 is 0, as in Cantera."""
    a, t3, t1, t2 = (list(troe) + [0.0])[:4]
    decay = lambda scale: np.exp(-t / scale) if scale != 0 else 0.0
    return (1 - a) * decay(t3) + a * decay(t1) + (np.exp(-t2 / t) if t2 != 0 else 0.0)


class StateData(ct.ExtensibleRateData):
    def update(self, gas):
        """Store the temperature and the concentrations; return True, thus the rate is computed again every time."""
        self.T = gas.T
        self.concentrations = gas.concentrations
        return True


@ct.extension(name="k-ranges-troe", data=StateData)
class TroeWithChanges(ct.ExtensibleRate):
    def set_parameters(self, node, units):
        """Read the SI parameters that simulate.model_yaml writes: label, low, high, troe, collider_efficiencies."""
        self.label = node["label"]
        self.low, self.high, self.troe = list(node["low"]), list(node["high"]), list(node["troe"])
        self.efficiencies = np.asarray(node["collider_efficiencies"], dtype=float)

    def limits(self, t):
        """Return k0 and k_inf at temperature t, with the change of the current point (SI)."""
        change = CHANGES.get(self.label, {})
        return (arrhenius(self.low, change.get("low", (0.0, 0.0, 0.0)), t),
                arrhenius(self.high, change.get("high", (0.0, 0.0, 0.0)), t))

    def fcent(self, t):
        """Return F_cent at temperature t, with the change of the current point."""
        d_alpha, d_n, d_eps = CHANGES.get(self.label, {}).get("fcent", (0.0, 0.0, 0.0))
        value = troe_fcent(self.troe, t) + d_alpha + d_n * np.log(t) - d_eps / t
        return value if (d_alpha, d_n, d_eps) == (0.0, 0.0, 0.0) else float(np.clip(value, *FCENT_LIMITS))

    def eval(self, data):
        t = data.T
        k0, k_inf = self.limits(t)
        factors = CHANGES.get(self.label, {}).get("efficiency_factors", 1.0)
        third_body = float(np.dot(self.efficiencies * factors, data.concentrations))
        reduced = max(k0 * third_body / k_inf, 1e-300)
        log_fcent = np.log10(max(self.fcent(t), 1e-300))
        c, n = -0.4 - 0.67 * log_fcent, 0.75 - 1.27 * log_fcent
        x = np.log10(reduced) + c
        return k_inf * reduced / (1 + reduced) * 10 ** (log_fcent / (1 + (x / (n - 0.14 * x)) ** 2))
