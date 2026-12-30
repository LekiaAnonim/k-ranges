"""A Troe fall-off rate with a changed F_cent, as a Cantera Python rate (reaction type "troe-fcent-offset").

The verified mechanism files of k_ranges use this rate for a fall-off reaction whose F_cent differs from the
published F_cent. Cantera's own Troe form cannot give this F_cent, because the change has the Arrhenius form
d_alpha + d_n ln T - d_eps / T. The rate is the effective rate constant of the Troe form:
  k = k_inf Pr / (1 + Pr) F,  Pr = k0 [M] / k_inf,  [M] = sum of efficiency_i C_i,
  log10 F = log10 F_cent / (1 + ((log10 Pr + c) / (n - 0.14 (log10 Pr + c)))^2),
  c = -0.4 - 0.67 log10 F_cent,  n = 0.75 - 1.27 log10 F_cent,
  F_cent(T) = (1 - a) exp(-T / T3) + a exp(-T / T1) + exp(-T2 / T) + d_alpha + d_n ln T - d_eps / T,
with F_cent cut to the interval Fcent-limits. A term of the Troe F_cent with T3, T1 or T2 equal to 0 is 0, as in
Cantera.

The parameters of a reaction in the mechanism file are in SI units (m, kmol, s, J/kmol), whatever the units of the
file:
  low-P-rate-constant-SI:  [A, b, Ea] of k0
  high-P-rate-constant-SI: [A, b, Ea] of k_inf
  Troe:                    [a, T3, T1] or [a, T3, T1, T2]
  Fcent-offset:            [d_alpha, d_n, d_eps], d_eps in K
  Fcent-limits:            [lowest F_cent, highest F_cent]
  collider-efficiencies:   the efficiency of each species of the phase in [M] (a field named efficiencies
                           is the field of Cantera's own third-body rates, thus this rate uses another name)
The equation of the reaction has no (+M).

Use: put this file in a folder on the Python path of the program that loads the mechanism, for example the folder
of the mechanism file. The mechanism file loads this module through its section extensions.
"""
import cantera as ct
import numpy as np


R = ct.gas_constant                                  # J/kmol/K


def arrhenius(parameters, t):
    """Return A T^b exp(-Ea / (R T)) in SI units."""
    a, b, ea = parameters
    return a * t ** b * np.exp(-ea / (R * t))


def troe_fcent(troe, t):
    """Return the Troe F_cent(T) = (1 - a) exp(-T/T3) + a exp(-T/T1) + exp(-T2/T)."""
    a, t3, t1, t2 = (list(troe) + [0.0])[:4]
    decay = lambda scale: np.exp(-t / scale) if scale != 0 else 0.0
    return (1 - a) * decay(t3) + a * decay(t1) + (np.exp(-t2 / t) if t2 != 0 else 0.0)


class StateData(ct.ExtensibleRateData):
    def update(self, gas):
        """Keep the temperature, the concentrations and the species names; return True, thus Cantera computes the
        rate again at every call."""
        self.T = gas.T
        self.concentrations = gas.concentrations
        self.species_names = gas.species_names
        return True


@ct.extension(name="troe-fcent-offset", data=StateData)
class TroeFcentOffset(ct.ExtensibleRate):
    def set_parameters(self, node, units):
        """Read the parameters of the reaction (see the module docstring)."""
        self.low = [float(x) for x in node["low-P-rate-constant-SI"]]
        self.high = [float(x) for x in node["high-P-rate-constant-SI"]]
        self.troe = [float(x) for x in node["Troe"]]
        self.offset = [float(x) for x in node["Fcent-offset"]]
        self.limits = [float(x) for x in node["Fcent-limits"]]
        self.efficiencies = {str(k): float(v) for k, v in dict(node["collider-efficiencies"]).items()}
        self.vector = None

    def get_parameters(self, node):
        """Write the parameters of the reaction, thus Cantera can write the mechanism again."""
        node["low-P-rate-constant-SI"] = self.low
        node["high-P-rate-constant-SI"] = self.high
        node["Troe"] = self.troe
        node["Fcent-offset"] = self.offset
        node["Fcent-limits"] = self.limits
        node["collider-efficiencies"] = self.efficiencies

    def fcent(self, t):
        """Return the changed F_cent at temperature t, cut to Fcent-limits."""
        d_alpha, d_n, d_eps = self.offset
        value = troe_fcent(self.troe, t) + d_alpha + d_n * np.log(t) - d_eps / t
        return float(np.clip(value, *self.limits))

    def eval(self, data):
        if self.vector is None:
            self.vector = np.array([self.efficiencies[name] for name in data.species_names])
        t = data.T
        k0, k_inf = arrhenius(self.low, t), arrhenius(self.high, t)
        reduced = max(k0 * float(np.dot(self.vector, data.concentrations)) / k_inf, 1e-300)
        log_fcent = np.log10(max(self.fcent(t), 1e-300))
        c, n = -0.4 - 0.67 * log_fcent, 0.75 - 1.27 * log_fcent
        x = np.log10(reduced) + c
        return k_inf * reduced / (1 + reduced) * 10 ** (log_fcent / (1 + (x / (n - 0.14 * x)) ** 2))
