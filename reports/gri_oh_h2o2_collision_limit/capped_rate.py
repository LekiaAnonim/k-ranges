"""A Cantera rate that is the sum of two Arrhenius terms, capped at the Lennard-Jones collision rate constant Z_LJ(T)
of the two reactants: k = min(k1 + k2, Z_LJ). With mode 'zero' the rate is 0 (the second duplicate entry)."""
import cantera as ct
import numpy as np

AVOGADRO = 6.02214076e23          # 1/mol
BOLTZMANN_CGS = 1.380649e-16      # erg/K


def omega22(reduced_t):
    """Return the collision integral Omega(2,2)* of Neufeld et al. (1972)."""
    return (1.16145 * reduced_t ** -0.14874 + 0.52487 * np.exp(-0.77320 * reduced_t)
            + 2.16178 * np.exp(-2.43787 * reduced_t))


def collision_rate_si(t, sigma_angstrom, epsilon_k, reduced_mass_g_per_mol):
    """Return Z_LJ(T) in m3/kmol/s."""
    mu = reduced_mass_g_per_mol / AVOGADRO
    z_cgs = (AVOGADRO * np.pi * (sigma_angstrom * 1e-8) ** 2 * np.sqrt(8 * BOLTZMANN_CGS * t / (np.pi * mu))
             * omega22(t / epsilon_k))                                   # cm3/mol/s
    return z_cgs * 1e-3


class StateData(ct.ExtensibleRateData):
    def update(self, gas):
        """Store the temperature; return True only when it changed."""
        changed = getattr(self, "T", None) != gas.T
        self.T = gas.T
        return changed


@ct.extension(name="capped-collision", data=StateData)
class CappedRate(ct.ExtensibleRate):
    def set_parameters(self, node, units):
        """Read mode, terms ([[A, b, Ea], ...] in SI), sigma_angstrom, epsilon_k and reduced_mass."""
        self.mode = node["mode"]
        self.terms = [list(t) for t in node["terms"]] if self.mode == "total" else []
        self.sigma, self.epsilon, self.mu = node["sigma_angstrom"], node["epsilon_k"], node["reduced_mass"]

    def eval(self, data):
        if self.mode == "zero":
            return 0.0
        t = data.T
        k = sum(a * t ** b * np.exp(-ea / (ct.gas_constant * t)) for a, b, ea in self.terms)
        return float(min(k, collision_rate_si(t, self.sigma, self.epsilon, self.mu)))
