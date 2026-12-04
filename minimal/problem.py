"""The parts that the minimal steps 8, 9 and 10 share: one mechanism with its active parameters and a set of
measurements, direct simulation at points of the active parameters, the fit test and the slopes.

A point p is a vector of the active parameters. Every other parameter stays at its published value. The miss of
measurement i at p is miss_i(p) = ln tau_sim,i(p) - ln tau_meas,i. Measurement i fits at p when |miss_i(p)| <= u_i,
with u_i its measurement uncertainty (2 sigma). A failed simulation gives a miss of nan, and nan does not fit.
"""
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from minimal import sensitivities as sens


@dataclass
class Problem:
    """One mechanism, its active parameters (rows of the parameters table) and the measurements that a step
    simulates (rows of the measurements table)."""
    name: str
    rows: np.ndarray
    parameters: pd.DataFrame
    measurements: pd.DataFrame
    kinds: np.ndarray = field(init=False)
    low: np.ndarray = field(init=False)
    high: np.ndarray = field(init=False)
    width: np.ndarray = field(init=False)
    published: np.ndarray = field(init=False)
    u: np.ndarray = field(init=False)
    ln_measured: np.ndarray = field(init=False)

    def __post_init__(self):
        self.kinds = self.parameters.kind[self.rows].to_numpy()
        self.low = self.parameters.allowed_low[self.rows].to_numpy()
        self.high = self.parameters.allowed_high[self.rows].to_numpy()
        self.width = self.high - self.low
        self.published = self.parameters.loc[self.rows, self.name].to_numpy()
        self.u = self.measurements.uncertainty_2sigma.to_numpy()
        self.ln_measured = np.log(self.measurements.delay_s.to_numpy())

    @property
    def stem(self):
        return core.core_file(self.name).stem


def problem_of(name, parameter_rows=None, measurement_rows=None, active_limit=sens.ACTIVE_LIMIT):
    """Return the problem of a mechanism. Without parameter_rows, the active parameters of step 7 at active_limit are
    used. Without measurement_rows, every measurement is used."""
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    rows = sens.active_rows(name, active_limit) if parameter_rows is None else np.asarray(parameter_rows)
    if measurement_rows is not None:
        measurements = measurements.loc[list(measurement_rows)]
    return Problem(name, rows, parameters, measurements)


def with_measurements(problem, measurement_rows):
    """Return the same problem with only the measurements measurement_rows."""
    return Problem(problem.name, problem.rows, problem.parameters, problem.measurements.loc[list(measurement_rows)])


def misses(pool, problem, points):
    """Return the miss of each measurement at each point (points x measurements), by direct simulation."""
    full = [fit_test.point_of(problem.parameters, problem.name, problem.rows, p) for p in np.atleast_2d(points)]
    return fit_test.ln_delays(pool, problem.name, full, problem.measurements) - problem.ln_measured


def fits(miss, problem):
    """Return True for each measurement that fits: |miss| <= u."""
    return fit_test.fits(miss, problem.u)


def slopes(pool, problem, p, miss_at_p):
    """Return S = d miss / d p (measurements x active parameters) at p by forward differences,
    (miss(p + h e_j) - miss(p)) / h, with the steps h of step 7."""
    steps = np.where(problem.kinds == "F_cent", sens.STEP_FCENT, sens.STEP_LN)
    moved = p[None, :] + np.diag(steps)
    return ((misses(pool, problem, moved) - miss_at_p[None, :]) / steps[:, None]).T


def central_slopes(pool, problem, p):
    """Return S = d miss / d p (measurements x active parameters) at p by central differences,
    (miss(p + h e_j) - miss(p - h e_j)) / 2h, with the steps h of step 7. The error of a forward difference is about
    the curvature times h. The error of a central difference is about the third derivative times h^2. A central
    difference needs 2n simulations of each measurement, and a forward difference needs n."""
    steps = np.where(problem.kinds == "F_cent", sens.STEP_FCENT, sens.STEP_LN)
    moved = misses(pool, problem, np.vstack([p[None, :] + np.diag(steps), p[None, :] - np.diag(steps)]))
    n = len(p)
    return ((moved[:n] - moved[n:]) / (2 * steps[:, None])).T
