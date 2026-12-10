"""Step 5 simulates the ignition delay of one measurement, at one point of the parameters, in one mechanism.

Run parameter_space.py first. This step writes the model files to results/simulate/.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 5 and to_step: 5 in the job file
(ROW: a row of results/measurements.csv; step 5 prints its delay at the published point)
"""
import json
import fcntl
import os
import re

import cantera as ct
import numpy as np
import pandas as pd
import yaml

from minimal import core
from minimal import falloff_rate
from minimal import parameter_space as space
from minimal import thermo
from pyteck.simulation import PressureRiseProfile
from minimal import job

OUT = core.RESULTS / "simulate"
EXCITED_OH = core.HERE / "data" / "excited_oh.yaml"
SOMERS_OH_KJ = 37.300          # H(298.15 K) of OH in Somers 2013 (RMG-models PCI2013/225-Somers), the base of OH* thermo
# the largest time step is the measured delay / STEPS_PER_DELAY (step 8 test: 1000 in place of 500 changes ln tau
# by <= 7.3e-4)
STEPS_PER_DELAY = int(job.setting("simulation", "steps_per_delay"))
END_FACTOR = float(job.setting("simulation", "end_factor"))
# of the equilibrium temperature rise at constant volume
IGNITION_FRACTION = float(job.setting("simulation", "ignition_fraction"))
AFTER_IGNITION = float(job.setting("simulation", "after_ignition"))
# of the solver, on mass fractions: OH* peaks near Y = 1e-15, the Cantera default, which made its trace noise
# (step 8a); 1e-20 gives a smooth trace for 19 % more steps
ABSOLUTE_TOLERANCE = float(job.setting("simulation", "absolute_tolerance"))
# the run ends when the signal is this fraction below its highest value so far, at AFTER_IGNITION times the time
# of that value or later
SIGNAL_DROP = float(job.setting("simulation", "signal_drop"))
NO_CHANGE = (0.0, 0.0, 0.0)


# --- the model file ----------------------------------------------------------------------------------------------------

def equation_without_third_body(reaction):
    """Return the equation of a reaction without (+M), for example 'H2O2 <=> 2 OH'."""
    side = lambda species: " + ".join(f"{n:g} {s}" if n != 1 else s for s, n in species.items())
    return f"{side(reaction.reactants)} <=> {side(reaction.products)}"


def model_yaml(name, native=False):
    """Write the model file of a mechanism. Return its path and the split reactions: {index of a three-body reaction
    """
    core_path = thermo.OUT / core.core_file(name).name
    document = yaml.safe_load(core_path.read_text())
    gas = ct.Solution(str(core_path))
    module = yaml.safe_load(EXCITED_OH.read_text())

    atct_oh = pd.read_csv(thermo.OUT / "atct.csv").set_index("formula").at["OH", "dfH_298_kJ_per_mol"]
    shift = (float(atct_oh) - SOMERS_OH_KJ) * 1e6 / ct.gas_constant              # K, added to a6 of NASA-7
    for species in module["species"]:
        for coefficients in species["thermo"]["data"]:
            coefficients[5] += shift
        document["species"].append(species)
    names = [s["name"] for s in document["species"]]
    document["phases"][0]["species"] = names
    for reaction in module["reactions"]:
        tokens = set(re.findall(r"[A-Za-z][A-Za-z0-9*]*", reaction["equation"])) - {"M"}
        if tokens <= set(names):
            if "efficiencies" in reaction:
                reaction["efficiencies"] = {s: e for s, e in reaction["efficiencies"].items() if s in names}
            document["reactions"].append(reaction)

    split = {}
    if not native:
        reference, others = space.colliders(pd.read_csv(core.MEASUREMENTS))
        colliders = [space.species_name(gas, c) for c in [reference, *others]]
        for i, reaction in enumerate(gas.reactions()):
            body = reaction.third_body
            if reaction.reaction_type != "three-body-Arrhenius" or body.name != "M":
                continue
            entry = document["reactions"][i]
            efficiencies = dict(entry.get("efficiencies", {}))
            reactants, products = equation_without_third_body(reaction).split(" <=> ")
            for collider in colliders:
                efficiency = body.efficiencies.get(collider, body.default_efficiency)
                efficiencies[collider] = 0.0
                if efficiency == 0:
                    continue
                twin = [j for j, other in enumerate(gas.reactions()) if other.reaction_type == "three-body-Arrhenius"
                        and other.third_body.name == collider and other.reactants == reaction.reactants
                        and other.products == reaction.products]
                new = {"equation": f"{reactants} + {collider} <=> {products} + {collider}",
                       "rate-constant": dict(entry["rate-constant"])}
                new["rate-constant"]["A"] = float(new["rate-constant"]["A"]) * efficiency
                for j in twin:
                    new["duplicate"] = document["reactions"][j]["duplicate"] = True
                split.setdefault(i, []).append(len(document["reactions"]))
                document["reactions"].append(new)
            entry["efficiencies"] = efficiencies
        document["extensions"] = [{"type": "python", "name": "minimal.falloff_rate"}]
        for i, reaction in enumerate(gas.reactions()):
            if not reaction.reaction_type.startswith("falloff"):
                continue
            if reaction.reaction_type != "falloff-Troe":
                raise ValueError(f"{name}: {reaction.equation}: only Troe fall-off is handled")
            body, rate = reaction.third_body, reaction.rate
            efficiencies = ([body.efficiencies.get(s, body.default_efficiency) for s in names] if body.name == "M"
                            else [1.0 if s == body.name else 0.0 for s in names])
            arrhenius = lambda r: [r.pre_exponential_factor, r.temperature_exponent, r.activation_energy]
            entry = {"equation": equation_without_third_body(reaction), "type": "k-ranges-troe", "label": f"{name}:R{i}",
                     "low": arrhenius(rate.low_rate), "high": arrhenius(rate.high_rate),
                     "troe": [float(c) for c in rate.falloff_coeffs], "collider_efficiencies": efficiencies}
            if document["reactions"][i].get("duplicate"):
                entry["duplicate"] = True
            document["reactions"][i] = entry

    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{core.core_file(name).stem}{'_native' if native else ''}.yaml"
    # MPI workers can initialize the same mechanism concurrently. Lock publication of the shared model and reuse
    # the first complete file; replacing a model that another worker has already opened can fail on shared filesystems
    # (for example, Lustre reports ``Text file busy``).
    lock_path = path.with_suffix(path.suffix + ".lock")
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    with lock_path.open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            if not path.exists():
                temporary.write_text(yaml.safe_dump(document, sort_keys=False, default_flow_style=None, width=120))
                os.replace(temporary, path)
        finally:
            if temporary.exists():
                temporary.unlink()
            fcntl.flock(lock, fcntl.LOCK_UN)
    return path, split


# --- one mechanism at one point ----------------------------------------------------------------------------------------

class Mechanism:
    """One mechanism, its model and its current point of the parameters."""

    def __init__(self, name, parameters, native=False):
        """Load the model of the mechanism; parameters is the table of step 4 (results/parameters/parameters.csv). The
        native model (Cantera's own Troe rate, no split) is only for the published point; it cannot take a point."""
        self.name, self.native = name, native
        path, split = model_yaml(name, native)
        self.model_file = str(path)
        self.gas = ct.Solution(self.model_file)
        self.environment = ct.Reservoir(ct.Solution("air.yaml"), clone=True)   # the other side of the moving wall
        self.volume_profiles = {}               # (file, index) -> the wall velocity of a pressure rise; it needs no rates
        self.equilibria = {}                    # (file, index) -> the temperature rise and the signal rise at
                                                # equilibrium; they need no rates
        self.by_key = {key: members + [(j, direction) for i, direction in members for j in split.get(i, [])]
                       for key, members in space.core_reactions_by_key(pd.read_csv(core.OUT / "reactions.csv"),
                                                                       name).items()}
        self.parameters = parameters[parameters[name].notna()]
        self.labels = {i: f"{name}:R{i}" for i in range(self.gas.n_reactions)
                       if self.gas.reaction(i).reaction_type == "k-ranges-troe"}
        self.originals = {}                                  # the native reactions of the rates, as published
        for key in self.parameters.key.unique():
            for i, _ in self.by_key[key]:
                reaction = self.gas.reaction(i)
                if i in self.labels or reaction.reaction_type.startswith("falloff"):
                    continue
                body = reaction.third_body
                self.originals[i] = (reaction.equation, reaction.rate.pre_exponential_factor,
                                     reaction.rate.temperature_exponent, reaction.rate.activation_energy,
                                     None if body is None else (body.name, dict(body.efficiencies), body.default_efficiency))
        self.point = self.parameters[name]

    def set_point(self, values=None):
        """Set the point: values (a Series on the rows of this mechanism in the parameters table), or None for the published values."""
        if self.native and values is not None:
            raise ValueError("the native model takes only the published point")
        self.point = self.parameters[self.name] if values is None else values.loc[self.parameters.index]
        change = self.point - self.parameters[self.name]
        rate_change, log_factor = {}, {}
        for label in self.labels.values():
            falloff_rate.CHANGES.pop(label, None)
        falloff_changes = lambda i: falloff_rate.CHANGES.setdefault(self.labels[i], {})

        for (key, kind), rows in self.parameters.assign(change=change).groupby(["key", "kind"], sort=False):
            reactions = [i for i, _ in self.by_key[key]]
            if space.is_collider_ratio(kind):
                collider = space.species_name(self.gas, kind[len("ln k0("):kind.index(")")])
                ln_factor = float(rows.change.iloc[0])
                for i in reactions:
                    if i in self.labels:
                        factors = falloff_changes(i).setdefault("efficiency_factors", np.ones(self.gas.n_species))
                        factors[self.gas.species_index(collider)] *= np.exp(ln_factor)
                    elif i in self.originals and self.originals[i][4] is not None and self.originals[i][4][0] == collider:
                        log_factor[i] = log_factor.get(i, 0.0) + ln_factor
                continue
            offset = space.arrhenius_offset(rows.anchor_K.to_numpy(), rows.change.to_numpy())
            for i in reactions:
                if i in self.labels:
                    part = {"F_cent": "fcent", "ln k_inf": "high"}.get(kind, "low")
                    falloff_changes(i)[part] = offset
                else:
                    rate_change[i] = offset

        for i, (equation, a, b, ea, body) in self.originals.items():
            d_alpha, d_n, d_eps = rate_change.get(i, NO_CHANGE)
            rate = ct.ArrheniusRate(a * np.exp(d_alpha + log_factor.get(i, 0.0)), b + d_n, ea + d_eps * ct.gas_constant)
            if body is None or body[0] != "M":
                self.gas.modify_reaction(i, ct.Reaction(equation=equation, rate=rate))
                continue
            name, efficiencies, default = body                      # efficiencies do not change (see the docstring)
            third_body = ct.ThirdBody(name, efficiencies=efficiencies, default_efficiency=default)
            self.gas.modify_reaction(i, ct.Reaction(equation=equation, rate=rate, third_body=third_body))

    def ignition_delay(self, measurement):
        """Return the simulated ignition delay in s of one measurement (a row of results/measurements.csv) at the current
        point, and a status: 'ok', or 'extreme at the end' (the signal still rises at the end).
        The run ends at the first of three times: END_FACTOR times the measured delay; AFTER_IGNITION times the time
        of ignition (the temperature rise reaches IGNITION_FRACTION of the equilibrium rise); AFTER_IGNITION times the
        time of the highest signal so far, when the signal is then SIGNAL_DROP below it. The third end is necessary
        for dilute mixtures: the OH signal peaks long before the heat release, and the temperature rise can stay
        below IGNITION_FRACTION of the equilibrium rise to the end of the run. The third end applies only when the
        rise of the highest signal is at least IGNITION_FRACTION of the rise of the signal at equilibrium, because
        a small early bump of OH* (1.5e-14 to 1.5e-6 of the equilibrium value) can come before the true peak."""
        gas = self.gas
        mixture = {space.species_name(gas, s): x for s, x in json.loads(measurement.mixture).items()}
        target = None if measurement.signal_target == "pressure" else gas.species_index(measurement.signal_target)
        signal = (lambda: gas.P) if target is None else (lambda: gas.concentrations[target])
        gas.TPX = measurement.temperature_K, measurement.pressure_Pa, mixture
        initial_signal = signal()
        key = (measurement.file, measurement["index"])
        if key not in self.equilibria:
            gas.equilibrate("UV")
            self.equilibria[key] = (gas.T - measurement.temperature_K, signal() - initial_signal)
            gas.TPX = measurement.temperature_K, measurement.pressure_Pa, mixture
        temperature_rise, signal_rise = self.equilibria[key]
        reactor = ct.IdealGasReactor(gas, clone=False)
        wall = self.pressure_rise_wall(reactor, measurement)                     # None at constant volume
        network = ct.ReactorNet([reactor])
        network.max_time_step = measurement.delay_s / STEPS_PER_DELAY
        network.atol = ABSOLUTE_TOLERANCE
        times, values, ignition, end = [0.0], [initial_signal], None, END_FACTOR * measurement.delay_s
        highest, highest_time = initial_signal, 0.0
        while network.time < end:
            network.step()
            times.append(network.time)
            values.append(signal())
            if ignition is None and reactor.T > measurement.temperature_K + IGNITION_FRACTION * temperature_rise:
                ignition = network.time
                end = min(end, AFTER_IGNITION * ignition)
            if values[-1] > highest:
                highest, highest_time = values[-1], network.time
            elif (values[-1] < (1 - SIGNAL_DROP) * highest and network.time >= AFTER_IGNITION * highest_time
                  and highest - initial_signal >= IGNITION_FRACTION * signal_rise):
                break
        del wall
        return signal_time(np.array(times), np.array(values), measurement.signal_type, measurement.signal_amount)

    def pressure_rise_wall(self, reactor, measurement):
        """Return the moving wall of the pressure rise of a measurement, or None when the measurement gives none. The
        wall velocity comes from PyTeCK's PressureRiseProfile, and it is computed one time for each measurement."""
        rise = getattr(measurement, "pressure_rise_per_s", np.nan)
        if not np.isfinite(rise) or rise <= 0:
            return None
        key = (measurement.file, measurement["index"])
        if key not in self.volume_profiles:
            self.volume_profiles[key] = PressureRiseProfile(self.model_file, self.gas.T, self.gas.P, self.gas.X, rise,
                                                            END_FACTOR * measurement.delay_s)
        return ct.Wall(reactor, self.environment, A=1.0, velocity=self.volume_profiles[key])


def signal_time(times, values, signal_type, amount):
    """Return the time of the ignition signal and a status; see the module docstring for the signal types."""
    if signal_type == "d/dt max":
        values = np.gradient(values, times, edge_order=2)
    largest = int(np.argmax(values))
    if signal_type in ("max", "d/dt max"):
        if largest == len(values) - 1:
            return times[largest], "extreme at the end"
        if largest == 0:
            return times[largest], "ok"
        x = times[largest - 1:largest + 2] - times[largest]
        a, b, _ = np.polyfit(x, values[largest - 1:largest + 2], 2)
        vertex = -b / (2 * a) if a < 0 else 0.0
        return times[largest] + float(np.clip(vertex, x[0], x[2])), "ok"
    if signal_type == "relative concentration":
        level = amount * values[largest]
        j = int(np.argmax(values[:largest + 1] >= level))
        if j == 0:
            return times[0], "ok"
        return times[j - 1] + (level - values[j - 1]) * (times[j] - times[j - 1]) / (values[j] - values[j - 1]), "ok"
    raise ValueError(f"signal type {signal_type} is not handled")