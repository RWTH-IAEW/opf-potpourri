# SPDX-FileCopyrightText: 2023-2026 Institute for High Voltage Equipment and Grids, Digitalization and Energy Economics (IAEW), RWTH Aachen University
#
# SPDX-License-Identifier: MIT

"""Time coupling of flexible devices, rebuilt from powers and parameters.

Flexible devices (battery, heat pump, PV) are not rows of the pandapower
net, so their data live in the model parameters. That is the declared shared
data source of this module; what is independent is the **dynamics**: the
state trajectory is re-integrated here from the dispatched powers and the
initial state, and compared with the model's state variables.

Contracts read from the device modules (units: powers in p.u. of the system
base, `deltaT` in hours):

* **Battery** (`BAT_*`): `BAT_Pchg`, `BAT_Pdis` >= 0 on the AC side,
  `BAT_SOC[t]` is the state of charge (fraction of `BAT_Cap`) at the **end**
  of step `t`, `BAT_SOC_init` the state before the first step, and
  `SOC[t] = SOC[t-1] + deltaT * (eta * Pchg[t] - Pdis[t] / eta) / Cap`
  with a **one-way** efficiency `eta`. The energy in MWh is
  `SOC * Cap * base_mva`; the full trajectory has T+1 values.
* **Heat pump** (`HP_*`): `temp[t] = temp[t-1] + deltaT * base_mva *
  (hp_p[t] * CoP - Qloss[t]) / ThermCap`, temperatures in K, `ThermCap` in
  MWh/K, `Qloss` in MW.
* **PV** (`PV_*`): `PV_Pmin[t] <= pPV[t] <= PV_Pmax[t]` (availability).

An end condition is checked only if the model imposes one
(`bat_terminal_soc_con`); none is invented.

Reading guide
-------------
| Question | Function |
| --- | --- |
| Run all device checks | `check_devices` |
| Energy trajectory of a battery | `rebuild_battery_energy_trajectory_mwh` |
| Temperature trajectory of a heat pump | `rebuild_temperature_trajectory_k` |
"""

import pyomo.environ as pyo

from potpourri.validation.core_support import horizon_labels
from potpourri.validation.operating_point import variable_value
from potpourri.validation.report import (
    LEVEL_PHYSICAL,
    SEVERITY_WARNING,
    Tolerance,
)

BATTERY_ENERGY = "device_battery_energy"
BATTERY_LIMITS = "device_battery_limits"
BATTERY_END = "device_battery_end_condition"
BATTERY_SIMULTANEOUS = "device_battery_simultaneous"
HEAT_PUMP_TEMPERATURE = "device_heat_pump_temperature"
HEAT_PUMP_LIMITS = "device_heat_pump_limits"
PV_AVAILABILITY = "device_pv_availability"
HOSTING_CAPACITY = "device_hosting_capacity_coupling"


def rebuild_battery_energy_trajectory_mwh(
    charge_pu,
    discharge_pu,
    efficiency,
    capacity_pu_h,
    soc_init,
    step_hours,
    base_mva,
):
    """Re-integrate the energy of one battery, T+1 values in MWh.

    Args:
        charge_pu: AC-side charging power per step, p.u. (>= 0).
        discharge_pu: AC-side discharging power per step, p.u. (>= 0).
        efficiency: One-way efficiency `eta` (charge and discharge).
        capacity_pu_h: Capacity `BAT_Cap` in p.u. times hours.
        soc_init: State of charge before the first step, fraction of `Cap`.
        step_hours: Step length, hours.
        base_mva: System base, MVA.

    Returns:
        List of `T + 1` energies in MWh; element 0 is the initial state and
        element `k + 1` the state at the end of step `k`.
    """
    energy_mwh = [soc_init * capacity_pu_h * base_mva]
    for charge, discharge in zip(charge_pu, discharge_pu):
        change_mwh = (
            step_hours
            * (efficiency * charge - discharge / efficiency)
            * base_mva
        )
        energy_mwh.append(energy_mwh[-1] + change_mwh)
    return energy_mwh


def rebuild_temperature_trajectory_k(
    power_pu,
    cop,
    loss_mw,
    thermal_capacity_mwh_per_k,
    temperature_init_k,
    step_hours,
    base_mva,
):
    """Re-integrate the indoor temperature of one heat pump, T+1 values.

    Args:
        power_pu: Electrical power per step, p.u.
        cop: Coefficient of performance.
        loss_mw: Heat loss per step, MW.
        thermal_capacity_mwh_per_k: Building heat capacity, MWh/K.
        temperature_init_k: Temperature before the first step, K.
        step_hours: Step length, hours.
        base_mva: System base, MVA.

    Returns:
        List of `T + 1` temperatures in K.
    """
    temperatures = [temperature_init_k]
    for power, loss in zip(power_pu, loss_mw):
        heat_mw = power * base_mva * cop - loss
        change_k = step_hours * heat_mw / thermal_capacity_mwh_per_k
        temperatures.append(temperatures[-1] + change_k)
    return temperatures


def _series(model, name, index, labels):
    """Return the values of `model.<name>[index, t]` over the horizon.

    Returns None if any value is missing.
    """
    values = []
    for label in labels:
        value = variable_value(model, name, index, label)
        if value is None:
            return None
        values.append(value)
    return values


def _parameter_series(model, name, index, labels):
    """Return `[value(model.<name>[index, t])]` over the horizon or None."""
    component = getattr(model, name, None)
    if component is None:
        return None
    values = []
    for label in labels:
        if (index, label) not in component:
            return None
        values.append(float(pyo.value(component[index, label])))
    return values


def check_devices(opf, builder):
    """Run the checks of every flexible device present in the model.

    Args:
        opf: The model object.
        builder: The `ReportBuilder`.
    """
    model = opf.model
    if not hasattr(model, "T"):
        return
    labels = horizon_labels(opf)
    if hasattr(model, "BAT"):
        _check_batteries(opf, builder, labels)
    if hasattr(model, "HP"):
        _check_heat_pumps(opf, builder, labels)
    if hasattr(model, "PV"):
        _check_pv(opf, builder, labels)
    if hasattr(model, "WIND_HC") or hasattr(model, "SGEN_HC"):
        builder.declare_check(
            HOSTING_CAPACITY,
            "hosting-capacity site coupling (installed vs injected power)",
            level=LEVEL_PHYSICAL,
        )
        builder.expect(HOSTING_CAPACITY, 1)
        builder.mark_incomplete(
            HOSTING_CAPACITY,
            "no independent check of the site-selection coupling yet; the "
            "model constraints are checked at level 'model'",
        )


def _check_batteries(opf, builder, labels):
    """Energy trajectory, limits, end condition of every battery."""
    model = opf.model
    base_mva = float(opf._validation_inputs["sn_mva"])
    step_hours = float(pyo.value(model.deltaT))
    count = len(list(model.BAT))
    steps = len(labels)
    builder.declare_check(
        BATTERY_ENERGY,
        "battery energy at the end of every step equals the re-integrated "
        "trajectory from the initial state (T+1 energies)",
        unit="MWh",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        BATTERY_LIMITS,
        "battery power and state of charge inside their limits",
        unit="MW",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        BATTERY_END,
        "terminal state of charge, if the model imposes one",
        unit="MWh",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        BATTERY_SIMULTANEOUS,
        "charging and discharging at the same time (documented convex "
        "relaxation; reported as a warning)",
        unit="MW",
        level=LEVEL_PHYSICAL,
    )
    builder.expect(BATTERY_ENERGY, count * steps)
    builder.expect(BATTERY_LIMITS, count * steps * 3)
    builder.expect(BATTERY_SIMULTANEOUS, count * steps)
    has_end = hasattr(model, "bat_terminal_soc_con")
    if has_end:
        builder.expect(BATTERY_END, count)
    else:
        builder.mark_not_applicable(
            BATTERY_END, "the model imposes no terminal state of charge"
        )
    energy_tolerance = builder.tolerances.energy_mwh
    power_tolerance = builder.tolerances.power_pu
    for battery in model.BAT:
        charge = _series(model, "BAT_Pchg", battery, labels)
        discharge = _series(model, "BAT_Pdis", battery, labels)
        soc = _series(model, "BAT_SOC", battery, labels)
        if charge is None or discharge is None or soc is None:
            builder.add_finding(
                BATTERY_ENERGY,
                "DEVICE_VALUE_MISSING",
                "a battery power or state variable has no value",
                element_type="battery",
                element_id=int(battery),
            )
            continue
        efficiency = float(pyo.value(model.BAT_Eff[battery]))
        capacity = float(pyo.value(model.BAT_Cap[battery]))
        soc_init = float(pyo.value(model.BAT_SOC_init[battery]))
        trajectory = rebuild_battery_energy_trajectory_mwh(
            charge,
            discharge,
            efficiency,
            capacity,
            soc_init,
            step_hours,
            base_mva,
        )
        for position, label in enumerate(labels):
            model_energy_mwh = soc[position] * capacity * base_mva
            builder.compare_equal(
                BATTERY_ENERGY,
                "BATTERY_ENERGY_BALANCE",
                model_energy_mwh,
                trajectory[position + 1],
                energy_tolerance,
                "MWh",
                element_type="battery",
                element_id=int(battery),
                time_step=label,
                component="energy_end_of_step_mwh",
            )
            charge_limit = float(pyo.value(model.BAT_Pmax[battery]))
            builder.compare_bounds(
                BATTERY_LIMITS,
                "BATTERY_CHARGE_LIMIT",
                charge[position] * base_mva,
                0.0,
                charge_limit * base_mva,
                _mw(power_tolerance, base_mva),
                "MW",
                element_type="battery",
                element_id=int(battery),
                time_step=label,
                component="charge_mw",
            )
            builder.compare_bounds(
                BATTERY_LIMITS,
                "BATTERY_DISCHARGE_LIMIT",
                discharge[position] * base_mva,
                0.0,
                charge_limit * base_mva,
                _mw(power_tolerance, base_mva),
                "MW",
                element_type="battery",
                element_id=int(battery),
                time_step=label,
                component="discharge_mw",
            )
            soc_min = float(pyo.value(model.BAT_SOCmin[battery]))
            soc_max = float(pyo.value(model.BAT_SOCmax[battery]))
            builder.compare_bounds(
                BATTERY_LIMITS,
                "BATTERY_SOC_LIMIT",
                trajectory[position + 1],
                soc_min * capacity * base_mva,
                soc_max * capacity * base_mva,
                energy_tolerance,
                "MWh",
                element_type="battery",
                element_id=int(battery),
                time_step=label,
                component="energy_end_of_step_mwh",
            )
            overlap_mw = min(charge[position], discharge[position]) * base_mva
            _warn_if_simultaneous(
                builder,
                overlap_mw,
                int(battery),
                label,
                _mw(power_tolerance, base_mva).absolute,
            )
        if has_end:
            constraint = model.bat_terminal_soc_con[battery]
            terminal_fraction = float(pyo.value(constraint.upper))
            builder.compare_equal(
                BATTERY_END,
                "BATTERY_TERMINAL_ENERGY",
                trajectory[-1],
                terminal_fraction * capacity * base_mva,
                energy_tolerance,
                "MWh",
                element_type="battery",
                element_id=int(battery),
                time_step=labels[-1],
                component="energy_end_of_horizon_mwh",
            )


def _mw(tolerance_pu, base_mva):
    """Return the per-unit power tolerance as MW."""
    return Tolerance(tolerance_pu.absolute * base_mva, tolerance_pu.relative)


def _warn_if_simultaneous(builder, overlap_mw, battery, label, tolerance_mw):
    """Count the check and warn if both legs are active at once."""
    if overlap_mw > tolerance_mw:
        builder.add_finding(
            BATTERY_SIMULTANEOUS,
            "BATTERY_SIMULTANEOUS_CHARGE_DISCHARGE",
            f"charging and discharging at once ({overlap_mw:.6g} MW on "
            "each leg): allowed by the convex relaxation, burns energy",
            element_type="battery",
            element_id=battery,
            time_step=label,
            component="overlap_mw",
            severity=SEVERITY_WARNING,
            actual=overlap_mw,
            violation=overlap_mw,
            tolerance=tolerance_mw,
            unit="MW",
        )
        return
    builder.count_checked(BATTERY_SIMULTANEOUS)


def _check_heat_pumps(opf, builder, labels):
    """Temperature trajectory and power limits of every heat pump."""
    model = opf.model
    base_mva = float(opf._validation_inputs["sn_mva"])
    step_hours = float(pyo.value(model.deltaT))
    count = len(list(model.HP))
    steps = len(labels)
    builder.declare_check(
        HEAT_PUMP_TEMPERATURE,
        "indoor temperature equals the re-integrated trajectory",
        unit="K",
        level=LEVEL_PHYSICAL,
    )
    builder.declare_check(
        HEAT_PUMP_LIMITS,
        "heat pump power and temperature inside limits",
        unit="MW",
        level=LEVEL_PHYSICAL,
    )
    builder.expect(HEAT_PUMP_TEMPERATURE, count * steps)
    builder.expect(HEAT_PUMP_LIMITS, count * steps * 2)
    temperature_tolerance = builder.tolerances.temperature_k
    power_tolerance = _mw(builder.tolerances.power_pu, base_mva)
    for pump in model.HP:
        power = _series(model, "hp_p", pump, labels)
        temperature = _series(model, "temp", pump, labels)
        loss = _parameter_series(model, "Qloss", pump, labels)
        if power is None or temperature is None or loss is None:
            builder.add_finding(
                HEAT_PUMP_TEMPERATURE,
                "DEVICE_VALUE_MISSING",
                "a heat pump power, temperature or loss value is missing",
                element_type="heat_pump",
                element_id=int(pump),
            )
            continue
        trajectory = rebuild_temperature_trajectory_k(
            power,
            float(pyo.value(model.HP_CoP[pump])),
            loss,
            float(pyo.value(model.HP_ThermCap[pump])),
            float(pyo.value(model.HP_TempInit[pump])),
            step_hours,
            base_mva,
        )
        for position, label in enumerate(labels):
            builder.compare_equal(
                HEAT_PUMP_TEMPERATURE,
                "HEAT_PUMP_TEMPERATURE_BALANCE",
                temperature[position],
                trajectory[position + 1],
                temperature_tolerance,
                "K",
                element_type="heat_pump",
                element_id=int(pump),
                time_step=label,
                component="temperature_k",
            )
            builder.compare_bounds(
                HEAT_PUMP_LIMITS,
                "HEAT_PUMP_POWER_LIMIT",
                power[position] * base_mva,
                float(pyo.value(model.HP_Pmin[pump])) * base_mva,
                float(pyo.value(model.HP_Pmax[pump])) * base_mva,
                power_tolerance,
                "MW",
                element_type="heat_pump",
                element_id=int(pump),
                time_step=label,
                component="p_mw",
            )
            builder.compare_bounds(
                HEAT_PUMP_LIMITS,
                "HEAT_PUMP_TEMPERATURE_LIMIT",
                trajectory[position + 1],
                float(pyo.value(model.TempMin[pump])),
                float(pyo.value(model.TempMax[pump])),
                temperature_tolerance,
                "K",
                element_type="heat_pump",
                element_id=int(pump),
                time_step=label,
                component="temperature_k",
            )


def _check_pv(opf, builder, labels):
    """PV power inside its availability band."""
    model = opf.model
    base_mva = float(opf._validation_inputs["sn_mva"])
    builder.declare_check(
        PV_AVAILABILITY,
        "PV active power between its lower and upper availability",
        unit="MW",
        level=LEVEL_PHYSICAL,
    )
    builder.expect(PV_AVAILABILITY, len(list(model.PV)) * len(labels))
    tolerance = _mw(builder.tolerances.power_pu, base_mva)
    for panel in model.PV:
        power = _series(model, "pPV", panel, labels)
        lower = _parameter_series(model, "PV_Pmin", panel, labels)
        upper = _parameter_series(model, "PV_Pmax", panel, labels)
        if power is None or lower is None or upper is None:
            builder.add_finding(
                PV_AVAILABILITY,
                "DEVICE_VALUE_MISSING",
                "a PV power or availability value is missing",
                element_type="pv",
                element_id=int(panel),
            )
            continue
        for position, label in enumerate(labels):
            builder.compare_bounds(
                PV_AVAILABILITY,
                "PV_AVAILABILITY_LIMIT",
                power[position] * base_mva,
                lower[position] * base_mva,
                upper[position] * base_mva,
                tolerance,
                "MW",
                element_type="pv",
                element_id=int(panel),
                time_step=label,
                component="p_mw",
            )
