import csv
import json
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parent.parent / "results"
STEADY = {"scram_full", "scram_quarter"}


def line(name, old, new, limit=None):
    verdict = "" if limit is None else ("ok" if abs(new - old) <= limit else "DIFFERENT")
    print(f"{name:40s}{old:11.3f}{new:12.3f}  {verdict}")
    return verdict == "DIFFERENT"


def strut_engine(run):
    old = {r["case"]: r for r in csv.DictReader(open(RESULTS / "strut_engine.csv"))}[run["name"]]
    air = run["mdot_in_inlet"] + run["mdot_fuel"]
    new = {
        "net_force_N_per_m": run["thrust_per_m_over_s"],
        "combustion_efficiency": max(0.0, run["eta_comb"]),
        "capture_ratio": run["capture_ratio"],
        "pressure_recovery": run["p0_rec"],
        "mach_entry": run["entry"]["M"],
        "mach_exit": run["outlet"]["M_avg"],
        "temperature_exit_K": run["outlet"]["T_avg"],
        "spill_ratio": run["mdot_top"] / run["mdot_in_inlet"],
        "mass_imbalance": (air - run["mdot_top"] - run["mdot_out"]) / air,
    }
    limits = {"combustion_efficiency": 0.08, "capture_ratio": 0.04, "pressure_recovery": 0.04, "mach_entry": 0.15, "mach_exit": 0.15}
    print(f"{run['name']:40s}{'report':>11s}{'this run':>12s}")
    return sum(line(k, float(old[k]), v, limits.get(k) if run["name"] in STEADY else None) for k, v in new.items() if old[k] != "")


def three_ramp_engine(run, kind):
    old = {r["quantity"]: float(r[kind]) for r in csv.DictReader(open(RESULTS / "three_ramp_engine.csv"))}
    new = {
        "combustion_efficiency_combustor_exit": run["eta_comb_combexit"],
        "combustion_efficiency_nozzle_exit": run["eta_comb_nozzle"],
        "equivalence_ratio": run["phi_est"],
        "mach_combustor_exit": run["comb_exit"]["M"],
        "pressure_ratio_combustor_exit": run["comb_exit"]["p_ratio"],
        "temperature_nozzle_exit_K": run["nozzle_exit"]["T"],
        "mach_nozzle_exit": run["nozzle_exit"]["M"],
        "stream_thrust_ratio": run["stream_thrust_ratio"],
    }
    limits = {"combustion_efficiency_combustor_exit": 0.05, "combustion_efficiency_nozzle_exit": 0.05, "mach_combustor_exit": 0.2, "mach_nozzle_exit": 0.2}
    print(f"{kind + ' at ' + format(1e3 * run['time'], '.2f') + ' ms':40s}{'report':>11s}{'this run':>12s}")
    return sum(line(k, old[k], v, limits.get(k)) for k, v in new.items())


if __name__ == "__main__":
    bad = 0
    for name in sys.argv[1:]:
        data = json.load(open(name))
        bad += strut_engine(data) if "capture_ratio" in data and "outlet" in data else three_ramp_engine(data, Path(name).name.split("_")[0])
    sys.exit(1 if bad else 0)
