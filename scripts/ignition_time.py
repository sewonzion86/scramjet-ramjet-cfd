import cantera as ct
import numpy as np

A, TA = 4.53e9, 10360.0
PRESSURE = 60e3
MIXTURE = "H2:2, O2:1, N2:3.76"
LIMIT = 20e-3


def one_step():
    species = []
    for name in ("H2", "O2", "H2O", "N2"):
        s = ct.Solution("h2o2.yaml").species(name)
        if name == "H2O":
            c = s.thermo.coeffs.copy()
            c[6] += 4366.0
            c[13] += 4366.0
            s.thermo = ct.NasaPoly2(s.thermo.min_temp, s.thermo.max_temp, s.thermo.reference_pressure, c)
        species.append(s)
    r = ct.Reaction(equation="2 H2 + O2 => 2 H2O", rate=ct.ArrheniusRate(A, 0.0, TA * ct.gas_constant))
    r.orders = {"H2": 1.0, "O2": 1.0}
    return ct.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=[r])


def detailed():
    return ct.Solution("h2o2.yaml")


def ignition_delay(gas, temperature):
    gas.TPX = temperature, PRESSURE, MIXTURE
    reactor = ct.IdealGasConstPressureReactor(gas, clone=False)
    net = ct.ReactorNet([reactor])
    t, best, steepest, last = 0.0, np.inf, 0.0, (0.0, temperature)
    while t < LIMIT:
        t = net.step()
        slope = (reactor.T - last[1]) / (t - last[0])
        if slope > steepest and reactor.T > temperature + 50:
            steepest, best = slope, t
        last = t, reactor.T
        if reactor.T > temperature + 1200:
            break
    return best


if __name__ == "__main__":
    print("temperature    one step    detailed")
    for T in (900, 1000, 1100, 1200, 1400, 1600):
        a, b = (1e3 * ignition_delay(g, T) for g in (one_step(), detailed()))
        print(f"{T:8d} K {a:8.3f} ms " + (f"{b:8.3f} ms" if np.isfinite(b) else f"  none in {1e3 * LIMIT:.0f} ms"))
