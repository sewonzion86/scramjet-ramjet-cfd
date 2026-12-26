# Hydrogen scramjet and ramjet engines in two dimensions

[![tests](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/tests.yml)
[![strut engine](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/strut-engine.yml/badge.svg)](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/strut-engine.yml)
[![three-ramp engine](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/three-ramp-engine.yml/badge.svg)](https://github.com/sewonzion86/scramjet-ramjet-cfd/actions/workflows/three-ramp-engine.yml)

In an engine at Mach 5, hydrogen has less than a millisecond to mix with the air and burn. I calculated the flow through complete engines, from the first ramp to the nozzle, and changed one thing at a time: the size of the engine, and the way the fuel enters.

**[Read the full report (PDF)](reports/scramjet-ramjet-report.pdf)**

![Mach number in the engine with three ramps](images/mach_three_ramp_engine.jpg)

*Mach number in the engine with three ramps, 2.3 m long. Air enters from the left at Mach 5. Hydrogen enters through the floor at 1.6 m.*

## The same engine at full and at quarter size

![The three engines with a strut injector](images/engine_shapes.png)

*Three engines with the same type of injector: a small wedge in the duct that releases hydrogen from its blunt end. The ramps are placed so that all shocks meet at the cowl lip.*

| Scramjet at Mach 5 | Full size | Quarter size |
|---|---:|---:|
| Hydrogen burnt | 54% | none |
| Air captured, compared with the ideal flow | 80% | 71% |
| Total pressure left at the duct entry | 49% | 53% |
| Net force per metre of width, divided by the scale | −805 N | −2,566 N |

The large engine burns, the small one goes out.

![Temperature in the full-size and in the quarter-size engine](images/temperature_full_and_quarter_size.png)

The reason is time. A hot zone of 1600 K lights the fuel. In the large engine this zone is 30 mm long, and the air needs about 23 µs to cross it. That is just as long as the hydrogen needs to ignite. In the small engine the air has a quarter of that time.

![Time until ignition compared with the time in the hot zone](images/ignition_time.png)

The two ramjets behave the same way: they burn at full size and go out at quarter size. Their flow had not settled when the runs ended, so I give no efficiency for them.

All six strut engines also run on GitHub, and their values come back the same. The full-size scramjet takes 6 minutes.

A negative net force means drag. At this low fuel flow, the heat does not make up for the losses in the ramps and the duct. None of these engines would push an aircraft.

## One fuel slot or two?

The second engine uses the inlet from my [three-ramp inlet study](https://github.com/sewonzion86/mach5-inlet), followed by a combustor and a nozzle. With one slot in the floor, the hydrogen stays in a thin layer along the wall. So I split the same amount of fuel between the floor and the cowl.

![Temperature with one and with two fuel slots](images/temperature_one_and_two_slots.jpg)

*Temperature in the combustor and the nozzle. The bright patch above the cowl on the left lies outside the engine and is a numerical error.*

| After 12 ms | One slot | Two slots |
|---|---:|---:|
| Hydrogen burnt at the end of the combustor | 40% | 50% |
| Hydrogen burnt at the end of the nozzle | 33% | 48% |
| Mach number at the end of the combustor | 1.87 | 1.79 |
| Momentum and pressure force of the stream, nozzle exit against capture | 1.11 | 1.10 |

Two slots burn more of the fuel, but the extra heat does not turn into thrust. My first run said otherwise: it gave 1.07 for one slot. That run had been stopped and resumed twice. When a GitHub server calculated it again in one go, the difference in thrust was gone, and only the better burning remained. The table shows the new runs.

There is one run of each engine, and the efficiency should not fall along the nozzle as it does with one slot. Both show how much these averages scatter.

## A shock-tunnel engine as a check

`shock_tunnel/` rebuilds a slice of an engine that the University of Queensland tested in its T4 shock tunnel. It uses 29 reactions and no artificial ignition. The pressure on the ramp agrees with the measurement to about 25%, but in the combustor it is about twice too high. The real engine also compresses the air sideways, which a slice cannot show. I treat this as a first step, not as a validation.

## Run it

You need OpenFOAM v1912 (`sudo apt install openfoam` on Ubuntu) and Python.

```bash
pip install -r requirements.txt
python scripts/ignition_time.py
NP=4 ./run/strut_engine.sh scram_full
NP=4 ./run/three_ramp_engine.sh dual
python scripts/compare.py strut_engine/out/scram_full.json
python -m pytest -q
```

The other engines are `scram_quarter`, `ram4_full`, `ram4_quarter`, `ram2_full` and `ram2_quarter`. `full` is the three-ramp engine with one slot, `dual` the one with two. The tests check without OpenFOAM that the scripts still write exactly the cases of the study.

| Path | Content |
|---|---|
| `reports/scramjet-ramjet-report.pdf` | Full report, 28 pages, with all contour plots |
| `strut_engine/` | Scramjet and ramjets with a strut injector: shape, mesh, case files, evaluation |
| `three_ramp_engine/` | Engine behind the three-ramp inlet, with one or two fuel slots, and its plume |
| `shock_tunnel/` | Slice of the shock-tunnel engine |
| `run/` | One script for each engine, from the mesh to the results |
| `cad/` | Flow domains as STEP files in millimetres, for SolidWorks or Fluent |
| `scripts/` | Ignition times, comparison with the first runs, charts, STEP export |
| `results/` | Values of the first runs, used to check new ones |

## Limits

- Two-dimensional flow on coarse meshes with first-order schemes, and no mesh study.
- One reaction stands in for the chemistry of hydrogen. Above 1000 K its ignition time stays within a factor of 1.5 of a detailed mechanism. Below 950 K it ignites far too easily.
- A fixed hot zone keeps the flame alive. It gets smaller with the engine, so part of the size effect comes from the zone itself.
- The runs last 4.5 to 12 ms, a few passes of the air through the engine.
- Use the results to compare the engines with each other, not as performance figures.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
