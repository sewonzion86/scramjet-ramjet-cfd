import csv
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "strut_engine"), str(ROOT / "scripts")]
from gen import ATM, GAM, R_AIR, engine_geometry
from ignition_time import detailed, ignition_delay, one_step

SKIP = {"controlDict", "decomposeParDict", "setFieldsDict", "combustionProperties", "combustionProperties.react", "fvOptions"}
FUEL = 40000 / (8314.462 / 2.016 * 250) * 1203 * 0.0025


def copy(name, tmp_path):
    for folder in ("strut_engine", name):
        shutil.copytree(ROOT / folder, tmp_path / folder, ignore=shutil.ignore_patterns("runs", "out", "cases", "__pycache__"), dirs_exist_ok=True)
        (tmp_path / folder / "runs").mkdir(exist_ok=True)
    return tmp_path / name


def write(folder, *command):
    return subprocess.run([sys.executable, *command], cwd=folder, check=True, capture_output=True, text=True).stdout


def same_files(new, old):
    compared = 0
    for f in old.rglob("*"):
        if f.is_file() and f.name not in SKIP:
            assert (new / f.relative_to(old)).read_text() == f.read_text(), f.name
            compared += 1
    return compared


def test_strut_engine_is_rebuilt_exactly(tmp_path):
    folder = copy("strut_engine", tmp_path)
    write(folder, "write_case.py", "scram_full", "scram", "5", "1.0", "25", "0.5")
    assert same_files(folder / "runs/scram_full", folder / "reference_cases/scram_full") == 11


@pytest.mark.parametrize("kind", ["full", "dual"])
def test_three_ramp_engine_is_rebuilt_exactly(kind, tmp_path):
    folder = copy("three_ramp_engine", tmp_path)
    write(folder, f"gen_{kind}.py", kind, "12e-3")
    assert same_files(folder / "runs" / kind, folder / "reference_cases" / kind) >= 10


def test_shock_tunnel_case_is_rebuilt_exactly(tmp_path):
    folder = copy("shock_tunnel", tmp_path)
    write(folder, "setup_uq.py", "HC", "9")
    assert same_files(folder / "runs/HC_M9", folder / "reference_cases/HC_M9") >= 9


@pytest.mark.parametrize("name, kind, mach, altitude", [("scram_full", "scram", "5", "25"), ("ram4_full", "ram", "4", "15"), ("ram2_full", "ram", "2", "15")])
def test_cells_match_the_report(name, kind, mach, altitude, tmp_path):
    folder = copy("strut_engine", tmp_path)
    write(folder, "write_case.py", name, kind, mach, "1.0", altitude, "0.5")
    row = {r["case"]: r for r in csv.DictReader(open(ROOT / "results/strut_engine.csv"))}[name]
    assert json.load(open(folder / "runs" / name / "meta.json"))["cells"] == int(row["cells"])


@pytest.mark.parametrize("kind, mach", [("scram", 5.0), ("ram", 4.0), ("ram", 2.0)])
def test_all_shocks_meet_at_the_cowl_lip(kind, mach):
    g = engine_geometry(kind, mach, 1.0)
    for (x, y), angle in zip(g["corners"], g["alphas"]):
        assert y + (g["xL"] - x) * math.tan(math.radians(angle)) == pytest.approx(g["yL"], abs=1e-6)


@pytest.mark.parametrize("kind, mach, altitude, ratio", [("scram", 5.0, 25, 0.22), ("ram", 4.0, 15, 0.08), ("ram", 2.0, 15, 0.16)])
def test_equivalence_ratio(kind, mach, altitude, ratio):
    temperature, pressure = ATM[altitude]
    air = pressure / (R_AIR * temperature) * mach * math.sqrt(GAM * R_AIR * temperature) * engine_geometry(kind, mach, 1.0)["yL"]
    assert FUEL / (0.0292 * air) == pytest.approx(ratio, abs=0.005)


def test_one_step_reaction_ignites_like_the_detailed_mechanism_above_1000_K():
    for T in (1000, 1100, 1200, 1400):
        assert 0.8 < ignition_delay(one_step(), T) / ignition_delay(detailed(), T) < 1.6


def test_one_step_reaction_ignites_too_easily_below_950_K():
    assert ignition_delay(one_step(), 900) < 1e-3
    assert not np.isfinite(ignition_delay(detailed(), 900))


def test_hot_zone_lights_the_large_engine_only():
    needed = ignition_delay(one_step(), 1600)
    assert 0.030 / 1300 > 0.9 * needed
    assert 0.0075 / 1300 < 0.3 * needed


def test_specific_impulse_follows_from_force_and_fuel():
    for r in csv.DictReader(open(ROOT / "results/strut_engine.csv")):
        assert float(r["net_force_N_per_m"]) / (FUEL * 9.80665) == pytest.approx(float(r["isp_s"]), rel=0.003)


@pytest.mark.parametrize("name, length", [("scramjet-mach5", 2154.9), ("ramjet-mach4", 1686.9), ("ramjet-mach2", 1370.5), ("three-ramp-engine-one-slot", 2344.7), ("three-ramp-engine-two-slots", 2344.7)])
def test_cad_opens_at_true_size(name, length):
    text = (ROOT / "cad" / f"{name}.step").read_text()
    assert "SI_UNIT(.MILLI.,.METRE.)" in text
    number = r"\s*([-+0-9.E]+)\s*"
    points = np.array(re.findall(rf"CARTESIAN_POINT\s*\('',\s*\({number},{number},{number}\)", text), float)
    assert points[:, 0].max() == pytest.approx(length, abs=0.2)
