"""Certified commercial motors, read from data/motors.json. Nothing here designs a motor."""
import json, pathlib
import numpy as np

_F = pathlib.Path(__file__).resolve().parents[1] / "data" / "motors.json"


def load_motor(name):
    m = json.loads(_F.read_text())[name]
    t = np.array(m["time_s"], float); F = np.array(m["thrust_N"], float)
    I = np.concatenate([[0], np.cumsum(0.5 * (F[1:] + F[:-1]) * np.diff(t))])
    info = np.array([m["diameter_mm"] / 1e3, m["length_mm"] / 1e3,
                     m["propellant_g"] / 1e3, m["loaded_g"] / 1e3])
    return np.column_stack([t, F, I]), info


def motor_names():
    return list(json.loads(_F.read_text()))
