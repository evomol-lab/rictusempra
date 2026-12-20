"""Per-class calibration of the semiempirical and GNN micro-pKa predictors.

File format (``rictusempra/data/calibration.json``)::

    {"xtb":  {"<class>|<ref>": {"a":..,"b":..,"rmse":..,"n":..}, "*|H3O+": {...}, "*|OH-": {...}},
     "gnn":  {"<class>": {"bias":..,"rmse":..,"n":..}, "*": {...}},
     "meta": {...}}
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

DEFAULT_PATH = Path(__file__).resolve().parents[1] / "data" / "calibration.json"
MIN_N_CLASS = 12


@dataclass
class Calibration:
    data: dict

    @classmethod
    def load(cls, path: str | Path | None = None) -> "Calibration | None":
        p = Path(path) if path else DEFAULT_PATH
        if not p.exists():
            return None
        return cls(json.loads(p.read_text()))

    def correct_xtb(self, site_class: str, ref: str, raw: float) -> tuple[float, float]:
        tab = self.data.get("xtb", {})
        c = tab.get(f"{site_class}|{ref}")
        if c is None or c.get("n", 0) < MIN_N_CLASS:
            c = tab.get(f"*|{ref}") or {"a": 0.45, "b": 3.0, "rmse": 2.0}
        return c["a"] * raw + c["b"], max(0.5, c["rmse"])

    def correct_gnn(self, site_class: str, value: float) -> tuple[float, float]:
        tab = self.data.get("gnn", {})
        c = tab.get(site_class)
        if c is None or c.get("n", 0) < MIN_N_CLASS:
            c = tab.get("*") or {"bias": 0.0, "rmse": 0.7}
        return value - c.get("bias", 0.0), max(0.4, c["rmse"])

    @property
    def meta(self) -> dict:
        return self.data.get("meta", {})
