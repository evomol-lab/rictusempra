"""pkasolver GNN (Mayr et al. 2022) as a micro-pKa predictor for arbitrary edges.

pkasolver itself only walks one sequential deprotonation path.  Here the
25-model ensemble is evaluated on *every* protonation edge of the microstate
network (any protonated/deprotonated pair at any site, in any tautomer and
charge context), batched in one forward pass per model.  The ensemble
standard deviation is combined with the model's external RMSE to give the
edge uncertainty used by the network solver.
"""
from __future__ import annotations

import os
import threading
from typing import Sequence

import numpy as np

_LOCK = threading.Lock()
_MODEL = None
GNN_BASE_RMSE = 0.70   # external-test RMSE reported for pkasolver (log units)


class _Ensemble:
    def __init__(self):
        import torch
        from pkasolver.constants import EDGE_FEATURES, NODE_FEATURES
        from pkasolver.data import calculate_nr_of_features, make_features_dicts
        from pkasolver.ml_architecture import GINPairV1
        import pkasolver

        torch.set_num_threads(max(1, (os.cpu_count() or 2) // 2))
        node_feat_list = ["element", "formal_charge", "hybridization", "total_num_Hs",
                          "aromatic_tag", "total_valence", "total_degree", "is_in_ring",
                          "reaction_center", "smarts"]
        edge_feat_list = ["bond_type", "is_conjugated", "rotatable"]
        self.nf = make_features_dicts(NODE_FEATURES, node_feat_list)
        self.ef = make_features_dicts(EDGE_FEATURES, edge_feat_list)
        n_n = calculate_nr_of_features(node_feat_list)
        n_e = calculate_nr_of_features(edge_feat_list)
        base = os.path.join(os.path.dirname(pkasolver.__file__), "trained_model_without_epik")
        self.models = []
        for i in range(25):
            m = GINPairV1(n_n, n_e, hidden_channels=96)
            ck = torch.load(os.path.join(base, f"best_model_{i}.pt"), map_location="cpu",
                            weights_only=False)
            m.load_state_dict(ck["model_state_dict"])
            m.eval()
            self.models.append(m)

    def predict(self, pairs: Sequence[tuple]) -> tuple[np.ndarray, np.ndarray]:
        import torch
        from pkasolver.data import mol_to_paired_mol_data
        from pkasolver.ml import dataset_to_dataloader

        data, ok = [], []
        for prot, deprot, idx in pairs:
            try:
                data.append(mol_to_paired_mol_data(prot, deprot, idx, self.nf, self.ef))
                ok.append(True)
            except Exception:
                ok.append(False)
        mean = np.full(len(pairs), np.nan)
        std = np.full(len(pairs), np.nan)
        if not data:
            return mean, std
        preds = []
        with torch.no_grad():
            for model in self.models:
                out = []
                for batch in dataset_to_dataloader(data, 256, shuffle=False):
                    y = model(x_p=batch.x_p, x_d=batch.x_d, edge_attr_p=batch.edge_attr_p,
                              edge_attr_d=batch.edge_attr_d, data=batch).reshape(-1)
                    out.append(y.numpy())
                preds.append(np.concatenate(out))
        preds = np.array(preds)
        k = np.flatnonzero(ok)
        mean[k] = preds.mean(axis=0)
        std[k] = preds.std(axis=0)
        return mean, std


def available() -> bool:
    try:
        import pkasolver  # noqa: F401
        import torch  # noqa: F401
        import torch_geometric  # noqa: F401
        return True
    except Exception as exc:
        global IMPORT_ERROR
        IMPORT_ERROR = f"{type(exc).__name__}: {exc}"
        return False


IMPORT_ERROR = ""


def get_model() -> _Ensemble:
    global _MODEL
    with _LOCK:
        if _MODEL is None:
            _MODEL = _Ensemble()
        return _MODEL


def _ml_scale(cls_name: str) -> float:
    from ..core.sites import CLASS_BY_NAME
    sc = CLASS_BY_NAME.get(cls_name)
    return sc.ml_scale if sc else 1.0


def annotate_network(net, calibration=None) -> int:
    """Add a ``pkasolver`` measurement to every protonation edge. Returns count."""
    from ..core.microstates import Measurement

    edges = [e for e in net.edges if e.kind == "prot"]
    if not edges:
        return 0
    mean, std = get_model().predict([(e.prot_mol, e.deprot_mol, e.atom_idx) for e in edges])
    n = 0
    for e, m, s in zip(edges, mean, std):
        if not np.isfinite(m):
            continue
        val, rmse = float(m), GNN_BASE_RMSE
        if calibration is not None:
            val, rmse = calibration.correct_gnn(e.site_class, val)
        e.measurements.append(Measurement("pkasolver", val, float(np.hypot(s, rmse)) * _ml_scale(e.site_class)))
        n += 1
    return n
