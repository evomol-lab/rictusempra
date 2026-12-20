"""Thermodynamically consistent microstate free energies and speciation.

Each edge measurement states  g_j - g_i = v +/- sigma  (log10 units; for a
protonation edge HA -> A + H+ this is the micro-pKa).  Independent predictors
(GNN, semiempirical, priors) generally violate cycle closure, so the node
free energies are obtained by weighted least squares over the whole network,
which enforces Hess's law exactly and averages redundant information.

Populations:  P_i(pH) ∝ 10^( -g_i - (N_i - N_ref) * pH )
with N_i the number of protons of microstate i.  Everything else (site
titration, net-charge distribution, macro-pKa, pI, tautomer ratios, logD)
is derived from these populations, so all plots are mutually consistent.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .microstates import Measurement, MicrostateNetwork
from .sites import CLASS_BY_NAME  # noqa: F401

LN10 = np.log(10.0)
TAUT_PRIOR_SIGMA = 4.0
PROT_PRIOR_SIGMA = 2.5


def _logsumexp10(x: np.ndarray, axis=-1) -> np.ndarray:
    m = np.max(x, axis=axis, keepdims=True)
    return (m + np.log10(np.sum(10.0 ** (x - m), axis=axis, keepdims=True))).squeeze(axis)


def add_priors(net: MicrostateNetwork):
    """Weak fallbacks so the network is always connected and solvable."""
    for e in net.edges:
        if e.measurements:
            continue
        if e.kind == "prot":
            sc = CLASS_BY_NAME.get(e.site_class)
            prior = sc.prior_pka if sc else (4.0 if "acid" in e.site_class else 9.0)
            e.measurements.append(Measurement("prior", prior, PROT_PRIOR_SIGMA))
        else:
            # unknown tautomer energy: neutral prior, very weak
            e.measurements.append(Measurement("prior", 0.0, TAUT_PRIOR_SIGMA))


@dataclass
class ThermoResult:
    net: MicrostateNetwork
    g: np.ndarray               # (n,) reconciled free energies
    g_samples: np.ndarray       # (S, n) Monte-Carlo samples
    ph: np.ndarray              # (P,)
    pop: np.ndarray             # (P, n)
    pop_lo: np.ndarray
    pop_hi: np.ndarray
    residual_rms: float         # cycle-closure inconsistency of the inputs
    edge_pka: dict              # (i, j) -> reconciled value

    # ------------------------------------------------------------------
    @property
    def n_h(self) -> np.ndarray:
        return np.array([n.n_h for n in self.net.nodes], dtype=float)

    @property
    def charges(self) -> np.ndarray:
        return np.array([n.charge for n in self.net.nodes], dtype=float)

    def populations_at(self, ph: float, g: np.ndarray | None = None) -> np.ndarray:
        return populations(self.g if g is None else g, self.n_h, np.array([ph]))[0]

    def band_at(self, ph: float) -> tuple[np.ndarray, np.ndarray]:
        p = populations(self.g_samples, self.n_h, np.array([ph]))[:, 0, :]
        return np.percentile(p, 5, axis=0), np.percentile(p, 95, axis=0)

    def major(self, ph: float) -> int:
        return int(np.argmax(self.populations_at(ph)))

    # ---------------- derived observables ----------------
    def charge_states(self) -> list[int]:
        return sorted({n.charge for n in self.net.nodes}, reverse=True)

    def charge_fractions(self, pop: np.ndarray | None = None) -> dict[int, np.ndarray]:
        pop = self.pop if pop is None else pop
        q = self.charges
        return {c: pop[:, q == c].sum(axis=1) for c in self.charge_states()}

    def mean_charge(self, pop: np.ndarray | None = None) -> np.ndarray:
        pop = self.pop if pop is None else pop
        return pop @ self.charges

    def isoelectric_point(self) -> float | None:
        z = self.mean_charge()
        s = np.sign(z)
        idx = np.where(np.diff(s) != 0)[0]
        if len(idx) == 0:
            return None
        k = idx[0]
        x0, x1, y0, y1 = self.ph[k], self.ph[k + 1], z[k], z[k + 1]
        return float(x0 - y0 * (x1 - x0) / (y1 - y0)) if y1 != y0 else float(x0)

    def macro_pkas(self, g: np.ndarray | None = None) -> list[tuple[int, float]]:
        """[(N_protons_of_acid_form, macro pKa)] from most to least protonated."""
        g = self.g if g is None else g
        nh = self.n_h.astype(int)
        levels = sorted(set(nh), reverse=True)
        out = []
        for hi, lo in zip(levels[:-1], levels[1:]):
            a = _logsumexp10(-g[nh == lo])
            b = _logsumexp10(-g[nh == hi])
            out.append((hi, float(-(a - b))))
        return out

    def macro_pka_uncertainty(self) -> list[float]:
        vals = np.array([[p for _, p in self.macro_pkas(gs)] for gs in self.g_samples])
        return list(vals.std(axis=0)) if vals.size else []

    def site_fraction_protonated(self, atom: int, pop: np.ndarray | None = None) -> np.ndarray:
        pop = self.pop if pop is None else pop
        mask = np.array([self.net.site_protonated(n.idx, atom) for n in self.net.nodes])
        return pop[:, mask].sum(axis=1)

    def tautomer_fractions(self, pop: np.ndarray | None = None) -> dict[int, np.ndarray]:
        """Fraction of the *neutral-charge* population carried by each tautomer family."""
        pop = self.pop if pop is None else pop
        q = self.charges
        fam = np.array([n.tautomer for n in self.net.nodes])
        neutral = pop[:, q == 0].sum(axis=1) + 1e-300
        return {t: pop[:, (q == 0) & (fam == t)].sum(axis=1) / neutral for t in sorted(set(fam[q == 0]))}

    def logd(self, logp: float, pop: np.ndarray | None = None) -> np.ndarray:
        pop = self.pop if pop is None else pop
        f0 = pop[:, self.charges == 0].sum(axis=1)
        return logp + np.log10(np.clip(f0, 1e-12, 1.0))

    def sweep_table(self, step: float = 0.5):
        import pandas as pd
        grid = np.round(np.arange(0.0, 14.0 + 1e-9, step), 3)
        p = populations(self.g, self.n_h, grid)
        rows = []
        for k, ph in enumerate(grid):
            for n in self.net.nodes:
                rows.append({"pH": ph, "microstate": n.label, "smiles": n.smiles,
                             "charge": n.charge, "fraction": p[k, n.idx]})
        return pd.DataFrame(rows)


def populations(g: np.ndarray, n_h: np.ndarray, ph: np.ndarray) -> np.ndarray:
    """g: (n,) or (S, n) -> (P, n) or (S, P, n)."""
    g = np.asarray(g, float)
    ref = n_h.max()
    if g.ndim == 1:
        L = -g[None, :] - (n_h[None, :] - ref) * ph[:, None]
        L -= L.max(axis=1, keepdims=True)
        w = 10.0 ** L
        return w / w.sum(axis=1, keepdims=True)
    L = -g[:, None, :] - (n_h[None, None, :] - ref) * ph[None, :, None]
    L -= L.max(axis=2, keepdims=True)
    w = 10.0 ** L
    return w / w.sum(axis=2, keepdims=True)


# ---------------------------------------------------------------------------
# coupled-site (Ising-like) free-energy model
# ---------------------------------------------------------------------------
KAPPA = 6.0          # electrostatic prior, log10 units * bonds  (glycine-like ~2 at d=3)
SIGMA_MU = 6.0       # prior width on intrinsic site pKa
SIGMA_W = 1.0        # prior width on pair interactions
SIGMA_W_NEAR = 4.0   # ... for sites <= 2 bonds apart
SIGMA_G = 6.0        # prior width on tautomer offsets
SIGMA_REP = 0.02     # different Lewis/tautomer representations of one node must agree
GNN_OFFPATH = 5.0    # sigma inflation for GNN edges between unpopulated states


class SiteModel:
    """g(t, bits) = G_t + sum_k b_k mu_tk + sum_k<l b_k b_l W_tkl"""

    def __init__(self, net: MicrostateNetwork):
        from rdkit import Chem
        self.net = net
        self.index: dict[tuple, int] = {}
        self.prior_val: list[float] = []
        self.prior_sig: list[float] = []
        self.names: list[str] = []
        self.charges: dict[int, list[int]] = {}
        for t, taut in enumerate(net.tautomers):
            if t > 0:
                self._add(("G", t), 0.0, SIGMA_G, f"G_T{t}")
            sites = net.sites.get(t, [])
            q = [-1 if st.kind == "acid" else 1 for st in sites]
            self.charges[t] = q
            dm = Chem.GetDistanceMatrix(taut)
            for k, st in enumerate(sites):
                sgn = 1.0 if st.kind == "acid" else -1.0
                self._add(("mu", t, k), sgn * st.cls.prior_pka, min(SIGMA_MU, st.cls.prior_sigma), f"mu_T{t}_{st.atom_idx}")
            for k in range(len(sites)):
                for l in range(k + 1, len(sites)):
                    d = max(1.0, float(dm[sites[k].atom_idx, sites[l].atom_idx]))
                    # sites 1-2 bonds apart (same ring/conjugated unit, e.g. the two
                    # imidazole N) are coupled far beyond point-charge Coulomb: loose prior
                    self._add(("W", t, k, l), KAPPA * q[k] * q[l] / d, SIGMA_W if d >= 3 else SIGMA_W_NEAR,
                              f"W_T{t}_{sites[k].atom_idx}_{sites[l].atom_idx}")
        self.n = len(self.names)

    def _add(self, key, val, sig, name):
        self.index[key] = len(self.names)
        self.prior_val.append(val)
        self.prior_sig.append(sig)
        self.names.append(name)

    def row(self, t: int, bits: tuple) -> np.ndarray:
        r = np.zeros(self.n)
        if t > 0:
            r[self.index[("G", t)]] = 1.0
        on = [k for k, b in enumerate(bits) if b]
        for k in on:
            r[self.index[("mu", t, k)]] = 1.0
        for a in range(len(on)):
            for b in range(a + 1, len(on)):
                r[self.index[("W", t, on[a], on[b])]] = 1.0
        return r

    def node_rows(self) -> np.ndarray:
        return np.array([self.row(*n.reps[0]) for n in self.net.nodes])


def _edge_relevance(pop: np.ndarray, i: int, j: int) -> float:
    return float(np.clip(np.max(np.minimum(pop[:, i], pop[:, j])) / 0.05, 0.0, 1.0))


def solve(net: MicrostateNetwork, n_samples: int = 300, ph_step: float = 0.05,
          seed: int = 7, use_env: bool = True, n_iter: int = 4) -> ThermoResult:
    """Fit the coupled-site model to every edge measurement.

    GNN measurements are re-weighted self-consistently by how much the two
    microstates they connect are actually populated (the GNN was trained on
    experimental pKa values, which only exist between populated states).
    Semiempirical (xTB) and PROPKA information is physics-based and keeps
    its nominal weight everywhere.
    """
    sm = SiteModel(net)
    nh = np.array([x.n_h for x in net.nodes], float)
    ph = np.round(np.arange(0.0, 14.0 + 1e-9, ph_step), 4)

    # ---- static rows: priors and representation consistency ----
    rows, vals, sig, src = [], [], [], []
    for p in range(sm.n):
        r = np.zeros(sm.n)
        r[p] = 1.0
        rows.append(r); vals.append(sm.prior_val[p]); sig.append(sm.prior_sig[p]); src.append(("prior", -1))
    for n in net.nodes:
        r0 = sm.row(*n.reps[0])
        for rep in n.reps[1:]:
            rows.append(sm.row(*rep) - r0); vals.append(0.0); sig.append(SIGMA_REP); src.append(("rep", -1))
    # ---- measurement rows ----
    for k, e in enumerate(net.edges):
        if e.kind == "prot":
            r = sm.row(e.tautomer, e.bits_j) - sm.row(e.tautomer, e.bits_i)
        else:
            r = sm.row(*net.nodes[e.j].reps[0]) - sm.row(*net.nodes[e.i].reps[0])
        for m in e.measurements:
            if m.source == "prior":
                continue
            v = m.value + (e.env_shift if (use_env and e.kind == "prot") else 0.0)
            rows.append(r); vals.append(v); sig.append(max(m.sigma, 1e-3)); src.append((m.source, k))

    A = np.array(rows)
    v = np.array(vals)
    s0 = np.array(sig)
    s = s0.copy()
    N = sm.node_rows()

    def fit(sv):
        W = 1.0 / sv ** 2
        AtW = A.T * W
        H = AtW @ A + 1e-9 * np.eye(sm.n)
        P = np.linalg.solve(H, AtW)
        return P

    gnn_rows = [r for r, (so, _) in enumerate(src) if so == "pkasolver"]
    for _ in range(max(1, n_iter)):
        P = fit(s)
        theta = P @ v
        g = N @ theta
        pop = populations(g, nh, ph)
        if not gnn_rows:
            break
        for r in gnn_rows:
            e = net.edges[src[r][1]]
            e.relevance = _edge_relevance(pop, e.i, e.j)
            s[r] = s0[r] * (1.0 + GNN_OFFPATH * (1.0 - e.relevance))

    theta = P @ v
    g = N @ theta
    g -= g.min()
    meas = [r for r, (so, _) in enumerate(src) if so not in ("prior", "rep")]
    resid = (A @ theta - v)[meas]
    wr = 1.0 / s[meas] ** 2                # precision weights: off-domain / irrelevant edges count little
    residual_rms = float(np.sqrt(np.sum(wr * resid ** 2) / np.sum(wr))) if len(meas) else 0.0

    rng = np.random.default_rng(seed)
    vs = v[None, :] + rng.standard_normal((n_samples, len(v))) * s[None, :]
    gs = (vs @ P.T) @ N.T
    gs -= gs.min(axis=1, keepdims=True)

    pop = populations(g, nh, ph)
    ps = populations(gs, nh, ph)
    lo, hi = np.percentile(ps, 5, axis=0), np.percentile(ps, 95, axis=0)
    edge_pka = {(e.i, e.j): float(g[e.j] - g[e.i]) for e in net.edges}
    res = ThermoResult(net, g, gs, ph, pop, lo, hi, residual_rms, edge_pka)
    res.site_model = sm
    res.theta = theta
    return res
