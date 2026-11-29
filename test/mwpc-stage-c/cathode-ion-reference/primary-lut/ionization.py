"""Primary ionisation for the fast chain: Poisson clusters along the Geant4 gas segment + empirical cluster sizes and
empirical electron displacements, all taken from the 2100 V archives' own TrackHeed records.

Archive files (one muon directory, written by the frozen generator in cathode-ion-reference mode):
  *_heed_clusters.csv   crossing_id, cluster_index, u_rel_cm, v_abs_cm, w_rel_cm, t_ns, n_original, n_accepted
  *_heed_primaries.csv  crossing_id, primary_index, cluster_index, u_rel_cm, v_abs_cm, w_rel_cm, t_ns, ...
Generator rules reproduced here (phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx, HeedPrimaries):
  * a cluster counts if its along-chord coordinate lies in [-0.005, L + 0.005] mm (clusters off the chord are dropped);
  * every counted cluster is kept in the cluster list, even when none of its electrons survives (n_accepted = 0);
  * an electron is discarded when |v| >= 3 mm (outside the gas); n_original = all conduction electrons of the cluster.
So the comparable quantities are: lambda = counted clusters / chord length, K = n_original - 1, and the |v| < 3 mm cut
applied to electrons placed at cluster point + displacement.

Model (per event): beta*gamma from the Geant4 momentum (muon mass); N_cl ~ Poisson(lambda(beta*gamma) L); cluster points
uniform on the chord; n_original drawn from the empirical list of all counted clusters; displacements: 'empirical' takes
the offsets of a real cluster of the same size whose electrons were all kept (complete template), 'point' puts every
electron on the cluster point; electrons with |v| >= 3 mm are dropped (as the generator does).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

MU_MASS_GEV = 0.1056583755
HALF_GAP_MM = 3.0
BG_EDGES = np.array([1.0, 6.0, 12.0, 25.0, 50.0, 100.0, 200.0, 1e6])   # beta*gamma bins for lambda (relativistic rise)
MIN_CLUSTERS_PER_BIN = 300


class DataError(RuntimeError):
    pass


def archive_files(archive_root_file):
    d = Path(archive_root_file).parent
    out = {}
    for key, pat in (("clusters", "*_heed_clusters.csv"), ("primaries", "*_heed_primaries.csv"), ("timing", "*_muon_timing.csv")):
        f = sorted(d.glob(pat))
        out[key] = f[0] if len(f) == 1 else None
    return out


def beta_gamma(ev):
    p = ev.get("momentum_GeV")
    return float(p) / MU_MASS_GEV if isinstance(p, (int, float)) and p > 0 else float("nan")


def read_event_heed(archive_root_file, crossing_id, extract_primaries=None):
    """Clusters and electrons of one crossing in mm; checks the bookkeeping against the extracted ROOT primaries."""
    f = archive_files(archive_root_file)
    if f["clusters"] is None or f["primaries"] is None:
        raise DataError(f"no unique *_heed_clusters.csv / *_heed_primaries.csv next to {archive_root_file}")
    cl = pd.read_csv(f["clusters"])
    pr = pd.read_csv(f["primaries"])
    cl = cl[cl.crossing_id == crossing_id].sort_values("cluster_index").reset_index(drop=True)
    pr = pr[pr.crossing_id == crossing_id].sort_values("primary_index").reset_index(drop=True)
    if not len(cl):
        raise DataError(f"crossing {crossing_id} not in {f['clusters']}")
    if (cl.cluster_index.to_numpy() != np.arange(len(cl))).any():
        raise DataError("cluster_index is not 0..n-1")
    kept = pr.groupby("cluster_index").size().reindex(range(len(cl)), fill_value=0).to_numpy()
    if (kept != cl.n_accepted.to_numpy()).any() or (cl.n_accepted > cl.n_original).any():
        raise DataError("n_accepted differs from the electrons listed per cluster")
    for c in ("u_rel_cm", "v_abs_cm", "w_rel_cm"):
        cl[c.replace("_cm", "_mm")] = 10.0 * cl[c]
        pr[c.replace("_cm", "_mm")] = 10.0 * pr[c]
    if extract_primaries is not None:
        ep = extract_primaries.drop_duplicates("primary").sort_values("primary")
        n = len(ep)
        if n < len(pr) and (ep.cluster.to_numpy() == pr.cluster_index.to_numpy()[:n]).all():
            raise DataError(f"truncated: the ROOT primaries are the first {n} of {len(pr)} Heed electrons "
                            "(a --max-heed-primaries pilot archive); not usable for ionisation statistics")
        if n != len(pr) or (ep.cluster.to_numpy() != pr.cluster_index.to_numpy()).any():
            raise DataError("Heed primaries CSV and ROOT primaries tree disagree (count or cluster index)")
    return cl, pr


def event_record(ev, cl, pr):
    """Per-event ionisation summary + complete-cluster displacement templates (offsets of electrons from the point)."""
    L = float(ev["path_length_mm"])
    sizes = cl.n_original.to_numpy().astype(np.int64)
    kept = cl.n_accepted.to_numpy().astype(np.int64)
    off = pr[["u_rel_mm", "v_abs_mm", "w_rel_mm"]].to_numpy() - cl.loc[pr.cluster_index, ["u_rel_mm", "v_abs_mm", "w_rel_mm"]].to_numpy()
    tpl = []
    for j in np.flatnonzero((kept == sizes) & (sizes > 0)):
        tpl.append(off[pr.cluster_index.to_numpy() == j])
    return {"L": L, "bg": beta_gamma(ev), "n_clusters": len(cl), "sizes": sizes, "kept": kept,
            "offsets": off, "offset_cluster": pr.cluster_index.to_numpy(), "templates": tpl}


# --------------------------------------------------------------------------------------------------------- model
class IonizationModel:
    def __init__(self, lam_edges, lam, lam_clusters, lam_length, sizes, tpl_size, tpl_start, tpl_off, meta):
        self.lam_edges, self.lam, self.lam_clusters, self.lam_length = lam_edges, lam, lam_clusters, lam_length
        self.sizes, self.tpl_size, self.tpl_start, self.tpl_off, self.meta = sizes, tpl_size, tpl_start, tpl_off, meta
        self.by_size = {}
        for i, s in enumerate(tpl_size):
            self.by_size.setdefault(int(s), []).append(i)
        self.sorted_sizes = np.array(sorted(self.by_size))

    @staticmethod
    def fit(records):
        if not records:
            raise DataError("no events for the ionisation model")
        bg = np.array([r["bg"] for r in records])
        if not np.all(np.isfinite(bg)):
            raise DataError("an event without momentum (beta*gamma) in the ionisation training set")
        L = np.array([r["L"] for r in records]); n = np.array([r["n_clusters"] for r in records], float)
        # lambda per beta*gamma bin; merge a sparse bin into its neighbour until each has >= MIN_CLUSTERS_PER_BIN clusters
        edges = list(BG_EDGES)
        while True:
            idx = np.clip(np.searchsorted(edges, bg, side="right") - 1, 0, len(edges) - 2)
            cnt = np.bincount(idx, weights=n, minlength=len(edges) - 1)
            bad = [i for i, c in enumerate(cnt) if c < MIN_CLUSTERS_PER_BIN]
            if not bad or len(edges) == 2:
                break
            i = bad[0]
            del edges[i + 1 if i + 1 < len(edges) - 1 else i]
        edges = np.array(edges)
        idx = np.clip(np.searchsorted(edges, bg, side="right") - 1, 0, len(edges) - 2)
        cnt = np.bincount(idx, weights=n, minlength=len(edges) - 1)
        length = np.bincount(idx, weights=L, minlength=len(edges) - 1)
        lam = np.where(length > 0, cnt / np.maximum(length, 1e-300), n.sum() / L.sum())
        sizes = np.concatenate([r["sizes"] for r in records]).astype(np.int32)
        tpls = [t for r in records for t in r["templates"]]
        tpl_size = np.array([len(t) for t in tpls], np.int32)
        tpl_start = np.r_[0, np.cumsum(tpl_size)].astype(np.int64)
        tpl_off = np.concatenate(tpls) if tpls else np.zeros((0, 3))
        meta = {"events": len(records), "clusters": int(n.sum()), "chord_length_mm": float(L.sum()),
                "lambda_global_per_mm": float(n.sum() / L.sum()), "templates": int(len(tpls)),
                "template_size_max": int(tpl_size.max()) if len(tpl_size) else 0, "size_max": int(sizes.max())}
        return IonizationModel(edges, lam, cnt, length, sizes, tpl_size, tpl_start, tpl_off, meta)

    def save(self, d):
        np.savez_compressed(Path(d) / "ionization.npz", lam_edges=self.lam_edges, lam=self.lam, lam_clusters=self.lam_clusters,
                            lam_length=self.lam_length, sizes=self.sizes, tpl_size=self.tpl_size, tpl_start=self.tpl_start,
                            tpl_off=self.tpl_off)

    @staticmethod
    def load(d, meta):
        z = np.load(Path(d) / "ionization.npz")
        return IonizationModel(z["lam_edges"], z["lam"], z["lam_clusters"], z["lam_length"], z["sizes"], z["tpl_size"],
                               z["tpl_start"], z["tpl_off"], meta)

    def lam_for(self, bg):
        i = int(np.clip(np.searchsorted(self.lam_edges, bg, side="right") - 1, 0, len(self.lam) - 1))
        return float(self.lam[i])

    def offsets(self, n, rng, stats):
        """Displacements of the n electrons of one cluster (empirical templates of complete clusters)."""
        if n in self.by_size:
            i = self.by_size[n][rng.integers(len(self.by_size[n]))]
            return self.tpl_off[self.tpl_start[i]: self.tpl_start[i + 1]]
        larger = self.sorted_sizes[self.sorted_sizes > n]
        if len(larger):                                            # nearest larger complete cluster, random subset
            s = int(larger[0]); i = self.by_size[s][rng.integers(len(self.by_size[s]))]
            o = self.tpl_off[self.tpl_start[i]: self.tpl_start[i + 1]]
            stats["template_subset"] += 1
            return o[rng.choice(len(o), n, replace=False)]
        if not len(self.sorted_sizes):
            stats["template_none"] += 1
            return np.zeros((n, 3))
        s = int(self.sorted_sizes[-1]); i = self.by_size[s][rng.integers(len(self.by_size[s]))]
        o = self.tpl_off[self.tpl_start[i]: self.tpl_start[i + 1]]
        stats["template_resampled_larger_than_any"] += 1
        return o[rng.integers(len(o), size=n)]

    def generate(self, p0, p1, bg, rng, spread="empirical"):
        """Fast primaries on the chord p0 -> p1 (patch frame, mm). Returns (DataFrame, per-event stats)."""
        L = float(np.linalg.norm(p1 - p0))
        lam = self.lam_for(bg)
        ncl = int(rng.poisson(lam * L))
        sizes = self.sizes[rng.integers(len(self.sizes), size=ncl)].astype(int)
        pts = p0 + rng.random(ncl)[:, None] * (p1 - p0)
        stats = {"lambda_per_mm": lam, "chord_mm": L, "clusters": ncl, "electrons_original": int(sizes.sum()),
                 "electrons_dropped_outside_gas": 0, "template_subset": 0, "template_resampled_larger_than_any": 0,
                 "template_none": 0}
        pos, cid = [], []
        for j in range(ncl):
            o = np.zeros((sizes[j], 3)) if spread == "point" else self.offsets(int(sizes[j]), rng, stats)
            x = pts[j] + o
            keep = np.abs(x[:, 1]) < HALF_GAP_MM
            stats["electrons_dropped_outside_gas"] += int((~keep).sum())
            pos.append(x[keep]); cid.append(np.full(int(keep.sum()), j))
        X = np.concatenate(pos) if pos else np.zeros((0, 3))
        cidx = np.concatenate(cid) if cid else np.zeros(0, int)
        k0 = np.rint(X[:, 0] / 3.0).astype(int)
        df = pd.DataFrame({"primary": np.arange(len(X)), "cluster": cidx, "k0": k0, "du0_mm": X[:, 0] - 3.0 * k0,
                           "v0_mm": X[:, 1], "w0_mm": X[:, 2], "t0_ns": np.zeros(len(X))})
        stats["electrons_kept"] = int(len(X))
        stats["cluster_sizes_kept"] = np.bincount(cidx, minlength=ncl)
        stats["cluster_sizes_original"] = sizes
        return df, stats


# ------------------------------------------------------------------------------------------------ statistics
def ionization_stats(records):
    """Path-independent comparison quantities from a list of event records."""
    if not records:
        return None
    L = np.array([r["L"] for r in records]); n = np.array([r["n_clusters"] for r in records], float)
    s = np.concatenate([r["sizes"] for r in records]).astype(float)
    k = np.concatenate([r["kept"] for r in records]).astype(float)
    lam = n.sum() / L.sum()
    # cluster-count variance/mean (1 for Poisson); expected counts per beta*gamma bin, since lambda rises with beta*gamma
    bg = np.array([r.get("bg", np.nan) for r in records], float)
    grp = np.where(np.isfinite(bg), np.clip(np.searchsorted(BG_EDGES, bg, side="right") - 1, 0, len(BG_EDGES) - 2), -1)
    mu = np.empty_like(L)
    for gi in np.unique(grp):
        m = grp == gi
        mu[m] = L[m] * n[m].sum() / L[m].sum()
    disp = float(np.sum((n - mu) ** 2) / np.sum(mu))
    out = {"events": len(records), "clusters": int(n.sum()), "chord_mm": float(L.sum()), "lambda_per_mm": float(lam),
           "cluster_dispersion_var_over_mean": disp, "dispersion_expectation": "per beta*gamma bin", "mean_electrons_per_cluster": float(s.mean()),
           "electron_var_over_mean_compound_poisson": float(np.mean(s ** 2) / np.mean(s)),
           "electrons_per_mm_original": float(s.sum() / L.sum()), "electrons_per_mm_kept": float(k.sum() / L.sum()),
           "kept_fraction": float(k.sum() / s.sum()), "clusters_with_no_kept_electron_fraction": float(np.mean(k == 0)),
           "P_total_electrons_ge_10": float(np.mean(s >= 10)), "max_cluster_electrons": int(s.max())}
    for K in range(6):
        out[f"K_pmf_{K}"] = float(np.mean(s - 1 == K))
    return out


def bootstrap(records, fn=ionization_stats, B=1000, seed=1):
    rng = np.random.default_rng(seed)
    base = fn(records)
    draws = [fn([records[i] for i in rng.integers(len(records), size=len(records))]) for _ in range(B)]
    err = {}
    for key, v in base.items():
        if isinstance(v, float):
            x = np.array([d[key] for d in draws], float)
            err[key] = float(np.std(x))
    return base, err


def historical_from_csv(clusters_csv, tracks_csv, path_mm=5.9):
    """The same quantities from the historical heed_2p4 library CSVs (phaseA_heed_statistics output)."""
    cl = pd.read_csv(clusters_csv); tr = pd.read_csv(tracks_csv)
    recs = []
    for t, g in cl.groupby("track"):
        recs.append({"L": path_mm, "n_clusters": len(g), "sizes": g.electrons.to_numpy(), "kept": g.electrons.to_numpy()})
    missing = len(tr) - len(recs)
    for _ in range(max(0, missing)):                                     # tracks without any cluster
        recs.append({"L": path_mm, "n_clusters": 0, "sizes": np.zeros(0, int), "kept": np.zeros(0, int)})
    return recs


def compare_to_historical(base, err, hist):
    """Rows: quantity, archive value +- bootstrap, historical value, difference, z (archive bootstrap only)."""
    h = hist["library_20k"]
    pairs = [("lambda_per_mm", h["cluster_rate_per_mm_on_sampled_path_5p9"]),
             ("cluster_dispersion_var_over_mean", h["cluster_variance_over_mean"]),
             ("mean_electrons_per_cluster", h["mean_electrons_per_cluster"]),
             ("electron_var_over_mean_compound_poisson", h["electron_variance_over_mean_per_track"]),
             ("electrons_per_mm_original", h["mean_electrons_per_track"] / h["settings"]["sampled_path_mm"]),
             ("P_total_electrons_ge_10", h["P_total_electrons_ge_10"])] + \
            [(f"K_pmf_{K}", h["K_additional_electrons_pmf"][str(K)]) for K in range(6)]
    rows = []
    for q, hv in pairs:
        a, e = base[q], err.get(q, float("nan"))
        rows.append({"quantity": q, "archive": a, "archive_err": e, "historical": hv, "rel_diff": a / hv - 1 if hv else None,
                     "z_archive_err_only": (a - hv) / e if e and e > 0 else None})
    rows.append({"quantity": "max_cluster_electrons", "archive": base["max_cluster_electrons"], "archive_err": None,
                 "historical": h["max_cluster_electrons"], "rel_diff": None, "z_archive_err_only": None})
    return rows


def displacement_stats(records):
    """How far real Heed electrons start from their cluster point (perpendicular to nothing: full 3D offset)."""
    off = np.concatenate([r["offsets"] for r in records]) if records else np.zeros((0, 3))
    d = np.linalg.norm(off, axis=1)
    multi = []
    for r in records:
        c = r["offset_cluster"]
        for j in np.unique(c):
            m = c == j
            if m.sum() >= 2:
                multi.append(float(np.max(np.linalg.norm(r["offsets"][m] - r["offsets"][m].mean(0), axis=1))))
    multi = np.array(multi)
    q = lambda x, p: float(np.percentile(x, p)) if len(x) else None
    return {"electrons": int(len(d)), "offset_median_mm": q(d, 50), "offset_p90_mm": q(d, 90), "offset_p99_mm": q(d, 99),
            "offset_max_mm": float(d.max()) if len(d) else None,
            "frac_offset_gt_0p1mm": float(np.mean(d > 0.1)) if len(d) else None,
            "frac_offset_gt_0p5mm": float(np.mean(d > 0.5)) if len(d) else None,
            "frac_offset_gt_1mm": float(np.mean(d > 1.0)) if len(d) else None,
            "multi_electron_clusters": int(len(multi)), "cluster_extent_median_mm": q(multi, 50), "cluster_extent_p90_mm": q(multi, 90),
            "cluster_extent_p99_mm": q(multi, 99)}


def cluster_cell_spread(extract_rows):
    """From extracted ROOT primaries: do electrons of one cluster start in different cells / near different wires?"""
    d = extract_rows.drop_duplicates(["event", "primary"]) if "event" in extract_rows else extract_rows.drop_duplicates("primary")
    keys = ["event", "cluster"] if "event" in d else ["cluster"]
    g = d[d.cluster >= 0].groupby(keys)
    n = g.size(); m = n[n >= 2].index
    if not len(m):
        return {"multi_electron_clusters": 0}
    dd = d.set_index(keys).loc[m].reset_index()
    cell = (np.floor((dd.du0_mm + 1.5) / 0.1).astype(int) * 1000 + np.floor((dd.v0_mm + 3.0) / 0.2).astype(int))
    dd = dd.assign(cell=cell)
    gg = dd.groupby(keys)
    return {"multi_electron_clusters": int(len(m)),
            "frac_clusters_spanning_2plus_start_wires": float(np.mean(gg.k0.nunique() > 1)),
            "frac_clusters_spanning_2plus_cells": float(np.mean(gg.cell.nunique() > 1)),
            "frac_electrons_in_multi_electron_clusters": float(n[n >= 2].sum() / n.sum())}
