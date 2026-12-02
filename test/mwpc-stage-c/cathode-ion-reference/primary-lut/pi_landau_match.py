#!/usr/bin/env python3
"""Read-only, event-matched Geant4 Edep -> Heed -> Garfield++ -> K2A PI study.

Uses the already committed 1000-crossing Geant4 source selection, the
non-sealed primary-LUT extraction (*.event.json), and existing mip_chain
results. No Geant4, Heed, Garfield, K2A or sealed-event access occurs.

The Geant4 Edep and Heed ionisation are independent random realizations
for the same gas crossing. Do NOT demand event-by-event Edep/N_e agreement.

Examples (run from any directory):
  python pi_landau_match.py --runs-root ~/na6p/primary_lut_2100_runs --out /tmp/pi_landau_v1
  python pi_landau_match.py --selection-only --out /tmp/pi_edep_only
Optional: --mip-events FILE --extract DIR --selection CSV --no-plots
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import html
import json
import math
from pathlib import Path
import re
import statistics
import sys

SELECTION = Path(__file__).resolve().parents[2] / "p3_wiretruth_1000_selection.csv"
RUNS = Path.home() / "na6p" / "primary_lut_2100_runs"
EXPECTED_COLUMNS = ("source", "chunk", "event", "hit_index", "track_id",
                    "station", "det_id", "pdg", "path_length_mm", "edep_eV")
VALID_ID = re.compile(r"^muon_[0-9]{4,6}$")
TIME_WINDOWS = (100, 200, 500, 1000)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def require(test, message):
    if not test:
        raise RuntimeError(message)


def number(x, name):
    try:
        v = float(x)
        require(math.isfinite(v), f"Non-finite {name}: {x}")
        return v
    except (TypeError, ValueError) as e:
        raise RuntimeError(f"Invalid {name}: {x}") from e


def stats(xs):
    xs = sorted(float(x) for x in xs)
    if not xs:
        return None
    def q(p):
        z = (len(xs) - 1) * p
        lo = int(z)
        return xs[lo] * (1 - z + lo) + xs[min(lo + 1, len(xs) - 1)] * (z - lo)
    return {"n": len(xs), "mean": statistics.fmean(xs), "median": q(.5),
            "p10": q(.1), "p90": q(.9), "p99": q(.99),
            "zero_count": sum(x == 0 for x in xs), "max": xs[-1]}


def key(r):
    return "|".join(str(r[k]) for k in
                    ("source", "chunk", "event", "hit_index", "track_id", "station", "det_id"))


def source_channel(source):
    for p, s in (("jpsi", "Jpsi"), ("phi", "Phi"), ("omega", "Omega")):
        if source.lower().startswith(p):
            return s
    raise RuntimeError(f"Unexpected source: {source}")


def load_selection(path):
    require(path.is_file(), f"Missing frozen source selection: {path}")
    manifest = path.with_suffix(".json")
    if manifest.is_file():
        m = json.loads(manifest.read_text())
        require(sha256(path) == m["selected_csv_sha256"],
                "Frozen 1000-crossing source selection hash differs from manifest")
    rows = {}
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        require(set(EXPECTED_COLUMNS).issubset(reader.fieldnames or []),
                "Selection CSV does not have the frozen Geant4 crossing schema")
        for r in reader:
            k = key(r)
            require(k not in rows, f"Duplicate Geant4 crossing identity: {k}")
            require(abs(int(r["pdg"])) == 13, f"Non-muon in frozen selection: {k}")
            require(number(r["edep_eV"], "edep_eV") >= 0, f"Negative Edep: {k}")
            require(number(r["path_length_mm"], "path_length_mm") > 0,
                    f"Nonpositive path length: {k}")
            r["channel"] = source_channel(r["source"])
            rows[k] = r
    require(len(rows) == 1000, f"Expected exactly 1000 frozen crossings, found {len(rows)}")
    return rows, sha256(path)


def find_mip(runs):
    files = list(runs.expanduser().glob("mip_chain_*/mip_events.csv"))
    require(files, f"No existing mip_chain_* / mip_events.csv under {runs}; supply --mip-events")
    return max(files, key=lambda f: f.stat().st_mtime)


def load_mip(mip):
    with mip.open(newline="") as f:
        rd = csv.DictReader(f)
        require("event" in (rd.fieldnames or []) and "k2a_usable" in rd.fieldnames,
                "Unexpected mip_events.csv schema")
        ans = list(rd)
    require(ans, "Empty mip_events.csv")
    ids = [r["event"] for r in ans]
    require(all(VALID_ID.fullmatch(k) for k in ids),
            "mip_events contains a non-muon slot ID; refusing to read other event metadata")
    require(len(ids) == len(set(ids)), "Duplicate mip event IDs")
    return ans


def matched(selection, mip, extract):
    out, problems = [], []
    for r in mip:
        event = r["event"]
        file = extract / f"{event}.event.json"
        if not file.is_file():
            problems.append(f"{event}: no extracted event.json")
            continue
        meta = json.loads(file.read_text())
        k = meta.get("crossing_id")
        if k not in selection:
            problems.append(f"{event}: original crossing_id not in frozen 1000 selection ({k})")
            continue
        g = selection[k]
        for m, f in (("station", "station"), ("det_id", "det_id"), ("pdg", "pdg")):
            if m in meta and meta[m] is not None and int(meta[m]) != int(g[f]):
                problems.append(f"{event}: {m} mismatch (archive={meta[m]}, Geant4={g[f]})")
        if meta.get("path_length_mm") is not None:
            a, b = number(meta["path_length_mm"], "archive path"), number(g["path_length_mm"], "Geant4 path")
            if abs(a - b) > max(0.02, abs(b) * 0.005):
                problems.append(f"{event}: gas path mismatch: archive={a}, Geant4={b}")
        ok = str(r["k2a_usable"]).strip().lower() == "true"
        row = {"event": event, "crossing_id": k, "source": g["source"],
               "channel": g["channel"], "chunk": int(g["chunk"]),
               "geant_event": int(g["event"]), "hit_index": int(g["hit_index"]),
               "track_id": int(g["track_id"]), "station": int(g["station"]),
               "det_id": int(g["det_id"]),
               "path_length_mm": number(g["path_length_mm"], "path"),
               "edep_eV": number(g["edep_eV"], "edep"),
               "edep_keV": number(g["edep_eV"], "edep") / 1000,
               "electrons": int(r["electrons"]),
               "clusters": int(r["clusters"]),
               "ion_charge_fC": number(r["ion_charge_fC"], "ion charge"),
               "k2a_usable": ok, "k2a_status": r["k2a_status"]}
        if ok:
            for t in TIME_WINDOWS:
                row[f"UV_ion_t{t}_fC"] = (number(r[f"U_ion_fC_t{t}"], "U current integrated")
                                            + number(r[f"V_ion_fC_t{t}"], "V current integrated"))
                row[f"U_ion_t{t}_fC"] = number(r[f"U_ion_fC_t{t}"], "U induced charge")
                row[f"V_ion_t{t}_fC"] = number(r[f"V_ion_fC_t{t}"], "V induced charge")
            for pl in "UV":
                row[f"{pl}_sum_peak_100_fC_equiv"] = number(
                    r[f"{pl}_tp100_sum_peak_fC"], "shaped sum peak")
                row[f"{pl}_lead_peak_100_fC_equiv"] = number(
                    r[f"{pl}_tp100_lead_peak_fC"], "shaped lead peak")
        out.append(row)
    require(not problems, "Cannot establish exact Geant4/2100V archive identity:\n" +
            "\n".join(problems[:12]) + f"\nTotal problems: {len(problems)}")
    require(len({r["crossing_id"] for r in out}) == len(out),
            "More than one archive muon slot points to same frozen Geant4 crossing")
    return out


def build_summary(selection, rows, provenance):
    allg = list(selection.values())
    accepted = [r for r in rows if r["k2a_usable"]]
    rejected = [r for r in rows if not r["k2a_usable"]]
    def edep(g):
        return number(g["edep_eV"], "edep_eV") / 1000
    result = {
        "description": "Geant4 Edep (same frozen 1000 crossings) vs separate Heed/Garfield/K2A realization",
        "provenance": provenance,
        "selection": {
            "n_original_geant4_crossings": len(allg),
            "edep_keV": stats([edep(g) for g in allg]),
            "edep_keV_by_channel": {
                k: stats([edep(g) for g in allg if g["channel"] == k])
                for k in ("Jpsi", "Phi", "Omega")},
        },
        "archive": {
            "n_matched": len(rows), "n_k2a_usable": len(accepted),
            "n_k2a_blocked": len(rejected),
            "block_reasons": dict(Counter(r["k2a_status"] for r in rejected)),
            "edep_keV_matched": stats([r["edep_keV"] for r in rows]),
            "edep_keV_k2a_usable": stats([r["edep_keV"] for r in accepted]),
            "edep_keV_k2a_blocked": stats([r["edep_keV"] for r in rejected]),
            "electrons_matched": stats([r["electrons"] for r in rows]),
            "ion_charge_fC_matched": stats([r["ion_charge_fC"] for r in rows]),
            "electrons_k2a_usable": stats([r["electrons"] for r in accepted]),
            "ion_charge_fC_k2a_usable": stats([r["ion_charge_fC"] for r in accepted]),
            "induced_U_ion_fC_at_500ns": stats([r["U_ion_t500_fC"] for r in accepted]),
            "induced_V_ion_fC_at_500ns": stats([r["V_ion_t500_fC"] for r in accepted]),
            "induced_UV_ion_fC_at_500ns": stats([r["UV_ion_t500_fC"] for r in accepted]),
            "U_sum_shaped_peak_100ns_fC_equiv": stats(
                [r["U_sum_peak_100_fC_equiv"] for r in accepted]),
            "accepted_by_channel": dict(Counter(r["channel"] for r in accepted)),
            "accepted_by_station": dict(Counter(str(r["station"]) for r in accepted)),
        },
        "interpretation": [
            "Edep is a *separate Geant4 ionization realization* on the same crossing; "
            "do not expect strong paired Edep versus Heed electron correlation.",
            "All physical-stage histograms compared below use the same K2A-usable events. "
            "The unbiased selection and blocked event distributions are reported separately.",
            "The U/V integrated signal is ion-induced, accumulated through 500 ns; "
            "the shaped peak is fC-equivalent and is NOT an integrated charge.",
            "Shape comparisons are descriptive. They are NOT proof of a Landau distribution "
            "or detector calibration.",
        ],
    }
    return result


def make_html(selection, rows, report):
    try:
        from plotly.subplots import make_subplots
        import plotly.graph_objects as go
        from plotly.offline import plot
    except ImportError as e:
        raise RuntimeError("Plotly required for HTML. Use isolated mwpc-viz Python or --no-plots") from e
    a = [r for r in rows if r["k2a_usable"]]
    require(a, "No K2A-usable matched events; cannot plot charge evolution")
    items = [
        ("edep_keV", "Geant4 Edep [keV]", 1, 1),
        ("electrons", "Heed primary electrons per crossing", 1, 2),
        ("ion_charge_fC", "Garfield++ ion charge [fC]", 2, 1),
        ("UV_ion_t500_fC", "K2A U+V ion-induced charge at 500 ns [fC]", 2, 2),
    ]
    fig = make_subplots(rows=2, cols=2, subplot_titles=[x[1] for x in items])
    for field, title, row, col in items:
        x = [z[field] for z in a]
        # Show full data in the CSV; cap only the plotted x-axis at its own p99.
        hi = stats(x)["p99"]
        view = [v for v in x if 0 <= v <= hi]
        fig.add_trace(go.Histogram(x=view, nbinsx=50, name=title,
                                   marker_color="#426fa1",
                                   hovertemplate="%{x:.3g}<extra></extra>",
                                   showlegend=False), row=row, col=col)
        fig.update_xaxes(title_text=title, row=row, col=col)
        fig.update_yaxes(title_text="Events (up to p99)", row=row, col=col)
    fig.update_layout(height=750, title="Matched 2100 V archive: identical 929-event K2A-usable selection")
    norm = go.Figure()
    colors = ["#264653", "#2a9d8f", "#e76f51", "#8d5fb4"]
    for (field, label, _, _), c in zip(items, colors):
        x = [r[field] for r in a]
        m = stats(x)["median"]
        if m <= 0:
            continue
        x = [v / m for v in x]
        hi = stats(x)["p99"]
        norm.add_trace(go.Histogram(x=[z for z in x if 0 <= z <= hi],
                                   nbinsx=55, histnorm="probability density", opacity=.46,
                                   name=label, marker_color=c))
    norm.update_layout(title="Shape comparison: each quantity divided by its own median (upper 1% omitted in display)",
                       xaxis_title="Observable / median on the SAME accepted events",
                       yaxis_title="Probability density (display range only)", barmode="overlay",
                       height=490)
    check = go.Figure()
    check.add_trace(go.Scatter(x=[r["edep_keV"] for r in a],
                               y=[r["ion_charge_fC"] for r in a],
                               mode="markers",
                               marker={"size": 6, "opacity": .35, "color": "#345a9c"},
                               customdata=[[r["event"], r["channel"]] for r in a],
                               hovertemplate="%{customdata[0]} / %{customdata[1]}<br>"
                                             "Geant4 Edep=%{x:.3g} keV<br>"
                                             "Garfield charge=%{y:.3g} fC<extra></extra>"))
    check.update_layout(title="Event identity matched; microscopic ionization re-sampled independently",
                        xaxis_title="Geant4 Edep [keV]",
                        yaxis_title="Garfield++ avalanche ion charge [fC]", height=480)
    selected = [number(g["edep_eV"], "edep") / 1000 for g in selection.values()]
    pop = go.Figure()
    for name, vals, col in [
        ("All original 1000", selected, "#2a9d8f"),
        ("Archive-matched", [r["edep_keV"] for r in rows], "#e9a23b"),
        ("K2A-usable", [r["edep_keV"] for r in a], "#405ca4"),
    ]:
        hi = stats(selected)["p99"]
        pop.add_trace(go.Histogram(x=[x for x in vals if x <= hi],
                                   nbinsx=60, histnorm="probability",
                                   name=f"{name} (N={len(vals)})",
                                   opacity=.5, marker_color=col))
    pop.update_layout(title="Geant4 energy deposition before/after the K2A numerical domain selection",
                      xaxis_title="Geant4 gas energy deposition [keV], display up to original p99",
                      yaxis_title="Fraction per histogram bin", barmode="overlay", height=450)
    def fragment(fig, first=False):
        return plot(fig, output_type="div", include_plotlyjs=True if first else False)
    text = (
        "<!doctype html><html lang='en'><meta charset='utf-8'><title>NA60+ PI Landau chain</title>"
        "<style>body{font:15px system-ui;margin:24px auto;max-width:1260px;padding:0 15px}"
        "p{line-height:1.5;color:#283849}h1{font-size:26px}code{background:#f2f4f6;padding:2px 5px}</style>"
        "<h1>NA60+ MWPC: Geant4 Edep → Heed → Garfield++ → K2A</h1>"
        "<p>Matched original crossing identities. Heed and Geant4 ionization are independent stochastic "
        "realisations. Each stage shown in the main histograms uses the same K2A-usable events. "
        "K2A-only selection may suppress the high-charge tail; the final plot compares the populations.</p>"
        "<p><b>Important:</b> 500 ns is the ion-only integration window for U+V. "
        "These are simulated induced charges, not experimentally collected ions. "
        "No fit here proves an exact Landau law.</p>"
        f"<p><code>Source CSV SHA256: {html.escape(report['provenance']['selection_sha256'])}</code></p>"
        + fragment(fig, True) + fragment(norm) + fragment(check) + fragment(pop)
        + "</html>"
    )
    return text


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selection", type=Path, default=SELECTION)
    p.add_argument("--mip-events", type=Path, help="Exact existing mip_chain output CSV")
    p.add_argument("--extract", type=Path, help="Existing non-sealed extractor events directory")
    p.add_argument("--runs-root", type=Path, default=RUNS)
    p.add_argument("--selection-only", action="store_true", help="Only Geant4 Edep; no archive files")
    p.add_argument("--no-plots", action="store_true", help="Write JSON and matched CSV without Plotly")
    p.add_argument("--out", required=True, type=Path, help="New output directory (refuses overwrite)")
    a = p.parse_args(argv)
    selection_path = a.selection.expanduser().resolve()
    selection, selected_hash = load_selection(selection_path)
    rows = []
    mip = None
    extract = None
    if not a.selection_only:
        mip = (a.mip_events or find_mip(a.runs_root)).expanduser().resolve()
        require(mip.is_file(), f"Missing mip events CSV: {mip}")
        mip_rows = load_mip(mip)
        if a.extract:
            extract = a.extract.expanduser().resolve()
        else:
            config = mip.parent / "mip_chain.json"
            require(config.is_file(), f"Missing mip_chain.json; pass --extract: {config}")
            extract = Path(json.loads(config.read_text())["extract"]).expanduser().resolve()
        require(extract.is_dir(), f"Missing nonsealed archive extract directory: {extract}")
        rows = matched(selection, mip_rows, extract)
    provenance = {
        "analysis_version": "PI_LANDAU_MATCH_20261202_v1",
        "utc": datetime.now(timezone.utc).isoformat(),
        "selection": str(selection_path), "selection_sha256": selected_hash,
        "mip_events": str(mip) if mip else None,
        "mip_events_sha256": sha256(mip) if mip else None,
        "extract": str(extract) if extract else None,
        "archive_matching": "exact 7-field crossing_id from nonsealed *.event.json"
                            if rows else "not performed",
    }
    report = build_summary(selection, rows, provenance)
    if not a.no_plots:
        # Validate dependencies BEFORE making the output directory.
        try:
            import plotly  # noqa: F401
        except ImportError as e:
            raise RuntimeError("Plotly missing; use isolated visualization venv or --no-plots") from e
        if rows:
            require(any(r["k2a_usable"] for r in rows), "No K2A usable rows")
            content = make_html(selection, rows, report)
        else:
            content = None
    else:
        content = None
    out = a.out.expanduser().resolve()
    require(not out.exists(), f"Output directory exists, refusing overwrite: {out}")
    out.mkdir(parents=True)
    with (out / "summary.json").open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    if rows:
        keys = list(rows[0])
        keys.extend(k for r in rows for k in r if k not in keys)
        with (out / "matched_events.csv").open("w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=keys)
            wr.writeheader()
            wr.writerows(rows)
    if content is not None:
        (out / "pi_landau_chain.html").write_text(content, encoding="utf-8")
    print("PASS frozen Geant4 selection", len(selection), "crossings")
    print("PASS archive identity matches", len(rows), "events, K2A usable",
          sum(r["k2a_usable"] for r in rows), "blocked",
          sum(not r["k2a_usable"] for r in rows))
    print("Geant4 selected mean/median Edep keV:",
          round(report["selection"]["edep_keV"]["mean"], 4),
          round(report["selection"]["edep_keV"]["median"], 4))
    print("RESULTS", out)
    if content is not None:
        print("HTML", out / "pi_landau_chain.html")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, KeyError) as exc:
        print("FAIL:", exc, file=sys.stderr)
        sys.exit(1)
