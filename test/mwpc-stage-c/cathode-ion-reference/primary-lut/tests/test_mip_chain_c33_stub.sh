#!/usr/bin/env bash
# Synthetic test of the central33 full-waveform PI chain (k2a_waveforms_central33 + mip_chain_c33.py) on the stub
# muons and toy kernel of a COMPLETED test_primary_lut_stub.sh work directory. No archive, Garfield++ or ROOT.
#   bash tests/test_mip_chain_c33_stub.sh STUB_WORKDIR NEW_WORKDIR
# N1 build (NO_ROOT) of k2a_waveforms_central33 and k2a_batch_central33_100ns
# N2 toy central33 kernel = wire-0 slice of the toy kernel (physical_wire_count 33); kernel-id gate (wrong id refused)
# N3 full waveforms: ion integral 0-100 ns == k2a_batch_central33_100ns; float32 waveforms == double integrals
# N4 STRICT / BOUNDED / BLOCKED: tiny above-grid cloud omitted (and reported), large above-grid cloud and a wire outside
#    the central33 domain blocked; bounded waveforms == strict waveforms of the same muon without the omitted cloud
# N5 parity with the frozen-kernel mip-chain (M_mip) on muons whose clouds are all on wire 0: identical physical strip
#    labels, ion and prompt-electron waveforms (float32 storage), integrals, shaped peaks; all 83 old columns present
# N6 manifest/pilot/analyze refusals (counts, overwrite) and ROOT inputs
# N7 analyze with STRICT, BOUNDED (recovered relative to the frozen chain) and BLOCKED muons; fraction definitions,
#    population summary
# N8 read-only 2M-parent Edep reference: eligibility, selection identities, census, SHA refusal
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STUB="${1:?usage: test_mip_chain_c33_stub.sh STUB_WORKDIR NEW_WORKDIR}"; W="${2:?NEW_WORKDIR}"
[[ -d "$STUB/ex" && -d "$STUB/toy/kern" && -f "$STUB/M_mip/mip_events.csv" ]] || { echo "not a completed stub workdir: $STUB" >&2; exit 2; }
[[ ! -e "$W" ]] || { echo "WORKDIR exists" >&2; exit 2; }
mkdir -p "$W" && cd "$W" || exit 2
die(){ echo "FAIL $*" >&2; exit 1; }
ok(){ echo "PASS $*"; }
PY="$HERE/mip_chain_c33.py"

cmake -S "$HERE" -B build -DPRIMARY_LUT_NO_ROOT=ON -DCMAKE_BUILD_TYPE=Release > N1.log 2>&1 \
  && cmake --build build --target k2a_waveforms_central33 k2a_batch_central33_100ns -j2 >> N1.log 2>&1 || die "N1 build ($(tail -3 N1.log))"
ok "N1 build"

python3 - "$STUB/toy/kern" kern33 <<'PY' || die "N2 toy central33 kernel"
import json, sys, numpy as np, pathlib
src, dst = map(pathlib.Path, sys.argv[1:]); dst.mkdir()
k = json.loads((src / "kernel.json").read_text())
w = k["green_axes"]["wires"].index(0)
for f in ("K.npy", "KPHI0.npy"):
    np.save(dst / f, np.ascontiguousarray(np.load(src / f)[:, :, w:w + 1]))
k["green_axes"]["wires"] = [0]; k["green_axes"]["physical_wire_count"] = 33
k["green_axes"]["shape"][2] = 1; k["shape"][2] = 1
k["bytes"] = int(np.load(dst / "K.npy", mmap_mode="r").nbytes)
(dst / "kernel.json").write_text(json.dumps(k))
PY
ID=$(python3 -c "
import hashlib,sys;d=sys.argv[1];h=''.join(hashlib.sha256(open(f'{d}/{f}','rb').read()).hexdigest() for f in ('K.npy','KPHI0.npy','kernel.json'));print(hashlib.sha256(h.encode()).hexdigest())" kern33)
python3 "$PY" manifest "$STUB/M_mip/mip_events.csv" "$STUB/ex" jobs.csv --expect 5 5 > N2m.log 2>&1 || die "N2 manifest ($(tail -2 N2m.log))"
if build/k2a_waveforms_central33 --kernel kern33 --kernel-id "${ID:0:63}0" --manifest jobs.csv --out run_badid > N2b.log 2>&1; then
  die "N2 wrong kernel id accepted"; fi
ok "N2 toy central33 kernel, kernel-id gate"

build/k2a_waveforms_central33 --kernel kern33 --kernel-id "$ID" --manifest jobs.csv --out run > N3.log 2>&1 || die "N3 waveforms ($(tail -2 N3.log))"
build/k2a_batch_central33_100ns --kernel kern33 --kernel-id "$ID" --manifest jobs.csv --out b100.csv > N3b.log 2>&1 || die "N3 batch100"
build/k2a_waveforms_central33 --kernel kern33 --kernel-id "$ID" --manifest jobs.csv --out run > N3o.log 2>&1 && die "N3 existing output overwritten"
python3 "$PY" pilot run "$STUB/ex" "$STUB/M_mip" pilot --batch100 b100.csv > N3p.log 2>&1 || die "N3 pilot ($(tail -3 N3p.log))"
grep -q "Q100 vs k2a_batch_central33_100ns: max rel" N3p.log || die "N3 pilot report"
ok "N3 full waveforms: 100 ns parity with k2a_batch_central33_100ns, float32 vs double integrals, overwrite refused"

python3 - "$STUB/ex" <<'PY' || die "N4 synthetic moments"
import pandas as pd, shutil, sys, pathlib
ex = pathlib.Path(sys.argv[1]); syn = pathlib.Path("syn"); syn.mkdir()
m = pd.read_csv(ex / "muon_0001.moments.csv")
def mk(name, **kw):
    e = m.iloc[0].to_dict(); e.update(kw); e["primary"] = int(m.primary.max()) + 1
    pd.concat([m, pd.DataFrame([e])], ignore_index=True).to_csv(syn / f"{name}.moments.csv", index=False)
    for x in ("primaries.csv", "event.json", "frame.json"):
        shutil.copy(ex / f"muon_0001.{x}", syn / f"{name}.{x}")
mk("muon_0101", r_eff_um=2000.0, N_fC=1e-7)      # above the radial grid, 1e-7 fC: bounded omission
mk("muon_0102", r_eff_um=2000.0, N_fC=0.01)      # above the radial grid, 1% of the charge: blocked
mk("muon_0103", wire=9)                          # outside the central33 +-8 wire domain: blocked
for x in ("moments.csv", "primaries.csv", "event.json", "frame.json"):
    shutil.copy(ex / f"muon_0001.{x}", syn / f"muon_0001.{x}")
with open("syn_jobs.csv", "w") as f:
    f.write("id,moments_path,edep_eV,n_primaries,source,station\n")
    for k in ("muon_0001", "muon_0101", "muon_0102", "muon_0103"):
        f.write(f"{k},{(syn / f'{k}.moments.csv').resolve()},,,syn,\n")
PY
build/k2a_waveforms_central33 --kernel kern33 --kernel-id "$ID" --manifest syn_jobs.csv --out run_syn > N4.log 2>&1 || die "N4 waveforms ($(tail -2 N4.log))"
python3 - "$PY" <<'PY' || die "N4 classes"
import importlib.util, sys, numpy as np, json
spec = importlib.util.spec_from_file_location("c33", sys.argv[1]); c33 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c33)
r = c33.Run("run_syn")
cls = dict(zip(r.ev.id, r.ev["class"]))
assert cls == {"muon_0001": "STRICT", "muon_0101": "BOUNDED", "muon_0102": "BLOCKED", "muon_0103": "BLOCKED"}, cls
st = dict(zip(r.ev.id, r.ev.k2a_status))
assert st["muon_0102"] == "R_EFF_ABOVE_GRID" and "WIRE_NOT_IN_KERNEL" in st["muon_0103"], st
for _, row in r.ev.iterrows():
    c33.check_event(r, row, "syn")
b = r.ev.set_index("id")
assert abs(b.loc["muon_0101", "omitted_fC"] - 1e-7) < 1e-20 and int(b.loc["muon_0101", "omitted_clouds"]) == 1
assert b.loc["muon_0102", "omitted_fC"] == 0 and abs(b.loc["muon_0102", "blocked_charge_fC"] - 0.01) < 1e-15
fl = r.clouds.set_index("id")
assert bool(fl.loc["muon_0101", "omitted"]) and not bool(fl.loc["muon_0102", "omitted"]) and not bool(fl.loc["muon_0103", "omitted"])
meta = json.load(open("run_syn/run.json"))
assert meta["class_counts"] == {"STRICT": 1, "BOUNDED": 1, "BLOCKED": 2} and abs(meta["omitted_charge_total_fC"] - 1e-7) < 1e-20, meta
w0 = r.waves(r.ev[r.ev.id == "muon_0001"].iloc[0]); w1 = r.waves(r.ev[r.ev.id == "muon_0101"].iloc[0])
for p in "UV":
    l0, i0, e0 = w0[p]; l1, i1, e1 = w1[p]
    assert np.array_equal(l0, l1), (p, l0, l1)
    assert np.abs(i1 - i0).max() <= 1e-6 * np.abs(i0).max() and np.abs(e1 - e0).max() <= 1e-6 * max(np.abs(e0).max(), 1e-30)
print("bounded == strict without the omitted cloud")
PY
ok "N4 STRICT/BOUNDED/BLOCKED classification, omission census and bounds, bounded waveforms unchanged"

python3 "$PY" analyze run "$STUB/ex" "$STUB/M_mip" ana --expect-events 5 --examples muon_0002 --seven-wire b100.csv > N5.log 2>&1 || die "N5 analyze ($(tail -3 N5.log))"
python3 - "$STUB/ex" "$STUB/M_mip" <<'PY' || die "N5 parity with the frozen-kernel mip-chain"
import sys, json, pandas as pd, numpy as np
ex, old = sys.argv[1:]
o = pd.read_csv(f"{old}/mip_events.csv").set_index("event"); n = pd.read_csv("ana/mip_events.csv").set_index("event")
missing = [c for c in o.columns if c not in n.columns]
assert not missing, missing
C = pd.read_csv("ana/frozen_vs_central33.csv").set_index("id")
wire0 = [e for e in n.index if (pd.read_csv(f"{ex}/{e}.moments.csv").wire == 0).all()]
assert len(wire0) >= 3, wire0
assert C[["U_labels_equal", "V_labels_equal"]].all().all()
for e in wire0:
    for p in "UV":
        assert C.loc[e, f"{p}_ion_rel_L2"] < 1e-6 and C.loc[e, f"{p}_electron_rel_L2"] < 1e-6, (e, p)
    for c in o.columns:
        if o[c].dtype.kind == "f":
            a, b = o.loc[e, c], n.loc[e, c]
            assert abs(a - b) <= 1e-7 * max(1.0, abs(a)), (e, c, a, b)
r = json.load(open("ana/mip_chain.json"), parse_constant=lambda c: 1 / 0)
assert r["accepted"] == 5 and r["frozen_accepted"] == 5 and r["physical_strip_labels_identical"] is True
assert r["seven_wire"]["both_accepted"] == 5 and r["seven_wire"]["Q100_rel"]["U"]["max_abs"] < 1e-9
assert r["extract"] and r["kernel_id"]
ri = "ana/root_inputs"
f = pd.read_csv(f"{ri}/fraction_vs_time.csv")
assert set(f["sample"]) >= {"accepted", "frozen_common", "frozen_k2a"} and sorted(f.t_ns.unique()) == [25, 50, 100, 200, 500, 1000, 2000, 5000, 7000]
pk = pd.read_csv(f"{ri}/peak_vs_tp.csv"); assert len(pk[pk["sample"] == "accepted"]) == 8
w = pd.read_csv(f"{ri}/examples_waveforms.csv"); assert set(w.event) == {"muon_0002"} and w.t_ns.max() == 6995
g = pd.read_csv("ana/electron_gain.csv"); assert len(g) == int(n.electrons.sum())
print("wire-0 muons", wire0)
PY
ok "N5 identical to the frozen-kernel mip-chain on wire-0 muons (labels, waveforms, integrals, peaks, 83 columns); seven-wire 100 ns comparison"

python3 "$PY" analyze run "$STUB/ex" "$STUB/M_mip" ana --expect-events 5 > N6a.log 2>&1 && die "N6 analyze overwrite"
python3 "$PY" analyze run "$STUB/ex" "$STUB/M_mip" ana2 > N6b.log 2>&1 && die "N6 analyze accepted a 5-muon run as the 977"
python3 "$PY" manifest "$STUB/M_mip/mip_events.csv" "$STUB/ex" jobs2.csv > N6c.log 2>&1 && die "N6 manifest accepted 5 muons as the 977"
python3 "$PY" manifest "$STUB/M_mip/mip_events.csv" "$STUB/ex" jobs.csv --expect 5 5 > N6d.log 2>&1 && die "N6 manifest overwrite"
ok "N6 refusals: overwrite, wrong counts"
# frozen-chain stand-in for the synthetic muons: muon_0101 blocked there (R_EFF_ABOVE_GRID), so central33 recovers it
python3 - "$STUB/M_mip" <<'PY' || die "N7 frozen stand-in"
import pandas as pd, sys, os, pathlib
old = pathlib.Path(sys.argv[1]); d = pathlib.Path("old_syn"); (d / "k2a").mkdir(parents=True)
o = pd.read_csv(old / "mip_events.csv", dtype=str, keep_default_na=False).set_index("event")
rows = []
for k, ok, st in (("muon_0001", True, "OK"), ("muon_0101", False, "R_EFF_ABOVE_GRID"),
                  ("muon_0102", False, "R_EFF_ABOVE_GRID"), ("muon_0103", False, "WIRE_NOT_IN_KERNEL")):
    r = o.loc["muon_0001"].copy() if ok else pd.Series({c: "" for c in o.columns})
    for c in ("electrons", "clusters", "ion_charge_fC", "zero_ion_electrons"):
        r[c] = o.loc["muon_0001", c]
    r["k2a_usable"], r["k2a_status"] = str(ok), st
    r.name = k; rows.append(r)
    if ok:
        os.symlink((old / "k2a" / "muon_0001").resolve(), d / "k2a" / k)
pd.DataFrame(rows).rename_axis("event").to_csv(d / "mip_events.csv")
PY
python3 "$PY" analyze run_syn syn old_syn ana_syn --expect-events 4 > N7.log 2>&1 || die "N7 analyze with bounded/blocked ($(tail -3 N7.log))"
python3 - <<'PY' || die "N7 content"
import json, pandas as pd
r = json.load(open("ana_syn/mip_chain.json"), parse_constant=lambda c: 1 / 0)
assert r["class_counts"] == {"STRICT": 1, "BOUNDED": 1, "BLOCKED": 2}, r["class_counts"]
assert [x["event"] for x in r["recovered_vs_frozen"]] == ["muon_0101"] and r["frozen_accepted_now_blocked"] == []
assert sorted(x["event"] for x in r["blocked"]) == ["muon_0102", "muon_0103"]
m = pd.read_csv("ana_syn/root_inputs/examples_meta.csv"); assert "muon_0101" in set(m.event)      # recovered example
f = pd.read_csv("ana_syn/root_inputs/fraction_vs_time.csv"); assert set(f["sample"]) == {"accepted", "frozen_common", "recovered", "frozen_k2a"}
e = pd.read_csv("ana_syn/mip_events.csv"); assert e.k2a_usable.tolist() == [True, True, False, False]
PY
ok "N7 analyze with STRICT, BOUNDED (recovered vs frozen) and BLOCKED muons: census, recovered example, samples"
# N8 read-only 2M Edep reference on a synthetic export tree (2 chunks x 3 channels, frozen-selection rows embedded)
python3 - "$HERE/../../p3_wiretruth_1000_selection.csv" <<'PY' || die "N8 synthetic exports"
import csv, json, hashlib, random, pathlib, sys
sel = list(csv.DictReader(open(sys.argv[1])))
CH = {"Jpsi": "jpsi40-bore", "Phi": "phi40-bore", "Omega": "omega40-bore"}
cols = ["event","hit_index","track_id","station","det_id","pdg","u_in_mm","v_in_mm","w_in_mm","u_out_mm","v_out_mm","w_out_mm",
        "theta_u_in_deg","theta_w_in_deg","path_length_mm","edep_eV","edep_GeV","pu_in_GeV","pv_in_GeV","pw_in_GeV"]
random.seed(1)
n_sel = 0
for ch, src in CH.items():
    for i in (1, 2):
        d = pathlib.Path(f"exp/{ch.lower()}/chunk{i:04d}"); d.mkdir(parents=True)
        rows = [{c: r.get(c, "0") for c in cols} for r in sel if r["source"] == src and int(r["chunk"]) == i]
        n_sel += len(rows)
        for k in range(200):
            L = random.uniform(6, 9); e = random.lognormvariate(8.0, 0.6); w = (L * L - 36) ** .5
            rows.append({"event": 49999 - k, "hit_index": k, "track_id": 1, "station": k % 6, "det_id": 5, "pdg": 13,
                         "u_in_mm": 0, "v_in_mm": -3, "w_in_mm": 0, "u_out_mm": 0, "v_out_mm": 3, "w_out_mm": w,
                         "theta_u_in_deg": 0, "theta_w_in_deg": 0, "path_length_mm": L, "edep_eV": e, "edep_GeV": e * 1e-9,
                         "pu_in_GeV": 0, "pv_in_GeV": 30 / L, "pw_in_GeV": 5 * w / L})
        rows.append(dict(rows[-1], pdg=211, hit_index=999))                # not a muon: never eligible
        with open(d / "geant_muon_crossings.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=cols, lineterminator="\n"); wr.writeheader(); wr.writerows(rows)
        sha = hashlib.sha256((d / "geant_muon_crossings.csv").read_bytes()).hexdigest()
        (d / "crossings_manifest.json").write_text(json.dumps({"csv_sha256": sha, "immutable_input": {
            "channel": ch, "chunk": i, "source": src, "n_generated_parent_events": 50000,
            "global_parent_index_interval": [(i - 1) * 50000, i * 50000]}}))
open("n8_expected.txt", "w").write(str(n_sel))
PY
python3 "$HERE/pi_edep_2m_reference.py" --export-root exp --out edep --chunks 2 --jobs 2 > N8.log 2>&1 || die "N8 edep reference ($(tail -2 N8.log))"
python3 - <<'PY' || die "N8 content"
import json, pandas as pd
s = json.load(open("edep/summary.json")); n = int(open("n8_expected.txt").read())
f = s["frozen_1000_selection"]
assert s["chunks_scanned"] == 6 and s["crossings_read"] == 6 * 201 + n, s["crossings_read"]
assert s["eligible_crossings"] == 6 * 200 + n, s["eligible_crossings"]
assert f["in_scanned_chunks"] == n and f["identity_found"] == n and f["edep_equal"] == n and f["eligible_under_choose"] == n, f
h = pd.read_csv("edep/histograms.csv")
for (ch, p, v), g in h.groupby(["channel", "population", "variable"]):
    m = [x for x in s["moments"] if (x["channel"], x["population"], x["variable"]) == (ch, p, v)][0]
    assert g["count"].sum() == m["n"], (ch, p, v)
PY
cp -r exp exp_bad && echo "0,0,1,0,0,13,0,-3,0,0,3,7,0,0,7.6,3000,3e-6,0,4,4" >> exp_bad/phi/chunk0002/geant_muon_crossings.csv
python3 "$HERE/pi_edep_2m_reference.py" --export-root exp_bad --out edep_bad --chunks 2 --jobs 2 > N8b.log 2>&1 && die "N8 modified export accepted"
grep -q "differs from its manifest" N8b.log || die "N8 wrong refusal ($(tail -1 N8b.log))"
ok "N8 2M Edep reference: identical eligibility, frozen 1000 identities and Edep found, histogram/moment census, SHA refusal"
echo "ALL PASS (central33 PI waveform chain)"
