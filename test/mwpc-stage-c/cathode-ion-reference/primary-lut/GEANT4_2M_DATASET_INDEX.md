# NA60+ 2-million-parent-per-channel Geant4 campaign: canonical dataset index

**Recorded 2026-12-02 for MSc reproducibility.** This is a pointer to previously completed simulations and QA, not a new physics run. Paths and sizes were confirmed by the researcher on 2026-12-02. The November 28 QA result below is historical; no fresh 34 GB scan was performed in this documentation pass.

## Canonical WSL path

    /home/stanm/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/

The two relevant datasets under that directory are:

| Dataset | Directory name | Reported size |
|---|---|---:|
| Frozen Geant4 native production (J/psi, phi, omega) | pi_geant4_2m_parent_campaign_v1 | 176 GB |
| Derived gas-crossing exports | pi_six_geometry_2m_native_exports_v1 | 34 GB |

Each contains channels jpsi, phi and omega, split into 40 chunks per channel (chunk0001 through chunk0040), with 50,000 generated parent events per chunk: **2M generated parents per channel / 6M total**. Number of generated parent events is not the number of muon gas crossings.

- Per merged native Geant4 chunk: HitsMuonSpec.root, MCKine.root, MuonReferencePlanes.root, geometry.root, na6pLayout.ini, completed.json, command.json, validation.log, plus raw_workers and other source files.
- Per exported chunk: **geant_muon_crossings.csv**, **crossings_manifest.json**, export.log.
- A known existing example is jpsi/chunk0028 in both datasets.
- Earlier QA, **2026-11-28**, reported all 120 native exports, approximately 33.18 GiB CSV total, with structural and SHA-256 checks PASS. It is historical evidence, not freshly rerun here.
- The older pi_geant4_hit_validation_v1 directory was missing from this machine in the 2026-12-02 inspection and is **not necessary** for analysis of native exports.

## Where energy deposition is: edep_eV is already exported

The existing [native ROOT exporter](../../export_c_geant_muon_crossings.C) writes two explicit energy-deposition columns: **edep_GeV** and **edep_eV**. The existing [10k/channel selector](../../pi_penning057_select_original2m_v1.py) requires edep_eV and uses gas crossing geometry/kinematics. Therefore **do not rediscover the ROOT schema to begin the Geant4 energy-loss histogram**.

Known CSV example:

    /home/stanm/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_six_geometry_2m_native_exports_v1/jpsi/chunk0028/geant_muon_crossings.csv

Minimal read-only check on a single example:

~~~bash
G="$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c"
CSV="$G/pi_six_geometry_2m_native_exports_v1/jpsi/chunk0028/geant_muon_crossings.csv"
python3 - "$CSV" <<'PY'
import csv, sys
with open(sys.argv[1], newline="") as f:
    reader = csv.DictReader(f)
    assert "edep_eV" in reader.fieldnames, reader.fieldnames
    print("Known fields include edep_eV:", "edep_eV" in reader.fieldnames)
    for _, row in zip(range(5), reader):
        print({k: row.get(k) for k in (
            "event", "hit_index", "track_id", "pdg", "station",
            "det_id", "path_length_mm", "edep_eV")})
PY
~~~

This only reads the first five crossing records and does not run Geant4, Heed, Garfield or K2A.

## Identity, provenance and previous selection

**Do not conflate datasets:** the smaller 1000-crossing frozen wire-truth source [p3_wiretruth_1000_selection.json](../../p3_wiretruth_1000_selection.json) was selected from an earlier 30k-source ZIP, **not directly from this 2M/channel production**. The frozen Garfield++ 2100 V archive reuses those 1000 crossings. It is thus the correct source for a matched Geant4→Garfield→K2A plot, while the 2M/channel exports are the appropriate independent large-statistics Edep source. Label the difference explicitly in figures and thesis text.



Use the **composite crossing identity** (source, chunk, local event, gas-hit index) and check track, station, detector and PDG. Local event and track IDs repeat across chunks. A K2A archive name like muon_0587 is **not** itself a unique native Geant4 identity; match the archived .event.json first.

The manifest records the chunk's source hashes, exporter hash and crossing counts. There is no need to reread all large ROOT files to use the already checksum-validated exports.

Existing [pi_penning057_select_original2m_v1.py](../../pi_penning057_select_original2m_v1.py) selects 250 eligible parents per 50k chunk, or 10,000 selected eligible crossings per channel, using deterministic SHA rankings. It retains edep_eV, gas path, momentum, identifiers and an ionization seed. These are selected crossings, **not** a sample of zero-hit parents for detector efficiency.

The existing [pi_2m_native_six_geometry_fold.py](../../pi_2m_native_six_geometry_fold.py) analyzes six Garfield drift/collection map geometries; it is not the newer 2100V Garfield avalanche + K2A induced-signal pipeline.

## Matched 1000-crossing PI comparison

The actual frozen 2100 V campaign uses the *same 1000 Geant4 selections* as [p3_wiretruth_1000_selection.csv](../../p3_wiretruth_1000_selection.csv), which already contains edep_eV. Do not reopen the 34 GB native exports for this PI study. The read-only event-identity matching script is [pi_landau_match.py](pi_landau_match.py), with procedure and caveats at [PI_LANDAU_MATCH_20261202.md](PI_LANDAU_MATCH_20261202.md).

## PI Landau-like sanity check: correct scope

Compare (a) Geant4 E_dep per eligible muon gas crossing, (b) Heed primary electron counts, (c) Garfield avalanche-ion charge and (d) K2A **induced** strip charge at a specified integration time, on the **same crossing selection wherever event identities can be matched**. If the older archive identifiers cannot be joined exactly, describe the populations honestly and compare normalized distributions with compatible particle/path/angle cuts.

The high-ionization tail of the archived Garfield sample is disproportionately affected by strict K2A event-domain blocking; an inclusive Geant4 E_dep distribution versus selected K2A charge must **not** be presented as identical populations. Also, neither the MPV nor the fitted Landau width is physically expected to be identical across stages: avalanche gain fluctuations, charge induction/sharing, integration and shaping change them.

## Source-of-truth code and thesis notes

- [PI_2M_MUON_DATA_RETENTION.md](../../PI_2M_MUON_DATA_RETENTION.md): immutable campaign, schema, parent-event IDs, gas hit/step meaning, backup.
- [export_c_geant_muon_crossings.C](../../export_c_geant_muon_crossings.C): edep_eV conversion from native ROOT hits.
- [pi_2m_export_completed_chunks.py](../../pi_2m_export_completed_chunks.py): per-chunk immutable source/output verification.
- [pi_penning057_select_original2m_v1.py](../../pi_penning057_select_original2m_v1.py): deterministic eligible crossing selection.
- [THESIS_METHODS_20261202.md](THESIS_METHODS_20261202.md): complete avalanche, S0, primary LUT, K2A, validation and six-station runtime methods.

Do not conflate the full 2M/channel production with earlier ~100k/channel pilots or older geometry studies.
