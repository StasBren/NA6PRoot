"""Compare photon_ancestry pilot runs with the archived pilot, seed by seed, and close the ion census.
usage: check_against_pilot.py ARCHIVE_DIR RUN_DIR   (exit 0 only if everything matches exactly)"""
import csv, sys
from pathlib import Path
arch, run = map(Path, sys.argv[1:3]); bad = 0
for m in ("reference", "cascade", "photons"):
    f = run / f"pilot_{m}_events.csv"
    if not f.exists(): print(m, "MISSING"); bad += 1; continue
    a = {}
    for r in csv.DictReader((arch / f"{m}.csv").open()): a.setdefault(r["seed"], r)      # one row per wire, same totals
    b = {r["seed"]: r for r in csv.DictReader(f.open())}
    if set(a) != set(b): print(m, "different seeds"); bad += 1; continue
    keys = (("electrons", "electrons"), ("ions", "ions"), ("photon_tracks", "photons"), ("callbacks", "callbacks"))
    diff = [(s, k, a[s][k], b[s][q]) for s in a for k, q in keys if int(a[s][k]) != int(b[s][q])]
    miss = sum(int(r["ions"]) - int(r["callbacks"]) for r in a.values()); pi = sum(int(r["photoion"]) for r in b.values())
    perseed = [s for s in b if int(b[s]["ions"]) - int(b[s]["callbacks"]) != int(b[s]["photoion"]) or int(b[s]["check"]) or int(b[s]["crossed_wire"]) or int(b[s]["out_of_gas"])]
    bad += len(diff) + len(perseed) + (miss != pi)
    print(f"{m}: {len(b)} seeds, {len(diff)} differences from the archive, ions without callback {miss}, photoionisations {pi}, seeds with an open census {len(perseed)}")
    for d in diff[:10]: print("   ", d)
print("PASS" if not bad else "FAIL"); sys.exit(bool(bad))
