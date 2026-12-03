#!/usr/bin/env python3
"""Reversible disk cleanup of completed K2A diagnostics, NOT physics inputs.
Default plan only. Archive exact allowlisted redundant waveform CSVs as gzip,
verify decompressed SHA256/size before removing the uncompressed copy.
Restore exact bytes on demand. No recursive deletion or wildcard selection.
Run only when no diagnostic is writing to these completed directories.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

# Keep sparse_150.csv, sparse_7000.csv and long_jobs.csv available:
# existing translation/central comparison scripts explicitly consume them.
# Keep central33 waveforms, both mixed ledgers/moments, all kernel/Green tables,
# full RKF paths, ROOT archives, manifests, metrics, summaries and logs.
ALLOW = {
    "k2a_sparse_parity_v1": (
        "PASS_NUMERICAL_PARITY",
        ("reference_150.csv", "reference_7000.csv", "sparse_100_endpoint.csv")),
    "k2a_anode_parity_v1": (
        "PASS_ANODE_NUMERICAL_PARITY",
        ("sparse_endpoint100.csv", "anode_endpoint100.csv",
         "sparse_waveform150.csv", "anode_waveform150.csv",
         "sparse_waveform7000.csv", "anode_waveform7000.csv")),
    "k2a_wire_event_audit_v1": (
        "DIAGNOSTIC_ONLY", ("translated_150.csv", "translated_7000.csv")),
}
CHUNK = 4 * 1024 * 1024

def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def fingerprint(p, zipped=False):
    h = hashlib.sha256()
    n = 0
    opener = gzip.open if zipped else open
    with opener(p, "rb") as f:
        while True:
            b = f.read(CHUNK)
            if not b:
                break
            h.update(b)
            n += len(b)
    return n, h.hexdigest()

def size(n):
    return f"{n / 2**20:,.1f} MiB"

def safe(p, root):
    need(p.resolve().is_relative_to(root), f"path outside root: {p}")
    need(not p.is_symlink(), f"symlink refused: {p}")
    if p.exists():
        need(p.is_file(), f"not a regular file: {p}")
    return p

def atomic_link(tmp, target):
    # No replacement of an existing destination, even on a race.
    os.link(tmp, target)
    tmp.unlink()

def archive(p, z, m):
    need(p.is_file(), f"source missing: {p}")
    before = p.stat()
    if z.exists() or m.exists():
        need(z.is_file() and m.is_file(), f"incomplete previous archive, inspect: {p}")
        rec = json.loads(m.read_text())
        raw = fingerprint(p)
        need(raw == (rec["bytes"], rec["sha256"]) == fingerprint(z, True),
             f"existing archive differs: {p}")
    else:
        fd, t = tempfile.mkstemp(prefix=".k2a-archive-", dir=p.parent)
        os.close(fd)
        tmp = Path(t)
        try:
            h = hashlib.sha256()
            n = 0
            with p.open("rb") as inp, tmp.open("wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=3, mtime=0) as out:
                    while True:
                        b = inp.read(CHUNK)
                        if not b:
                            break
                        h.update(b)
                        n += len(b)
                        out.write(b)
                raw.flush()
                os.fsync(raw.fileno())
            need((n, h.hexdigest()) == fingerprint(tmp, True), f"gzip verification failed: {p}")
            need(tmp.stat().st_size < n, f"archive does not save space: {p}")
            need(p.stat().st_size == before.st_size and p.stat().st_mtime_ns == before.st_mtime_ns
                 and fingerprint(p) == (n, h.hexdigest()), f"source changed: {p}")
            rec = dict(file=p.name, bytes=n, sha256=h.hexdigest(),
                       gzip_bytes=tmp.stat().st_size, mtime_ns=before.st_mtime_ns,
                       mode=before.st_mode & 0o777)
            atomic_link(tmp, z)
            # Metadata must exist before original is removed. If interrupted,
            # the original is retained; refuse incomplete archives on retry.
            with m.open("x") as f:
                json.dump(rec, f, indent=2)
                f.write("\n")
                f.flush()
                os.fsync(f.fileno())
        finally:
            tmp.unlink(missing_ok=True)
    need(p.stat().st_size == before.st_size and p.stat().st_mtime_ns == before.st_mtime_ns,
         f"source changed before removal: {p}")
    need(p.is_file() and not p.is_symlink(), f"source changed type: {p}")
    saved = p.stat().st_size - z.stat().st_size - m.stat().st_size
    p.unlink()
    print("ARCHIVED", p.name, "saved", size(saved), flush=True)
    return saved

def restore(p, z, m):
    need(z.is_file() and m.is_file(), f"archive missing: {p}")
    rec = json.loads(m.read_text())
    need(rec["file"] == p.name, f"wrong archive metadata: {p}")
    wanted = (rec["bytes"], rec["sha256"])
    need(fingerprint(z, True) == wanted, f"corrupt archive: {z}")
    if p.exists():
        need(fingerprint(p) == wanted, f"existing original differs: {p}")
        print("ALREADY RESTORED", p.name)
        return
    fd, t = tempfile.mkstemp(prefix=".k2a-restore-", dir=p.parent)
    os.close(fd)
    tmp = Path(t)
    try:
        with gzip.open(z, "rb") as inp, tmp.open("wb") as out:
            shutil.copyfileobj(inp, out, length=CHUNK)
            out.flush()
            os.fsync(out.fileno())
        need(fingerprint(tmp) == wanted, f"restored hash mismatch: {p}")
        os.chmod(tmp, rec["mode"])
        os.utime(tmp, ns=(rec["mtime_ns"], rec["mtime_ns"]))
        atomic_link(tmp, p)
        print("RESTORED", p.name, "(gzip retained)")
    finally:
        tmp.unlink(missing_ok=True)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", nargs="?", choices=("plan", "archive", "restore"), default="plan")
    p.add_argument("--root", type=Path, default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--only", choices=tuple(ALLOW))
    p.add_argument("--apply", action="store_true", help="required for archive or restore")
    a = p.parse_args()
    root = a.root.resolve(strict=True)
    need(root.is_dir(), "run root missing")
    if a.mode != "plan":
        need(a.apply, "write operation requires explicit --apply")
    # A successful combined domain pilot and completed v2 mixed run are
    # required before retiring the redundant diagnostics from active storage.
    import csv
    with (root/"k2a_central33_combined_pilot_v1/crossings.csv").open() as f:
        gate = list(csv.DictReader(f))
    need(len(gate) == 4297 and len({r["id"] for r in gate}) == 4297
         and all(r["bounded_usable"] == "1" for r in gate), "combined pilot census incomplete")
    mixed = json.loads((root/"mixed_fast_10000_v2/summary.json").read_text())
    need(mixed["status"] == "MIXED_CHAIN_DIAGNOSTIC_COMPLETE"
         and sum(mixed["statuses"].values()) == 8897, "mixed v2 incomplete")
    total = saved = 0
    for d, (status, names) in ALLOW.items():
        if a.only and a.only != d:
            continue
        folder = root/d
        need(folder.is_dir() and not folder.is_symlink(), f"unexpected directory: {folder}")
        summary = safe(folder/"summary.json", root)
        need(json.loads(summary.read_text())["status"] == status, f"diagnostic not complete: {d}")
        print("\n", d, sep="")
        for name in names:
            f = safe(folder/name, root)
            z = safe(folder/(name+".gz"), root)
            m = safe(folder/(name+".gz.json"), root)
            if f.exists():
                total += f.stat().st_size
            if a.mode == "plan":
                if f.exists():
                    print("CANDIDATE", name, size(f.stat().st_size))
                elif z.exists() and m.exists():
                    print("ARCHIVED ", name, size(z.stat().st_size))
                elif z.exists() or m.exists():
                    print("INCOMPLETE ARCHIVE — inspect", name)
                else:
                    print("ABSENT", name)
            elif a.mode == "archive":
                if f.exists():
                    saved += archive(f, z, m)
                elif z.exists() and m.exists():
                    rec = json.loads(m.read_text())
                    need(fingerprint(z, True) == (rec["bytes"], rec["sha256"]), f"archive corrupt: {z}")
                    print("ALREADY ARCHIVED", name)
                elif z.exists() or m.exists():
                    raise RuntimeError(f"incomplete archive: {name}")
                else:
                    print("ABSENT", name)
            elif z.exists() or m.exists():
                restore(f, z, m)
            else:
                print("NO ARCHIVE", name)
    print("\nOriginal candidate bytes:", total, "("+size(total)+")")
    if a.mode == "archive":
        print("Net space reclaimed:", size(saved))
    print("Disk free:", size(shutil.disk_usage(root).free))
    print("All physics inputs, kernels, active replay inputs, metrics and provenance retained.")
if __name__ == "__main__":
    main()
