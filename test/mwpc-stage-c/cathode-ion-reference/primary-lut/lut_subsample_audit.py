#!/usr/bin/env python3
"""Training-only data-density audit for the 2100 V primary LUT.

NO Garfield rerun, NO holdout events, NO sealed events, NO LUT edits.
Subsamples the already archived complete per-primary records at
100,250,500,1000 records per folded cell, where enough exist.
Quantifies precision of gain, zero fraction, r_eff and tail versus
available training-pool statistics; does NOT validate position-dependent
timing or prove that fewer records would improve the model.

Needs numpy only. All results in a new directory; no plots/PDFs.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np


def ensure(x,msg):
    if not x:raise RuntimeError(msg)


def st(x):
    x=np.asarray(x,float)
    if not len(x):return None
    return {"mean":float(x.mean()),"RMS":float(x.std()),
            "p10":float(np.percentile(x,10)),
            "p90":float(np.percentile(x,90))}


def record_sources(lut, z, meta, n_records):
    """Return extra-record mask and provenance; support actual legacy LUT2.

    In pre-v2.2 builds, rec_extra was not stored. Their builder sorted all
    records by (event, primary, cloud_rank), and extra_* events sort before
    archive muon_* events. Infer only if saved event lists prove that
    ordering and metadata counts agree; otherwise preserve unknown status.
    """
    n_extra = int(meta.get("records_extra", 0))
    n_archive = int(meta.get("records_archive", n_records - n_extra))
    ensure(n_extra >= 0 and n_archive >= 0 and
           n_extra + n_archive == n_records,
           "LUT metadata archive/extra record counts inconsistent")
    if "rec_extra" in z.files:
        extra = np.asarray(z["rec_extra"], dtype=bool)
        ensure(extra.shape == (n_records,), "Stored rec_extra has wrong shape")
        ensure(int(extra.sum()) == n_extra,
               "Stored rec_extra conflicts with LUT metadata")
        return extra, "stored"
    if n_extra == 0:
        return np.zeros(n_records, dtype=bool), "no extra records"
    train_path = lut / "train_events.txt"
    extra_path = lut / "extra_events.txt"
    if not train_path.is_file() or not extra_path.is_file():
        return None, "unknown: no rec_extra or complete build event lists"
    train = train_path.read_text().split()
    extra_events = extra_path.read_text().split()
    if (not train or not extra_events or
        not all(v.startswith("extra_") for v in extra_events) or
        not all(not v.startswith("extra_") for v in train) or
        min(train) <= max(extra_events)):
        return None, "unknown: could not prove archive/extra event sorting"
    result = np.zeros(n_records, dtype=bool)
    result[:n_extra] = True
    return result, "inferred from frozen event-id sort order (legacy LUT)"


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--lut",required=True,type=Path)
    a.add_argument("--out",required=True,type=Path)
    a.add_argument("--sizes",default="100,250,500,1000")
    a.add_argument("--replicates",type=int,default=30)
    a.add_argument("--seed",type=int,default=4122026)
    x=a.parse_args()
    ensure(not x.out.exists(),"Refusing to overwrite existing ablation output")
    sizes=sorted({int(t) for t in x.sizes.split(",")})
    ensure(min(sizes)>=10 and x.replicates>=3,"Invalid sizes or replicates")
    meta=json.loads((x.lut/"lut.json").read_text())
    z=np.load(x.lut/"lut.npz")
    nr=len(z["rec_n"])
    ensure(nr==meta["records"] and nr>1000,"LUT metadata/record census mismatch")
    count=np.asarray(z["rec_n"],int)
    ensure(count.min()>=0,"Negative cloud count")
    owners=np.repeat(np.arange(nr),count)
    charges=np.bincount(owners,weights=z["cl_N_fC"],minlength=nr)
    rweighted=np.bincount(owners,weights=z["cl_N_fC"]*z["cl_r_eff_um"],minlength=nr)
    tail=np.bincount(owners,weights=z["cl_N_fC"]*(z["cl_r_eff_um"]>40.),minlength=nr)
    cells=z["rec_cell"].astype(int)
    extras, source_method = record_sources(x.lut, z, meta, nr)
    ensure(cells.min()>=0 and cells.max()<meta["cells"],"Bad folded-cell number")
    ensure(len(cells)==nr, "Record/cell census mismatch")
    rng=np.random.default_rng(x.seed)
    rows=[]
    for c in range(meta["cells"]):
        ix=np.flatnonzero(cells==c)
        if not len(ix):continue
        # Primary-outcome-level observations; no fake independence between clouds.
        full=ix
        for size in sizes:
            if len(full)<size:continue
            metrics={}
            # Resample COMPLETE primary outcomes; preserve within-primary
            # gain, radius and cloud correlation. Do not count clouds as
            # independent electron starts.
            draws=[rng.choice(full,size=size,replace=False)
                   for _ in range(x.replicates)]
            measures={
                "mean_charge_per_primary_fC":
                    lambda ix:float(np.mean(charges[ix])),
                "zero_ion_fraction":
                    lambda ix:float(np.mean(count[ix]==0)),
                "Q_weighted_r_eff_um":
                    lambda ix:float(np.sum(rweighted[ix])/np.sum(charges[ix]))
                    if np.sum(charges[ix])>0 else 0.,
                "Q_fraction_from_clouds_r_eff_gt40um":
                    lambda ix:float(np.sum(tail[ix])/np.sum(charges[ix]))
                    if np.sum(charges[ix])>0 else 0.
            }
            for field,fn in measures.items():
                original=fn(full)
                estimates=[fn(ix) for ix in draws]
                metrics[field]={"full":original,"repeats":st(estimates),
                                "mean_bias_vs_full":float(np.mean(estimates)-original)}
            rows.append({"cell":c,"records_available":len(ix),
                         "archive_records":int((~extras[ix]).sum()) if extras is not None else None,
                         "extra_records":int(extras[ix].sum()) if extras is not None else None,
                         "sample_per_cell":size,"statistics":metrics})
    ensure(bool(rows),"No sampled cells: check LUT coverage and sample sizes")
    x.out.mkdir(parents=True)
    output={"scope":"TRAINING RECORDS ONLY (no heldout, no sealed, no Garfield)",
            "LUT":str(x.lut.resolve()),"records":nr,"cells":meta["cells"],
            "source_classification":source_method,
            "records_archive_metadata":int(meta.get("records_archive", nr-int(meta.get("records_extra",0)))),
            "records_extra_metadata":int(meta.get("records_extra",0)),
            "replicates":x.replicates,"seed":x.seed,"rows":rows,
            "warning":"This measures sampling precision and source heterogeneity, not true-vs-fast physics accuracy. "
                      "Reducing records cannot cure spatial aliasing without a conditional model."}
    (x.out/"sampling_precision.json").write_text(
        json.dumps(output,indent=2,allow_nan=False)+"\n")
    table=x.out/"sampling_precision.csv"
    with table.open("w",newline="") as f:
        wr=csv.writer(f)
        wr.writerow(["cell","n_full","archive_n","extra_n","n_draw","metric",
                     "value_full","repeated_mean","repeated_RMS","bias_vs_full"])
        for r in rows:
            for key,stats in r["statistics"].items():
                wr.writerow([r["cell"],r["records_available"],r["archive_records"],
                             r["extra_records"],r["sample_per_cell"],key,stats["full"],
                             stats["repeats"]["mean"],stats["repeats"]["RMS"],
                             stats["mean_bias_vs_full"]])
    print("PASS LUT2 record-density diagnostic:",len(rows),"cell x size rows")
    print("Record source classification:",source_method)
    print("This is NOT heldout physics validation.")
    print("CSV:",table)


if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("LUT SUBSAMPLE ERROR:",exc,file=sys.stderr)
        sys.exit(2)
