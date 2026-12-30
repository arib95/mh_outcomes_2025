#!/usr/bin/env python3
"""Prepare and finalise the zero-imputation TCP self-report submatrix from OpenNeuro ds005237.

Workflow:
  1. Extract the sentinel-cleaned 245 x 719 self-report candidate matrix directly from an
     official OpenNeuro ds005237 (v1.1.3) directory:
       python3 Scripts/tools/prepare_tcp_submatrix.py extract \
         --ds005237 /path/to/ds005237 \
         --work-dir /path/to/tcp_work

  2. Select the maximum-information complete submatrix in R (175 participants x 581 items):
       Rscript Scripts/tools/complete_submatrix.R \
         /path/to/tcp_work/submatrix/tcp_245x719_sentinel_cleaned.csv \
         /path/to/tcp_work/submatrix/tcp_245x719_optimal

  3. Validate and write the final complete-case TCP input files (psychometric_matrix.csv
     and item_response_schema.csv) for Scripts/tools/component_planes.R:
       python3 Scripts/tools/prepare_tcp_submatrix.py finalize \
         --work-dir /path/to/tcp_work \
         [--wide-diagnoses /path/to/wide_diagnoses.csv]
"""

import argparse
import csv
import math
import shutil
from collections import Counter
from pathlib import Path

TCP_INST_TO_TSV = {
    "asi": "anxsi01.tsv",
    "bapq": "bapq01.tsv",
    "bis": "bis01.tsv",
    "bisbas": "bisbas01.tsv",
    "cerq": "cerq01.tsv",
    "cogfq": "cogfq01.tsv",
    "ctq": "ctq01.tsv",
    "dass": "dass01.tsv",
    "dospert": "dospert01.tsv",
    "ecr": "ecr01.tsv",
    "mspss": "mspss01.tsv",
    "nffi": "nffi01.tsv",
    "poms": "poms01.tsv",
    "pss": "pss01.tsv",
    "pum": "pum01.tsv",
    "rrs": "rrs01.tsv",
    "rsri": "rsri01.tsv",
    "shaps": "shaps01.tsv",
    "stai": "stai01.tsv",
    "tci": "tci01.tsv",
    "teps": "teps01.tsv",
}

DEFAULT_SCHEMA_719 = Path(__file__).resolve().parent.parent / "schemas" / "tcp_item_response_schema_719.csv"


def load_schema_719(schema_path: Path):
    if not schema_path.is_file():
        raise FileNotFoundError(f"Schema file not found: {schema_path}")
    with schema_path.open("r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter=";"))
    if len(rows) != 719:
        raise ValueError(f"Expected 719 candidate self-report items in {schema_path}, found {len(rows)}")
    schema = {}
    ordered_vars = []
    for r in rows:
        var = r["var"].strip()
        levels = [int(x) for x in r["valid_levels"].strip().split("|")]
        schema[var] = {
            "var": var,
            "kind": r["kind"].strip(),
            "valid_levels": r["valid_levels"].strip(),
            "levels_set": set(levels),
            "source_bank": r.get("source_bank", "").strip(),
        }
        ordered_vars.append(var)
    return ordered_vars, schema


def load_ds005237_participant_ids(ds_dir: Path):
    pt_path = ds_dir / "participants.tsv"
    if not pt_path.is_file():
        raise FileNotFoundError(f"Missing participants.tsv in {ds_dir}")
    pids = []
    with pt_path.open("r", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            raw = r["participant_id"].strip()
            ndar = raw.replace("sub-NDARINV", "NDAR_INV") if raw.startswith("sub-NDARINV") else raw
            pids.append(ndar)
    if len(pids) != 245 or len(set(pids)) != 245:
        raise ValueError(f"Expected 245 unique participants in {pt_path}, found {len(pids)}")
    return pids


def cmd_extract(args):
    ds_dir = Path(args.ds005237).resolve()
    work_dir = Path(args.work_dir).resolve()
    schema_path = Path(args.schema).resolve() if args.schema else DEFAULT_SCHEMA_719

    ordered_vars, schema = load_schema_719(schema_path)
    pids = load_ds005237_participant_ids(ds_dir)

    pheno_dir = ds_dir / "phenotype"
    tsv_by_inst = {}
    for inst, fn in TCP_INST_TO_TSV.items():
        fpath = pheno_dir / fn
        if not fpath.is_file():
            raise FileNotFoundError(f"Missing OpenNeuro phenotype TSV: {fpath}")
        with fpath.open("r", encoding="latin1") as f:
            rdr = csv.DictReader(f, delimiter="\t")
            tsv_by_inst[inst] = {
                r["subjectkey"].strip(): r
                for r in rdr
                if r.get("subjectkey", "").strip().startswith("NDAR_")
            }

    sub_dir = work_dir / "submatrix"
    sub_dir.mkdir(parents=True, exist_ok=True)

    cleaned_csv = sub_dir / "tcp_245x719_sentinel_cleaned.csv"
    n_valid = 0
    n_missing = 0
    n_sentinel = 0

    with cleaned_csv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["participant_id"] + ordered_vars)
        for pid in pids:
            out_row = [pid]
            for var in ordered_vars:
                _, inst, code = var.split(".", 2)
                raw = tsv_by_inst[inst].get(pid, {}).get(code, "").strip()
                if raw in ("", "NA", "n/a", "N/A", "#N/A", "NaN", "nan"):
                    n_missing += 1
                    out_row.append("NA")
                    continue
                fv = float(raw)
                if not math.isfinite(fv):
                    n_missing += 1
                    out_row.append("NA")
                    continue
                iv = int(round(fv))
                if abs(fv - iv) > 1e-8:
                    raise ValueError(f"Non-integer response {raw!r} in {var} for {pid}")
                if iv not in schema[var]["levels_set"]:
                    n_sentinel += 1
                    out_row.append("NA")
                else:
                    n_valid += 1
                    out_row.append(str(iv))
            w.writerow(out_row)

    schema_out = sub_dir / "item_response_schema_719.csv"
    with schema_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["var", "kind", "valid_levels", "observed_invalid_codes", "n_invalid", "source_bank"])
        for var in ordered_vars:
            info = schema[var]
            w.writerow([info["var"], info["kind"], info["valid_levels"], "", "0", info["source_bank"]])

    print(f"Wrote {cleaned_csv} ({len(pids)} participants x {len(ordered_vars)} candidate items)")
    print(f"  valid cells={n_valid:,}, blank/unobserved={n_missing:,}, sentinel_masked={n_sentinel:,}")
    print(f"Wrote {schema_out}")


def cmd_finalize(args):
    work_dir = Path(args.work_dir).resolve()
    sub_dir = work_dir / "submatrix"
    data_dir = work_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    opt_csv = Path(args.optimal_csv).resolve() if args.optimal_csv else (sub_dir / "tcp_245x719_optimal_numeric_submatrix.csv")
    schema_in = Path(args.schema).resolve() if args.schema else (sub_dir / "item_response_schema_719.csv")
    if not schema_in.is_file():
        schema_in = DEFAULT_SCHEMA_719
    _, schema = load_schema_719(schema_in)

    if not opt_csv.is_file():
        raise FileNotFoundError(
            f"Complete submatrix CSV not found: {opt_csv}. "
            "Run complete_submatrix.R on tcp_245x719_sentinel_cleaned.csv first."
        )

    with opt_csv.open("r", encoding="utf-8-sig") as f:
        rdr = csv.reader(f, delimiter=";")
        hdr = [h.strip().strip('"') for h in next(rdr)]
        rows = [[c.strip().strip('"') for c in r] for r in rdr]

    if not hdr or hdr[0] != "participant_id":
        raise ValueError(f"Expected first column 'participant_id', got {hdr[:1]}")
    kept_cols = hdr[1:]

    dst_pm = data_dir / "psychometric_matrix.csv"
    with dst_pm.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["participant_id"] + kept_cols)
        for r in rows:
            pid = r[0]
            if not pid.startswith("NDAR_"):
                raise ValueError(f"Invalid participant_id: {pid!r}")
            out_r = [pid]
            for j, cname in enumerate(kept_cols):
                val_str = r[j + 1].replace(",", ".")
                if val_str in ("", "NA", "NaN"):
                    raise ValueError(f"Missing value at {pid}, {cname}")
                iv = int(round(float(val_str)))
                if iv not in schema[cname]["levels_set"]:
                    raise ValueError(f"Out-of-schema value {iv} in {cname}")
                out_r.append(str(iv))
            w.writerow(out_r)

    dst_schema = data_dir / "item_response_schema.csv"
    with dst_schema.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["var", "kind", "valid_levels", "observed_invalid_codes", "n_invalid", "source_bank"])
        for cname in kept_cols:
            sr = schema[cname]
            w.writerow([sr["var"], sr["kind"], sr["valid_levels"], "", "0", sr["source_bank"]])

    if args.wide_diagnoses:
        src_dx = Path(args.wide_diagnoses).resolve()
        shutil.copy2(src_dx, data_dir / "wide_diagnoses.csv")

    insts = dict(sorted(Counter(c.split(".")[1] for c in kept_cols).items()))
    print(f"Validated {dst_pm}: {len(rows)} participants x {len(kept_cols)} items (zero NA, zero invalid codes).")
    print(f"Retained questionnaires ({len(insts)}): {insts}")


def main():
    p = argparse.ArgumentParser(description="Prepare and finalise the complete-case TCP self-report submatrix from OpenNeuro ds005237.")
    sub = p.add_subparsers(dest="command", required=True)

    p_ext = sub.add_parser("extract", help="Extract sentinel-cleaned 245 x 719 self-report matrix from ds005237.")
    p_ext.add_argument("--ds005237", required=True, help="Path to OpenNeuro ds005237 root directory.")
    p_ext.add_argument("--work-dir", required=True, help="Working directory where submatrix/ files will be written.")
    p_ext.add_argument("--schema", default=None, help="Optional path to 719-item response schema CSV.")
    p_ext.set_defaults(func=cmd_extract)

    p_fin = sub.add_parser("finalize", help="Validate complete_submatrix.R output and write data/ files.")
    p_fin.add_argument("--work-dir", required=True, help="Working directory containing submatrix/ and target data/.")
    p_fin.add_argument("--optimal-csv", default=None, help="Optional path to *_numeric_submatrix.csv from complete_submatrix.R.")
    p_fin.add_argument("--schema", default=None, help="Optional path to 719-item response schema CSV.")
    p_fin.add_argument("--wide-diagnoses", default=None, help="Optional path to wide_diagnoses.csv to copy into data/.")
    p_fin.set_defaults(func=cmd_finalize)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
