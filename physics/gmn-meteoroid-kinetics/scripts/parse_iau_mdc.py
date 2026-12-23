#!/usr/bin/env python3
"""Parse all 2026 IAU Meteor Data Center catalogs (full + pending) into JSON/NPZ."""
import json
import os
import numpy as np

DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data")

def safe_float(s):
    s = s.strip()
    if not s:
        return float("nan")
    try:
        return float(s)
    except ValueError:
        return float("nan")

def parse_mdc_file(path):
    rows = []
    with open(path, "r", encoding="latin-1") as f:
        for line in f:
            if not line.startswith('"'):
                continue
            parts = [p.strip().strip('"').strip() for p in line.strip().split("|")]
            if len(parts) < 28:
                continue
            rows.append({
                "lp": parts[0],
                "iau_no": int(parts[1]) if parts[1].isdigit() else -1,
                "ad_no": parts[2],
                "code": parts[3],
                "status": parts[4],
                "name": parts[6],
                "activity": parts[7],
                "sol_beg": safe_float(parts[8]),
                "sol_end": safe_float(parts[9]),
                "sol_lon": safe_float(parts[10]),
                "ra": safe_float(parts[11]),
                "dec": safe_float(parts[12]),
                "dra": safe_float(parts[13]),
                "ddec": safe_float(parts[14]),
                "vg": safe_float(parts[15]),
                "lor": safe_float(parts[16]),
                "s_lor": safe_float(parts[17]),
                "lar": safe_float(parts[18]),
                "a": safe_float(parts[22]),
                "q": safe_float(parts[23]),
                "e": safe_float(parts[24]),
                "peri": safe_float(parts[25]),
                "node": safe_float(parts[26]),
                "incl": safe_float(parts[27]),
                "parent": parts[31] if len(parts) > 31 else "",
                "ref": parts[35] if len(parts) > 35 else "",
            })
    return rows

def main():
    all_rows = []
    for fname in ["streamfulldata2026.txt", "streampending2026.txt"]:
        p = os.path.join(DATA_DIR, fname)
        if os.path.exists(p):
            r = parse_mdc_file(p)
            print(f"{fname}: {len(r)} entries")
            all_rows.extend(r)

    out_json = os.path.join(DATA_DIR, "iau_mdc_2026.json")
    with open(out_json, "w") as f:
        json.dump(all_rows, f)
    print(f"Saved {len(all_rows)} total IAU MDC entries to {out_json}")

    # Unique showers by IAU No
    unique_codes = sorted(set((r["iau_no"], r["code"], r["name"], r["status"]) for r in all_rows))
    print(f"Unique (IAUNo, Code, Name, Status) entries: {len(unique_codes)}")

if __name__ == "__main__":
    main()
