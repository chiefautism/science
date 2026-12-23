#!/usr/bin/env python3
"""Fast streaming parser for Global Meteor Network (GMN) yearly trajectory summary files."""
import glob
import os
import sys
import numpy as np

DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data")

# Column indices (0-based, semicolon-separated):
#  0: Unique trajectory ID
#  1: Beginning Julian date
#  2: Beginning UTC Time
#  3: IAU No
#  4: IAU code
#  5: Sol lon (deg)
#  7: RAgeo (deg),  8: +/-
#  9: DECgeo (deg), 10: +/-
# 11: LAMgeo (deg), 13: BETgeo (deg)
# 15: Vgeo (km/s), 16: +/-
# 17: LAMhel (deg), 19: BEThel (deg), 21: Vhel (km/s)
# 23: a (AU), 25: e, 27: i (deg), 29: peri (deg), 31: node (deg), 33: Pi (deg)
# 37: q (AU), 43: Q (AU), 49: TisserandJ
# 57: Elev (deg), 59: Vinit (km/s), 61: Vavg (km/s)
# 67: HtBeg (km), 73: HtEnd (km)
# 75: Duration (s), 76: Peak AbsMag, 77: Peak Ht (km), 78: F param, 79: Mass kg
# 80: Qc (deg), 81: MedianFitErr (arcsec), 82: Beg in FOV, 83: End in FOV, 84: Num stat

FLOAT_COLS = [
    ("jd", 1, np.float64),
    ("sol_lon", 5, np.float32),
    ("ra_geo", 7, np.float32),
    ("ra_err", 8, np.float32),
    ("dec_geo", 9, np.float32),
    ("dec_err", 10, np.float32),
    ("lam_geo", 11, np.float32),
    ("bet_geo", 13, np.float32),
    ("v_geo", 15, np.float32),
    ("v_geo_err", 16, np.float32),
    ("v_hel", 21, np.float32),
    ("a", 23, np.float32),
    ("e", 25, np.float32),
    ("incl", 27, np.float32),
    ("peri", 29, np.float32),
    ("node", 31, np.float32),
    ("q", 37, np.float32),
    ("tj", 49, np.float32),
    ("elev", 57, np.float32),
    ("v_init", 59, np.float32),
    ("v_avg", 61, np.float32),
    ("ht_beg", 67, np.float32),
    ("ht_end", 73, np.float32),
    ("duration", 75, np.float32),
    ("peak_mag", 76, np.float32),
    ("peak_ht", 77, np.float32),
    ("f_param", 78, np.float32),
    ("mass_kg", 79, np.float32),
    ("qc", 80, np.float32),
    ("fit_err", 81, np.float32),
]

def parse_files(files, out_path):
    bufs = {name: [] for name, _, _ in FLOAT_COLS}
    iau_no = []
    year_arr = []
    beg_fov = []
    end_fov = []
    num_stat = []

    total = 0
    bad = 0
    for fpath in sorted(files):
        yr_str = os.path.basename(fpath).split("_")[-1].split(".")[0]
        yr = int(yr_str) if yr_str.isdigit() else 0
        cnt = 0
        with open(fpath, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line[0] == "#" or line[0] == "\n" or line[0] == "\r":
                    continue
                parts = line.split(";")
                if len(parts) < 85:
                    bad += 1
                    continue
                try:
                    ino = int(parts[3].strip())
                    nstat = int(parts[84].strip())
                    bf = parts[82].strip() == "True"
                    ef = parts[83].strip() == "True"
                    vals = [float(parts[idx].strip()) for _, idx, _ in FLOAT_COLS]
                except ValueError:
                    bad += 1
                    continue
                iau_no.append(ino)
                year_arr.append(yr)
                beg_fov.append(bf)
                end_fov.append(ef)
                num_stat.append(nstat)
                for (name, _, _), v in zip(FLOAT_COLS, vals):
                    bufs[name].append(v)
                cnt += 1
        total += cnt
        print(f"Parsed {os.path.basename(fpath)}: {cnt:,} trajectories", flush=True)

    arrays = {
        "iau_no": np.array(iau_no, dtype=np.int16),
        "year": np.array(year_arr, dtype=np.int16),
        "beg_fov": np.array(beg_fov, dtype=np.bool_),
        "end_fov": np.array(end_fov, dtype=np.bool_),
        "num_stat": np.array(num_stat, dtype=np.int16),
    }
    for name, _, dtype in FLOAT_COLS:
        arrays[name] = np.array(bufs[name], dtype=dtype)

    np.savez(out_path, **arrays)
    print(f"TOTAL: {total:,} trajectories (skipped {bad:,}) -> {out_path}")

if __name__ == "__main__":
    files = sorted(glob.glob(os.path.join(DATA_DIR, "traj_summary_yearly_*.txt")))
    if not files:
        print("No GMN files found!", file=sys.stderr)
        sys.exit(1)
    out = os.path.join(DATA_DIR, "gmn_corpus.npz")
    parse_files(files, out)
