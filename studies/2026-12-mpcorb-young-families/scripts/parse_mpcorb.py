#!/usr/bin/env python3
"""Fast parser for MPCORB.DAT.gz into compressed numpy/parquet arrays."""
import gzip
import os
import time
import numpy as np

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
IN_PATH = os.path.join(DATA_DIR, "MPCORB.DAT.gz")
OUT_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")

def parse_mpcorb():
    t0 = time.time()
    # Pre-allocate lists (fast in CPython for ~1.5M records)
    desig = []
    readable = []
    epoch = []
    section_arr = []
    H_list = []
    M_list = []
    peri_list = []
    node_list = []
    incl_list = []
    e_list = []
    n_list = []
    a_list = []
    nobs_list = []
    nopp_list = []
    rms_list = []
    flags_list = []
    u_list = []

    in_data = False
    section = 0  # 0=numbered, 1=unnumbered multi-opp, 2=1-opp
    prev_blank = False

    with gzip.open(IN_PATH, "rt", encoding="ascii", errors="replace") as f:
        for line in f:
            if not in_data:
                if line.startswith("----------"):
                    in_data = True
                continue
            if len(line) < 103:
                if not line.strip():
                    if not prev_blank:
                        section += 1
                        prev_blank = True
                continue
            prev_blank = False

            try:
                a_val = float(line[92:103])
                e_val = float(line[70:79])
                i_val = float(line[59:68])
                node_val = float(line[48:57])
                peri_val = float(line[37:46])
                M_val = float(line[26:35])
                n_val = float(line[80:91])
            except ValueError:
                continue

            h_str = line[8:13].strip()
            h_val = float(h_str) if h_str else np.nan

            nobs_str = line[117:122].strip()
            nobs_val = int(nobs_str) if nobs_str.isdigit() else -1

            nopp_str = line[123:126].strip()
            nopp_val = int(nopp_str) if nopp_str.isdigit() else -1

            rms_str = line[137:141].strip()
            try:
                rms_val = float(rms_str) if rms_str else np.nan
            except ValueError:
                rms_val = np.nan

            flag_str = line[161:165].strip()
            try:
                flag_val = int(flag_str, 16) if flag_str else 0
            except ValueError:
                flag_val = 0

            u_str = line[105:106].strip()
            u_val = int(u_str) if u_str.isdigit() else -1

            desig.append(line[0:7].strip())
            readable.append(line[166:194].strip() if len(line) > 166 else "")
            epoch.append(line[20:25].strip())
            section_arr.append(section)
            H_list.append(h_val)
            M_list.append(M_val)
            peri_list.append(peri_val)
            node_list.append(node_val)
            incl_list.append(i_val)
            e_list.append(e_val)
            n_list.append(n_val)
            a_list.append(a_val)
            nobs_list.append(nobs_val)
            nopp_list.append(nopp_val)
            rms_list.append(rms_val)
            flags_list.append(flag_val)
            u_list.append(u_val)

    N = len(a_list)
    print(f"Parsed {N:,} minor planets in {time.time() - t0:.2f}s")

    sec = np.array(section_arr, dtype=np.int8)
    a = np.array(a_list, dtype=np.float64)
    e = np.array(e_list, dtype=np.float64)
    incl = np.array(incl_list, dtype=np.float64)
    node = np.array(node_list, dtype=np.float64)
    peri = np.array(peri_list, dtype=np.float64)
    M = np.array(M_list, dtype=np.float64)
    n = np.array(n_list, dtype=np.float64)
    H = np.array(H_list, dtype=np.float32)
    nobs = np.array(nobs_list, dtype=np.int32)
    nopp = np.array(nopp_list, dtype=np.int16)
    rms = np.array(rms_list, dtype=np.float32)
    flags = np.array(flags_list, dtype=np.int32)
    u = np.array(u_list, dtype=np.int8)
    desig_arr = np.array(desig, dtype="U12")
    readable_arr = np.array(readable, dtype="U28")
    epoch_arr = np.array(epoch, dtype="U6")

    np.savez(
        OUT_PATH,
        desig=desig_arr,
        readable=readable_arr,
        epoch=epoch_arr,
        section=sec,
        H=H,
        M=M,
        peri=peri,
        node=node,
        incl=incl,
        e=e,
        n=n,
        a=a,
        nobs=nobs,
        nopp=nopp,
        rms=rms,
        flags=flags,
        u=u,
    )
    print(f"Saved {OUT_PATH} ({os.path.getsize(OUT_PATH)/1e6:.1f} MB) in {time.time() - t0:.2f}s total")

    # Summary stats
    for s_id, label in [(0, "Numbered"), (1, "Unnumbered multi-opp"), (2, "1-opp unperturbed")]:
        print(f"  Section {s_id} ({label}): {np.sum(sec == s_id):,}")

    # Top epochs
    vals, cnts = np.unique(epoch_arr, return_counts=True)
    order = np.argsort(-cnts)[:10]
    print("  Top epochs:")
    for v, c in zip(vals[order], cnts[order]):
        print(f"    {v}: {c:,}")

    # Orbit types (low 6 bits of flags)
    otype = flags & 0x3F
    oval, ocnt = np.unique(otype, return_counts=True)
    print("  Orbit types (flags & 0x3F):")
    for v, c in zip(oval, ocnt):
        print(f"    type {v}: {c:,}")

    print(f"  H valid: {np.sum(~np.isnan(H)):,}, H < 15: {np.sum(H < 15):,}, H < 16: {np.sum(H < 16):,}, H < 17: {np.sum(H < 17):,}")
    print(f"  a range: [{np.nanmin(a):.4f}, {np.nanmax(a):.4f}] AU, median={np.nanmedian(a):.4f}")

if __name__ == "__main__":
    parse_mpcorb()
