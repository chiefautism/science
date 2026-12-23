#!/usr/bin/env python3
"""Parse MPC NEA.txt and CometEls.txt into unified data/mpc_bodies.json."""
import json
import os

DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data")

def parse_nea(path):
    bodies = []
    with open(path, "r", encoding="latin-1") as f:
        for line in f:
            if len(line) < 103:
                continue
            try:
                M = float(line[26:35])
                peri = float(line[37:46])
                node = float(line[48:57])
                incl = float(line[59:68])
                e = float(line[70:79])
                a = float(line[92:103])
                q = a * (1.0 - e)
                name = line[166:194].strip() or line[0:7].strip()
                epoch = line[20:25].strip()
                bodies.append({
                    "name": name, "kind": "NEA", "epoch": epoch,
                    "a": a, "q": q, "e": e, "incl": incl, "peri": peri, "node": node, "M": M
                })
            except ValueError:
                continue
    return bodies

def parse_comets(path):
    bodies = []
    with open(path, "r", encoding="latin-1") as f:
        for line in f:
            if len(line) < 105:
                continue
            try:
                q = float(line[30:39])
                e = float(line[41:49])
                peri = float(line[51:59])
                node = float(line[61:69])
                incl = float(line[71:79])
                if q <= 0 or e <= 0:
                    continue
                a = q / (1.0 - e) if e < 0.9999 else None
                name = line[102:158].strip() or line[0:12].strip()
                bodies.append({
                    "name": name, "kind": "Comet", "epoch": line[81:89].strip(),
                    "a": a, "q": q, "e": e, "incl": incl, "peri": peri, "node": node, "M": None
                })
            except ValueError:
                continue
    return bodies

def main():
    neas = parse_nea(os.path.join(DATA_DIR, "NEA.txt"))
    comets = parse_comets(os.path.join(DATA_DIR, "CometEls.txt"))
    all_b = neas + comets
    out = os.path.join(DATA_DIR, "mpc_bodies.json")
    with open(out, "w") as f:
        json.dump(all_b, f)
    print(f"Parsed {len(neas):,} NEAs + {len(comets):,} Comets = {len(all_b):,} bodies -> {out}")

if __name__ == "__main__":
    main()
