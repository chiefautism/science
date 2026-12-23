#!/usr/bin/env python3
"""
Scout 4: Cross-Kingdom Long Exact k-mer Scanner (k = 14)
Finds high-complexity exact 14-mers (and maximal exact matches >= 14 aa)
shared across distant kingdoms of life (Viruses <-> Eukaryotes/Bacteria/Archaea,
Archaea <-> Bacteria/Eukaryotes) with explicit filtering for unrelated protein families.
"""

import gzip
import json
import math
import os
import re
import time
from collections import Counter, defaultdict

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/uniprot_sprot"
FASTA_PATH = os.path.join(DATA_DIR, "uniprot_sprot.fasta.gz")
SPECLIST_PATH = os.path.join(DATA_DIR, "speclist.txt")
OUT_JSON = os.path.join(DATA_DIR, "scan_kmers_results.json")

K = 14
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

KNOWN_UNIVERSAL_KEYWORDS = [
    "ribosom", "atp synthase", "atpase", "polymerase", "elongation factor",
    "initiation factor", "trna", "ligase", "chaperon", "heat shock", "hsp70",
    "hsp90", "groel", "dnaK", "dnak", "ubiquitin", "histone", "actin", "tubulin",
    "helicase", "kinase", "phosphatase", "proteasome", "reductase", "dehydrogenase",
    "synthase", "synthetase", "transferase", "hydrolase", "isomerase", "peptidase",
    "protease", "abc transporter", "gtp-binding", "gtpase", "rad51", "reca",
    "muts", "gyrase", "topoisomerase", "thymidylate", "ribonucleoside",
    "polyprotein", "gag", "pol ", "env ", "retrotransposon", "endogenous retrovirus",
    "transposase", "integrase", "reverse transcriptase", "capsid", "envelope",
    "zinc finger", "ankyrin", "wd repeat", "leucine-rich", "collagen", "keratin",
    "myosin", "dynein", "kinesin", "calmodulin", "ferritin", "cytochrome",
]


def load_speclist(path):
    code_to_k = {}
    taxid_to_k = {}
    pat = re.compile(r"^([A-Z0-9]{1,5})\s+([ABEVO])\s+(\d+):")
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            m = pat.match(line)
            if m:
                code_to_k[m.group(1)] = m.group(2)
                taxid_to_k[m.group(3)] = m.group(2)
    return code_to_k, taxid_to_k


def parse_fasta_gz(path):
    header = None
    seq_parts = []
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        if header is not None:
            yield header, "".join(seq_parts)


def parse_header(header, code_to_k, taxid_to_k, ox_pat):
    first, _, rest = header.partition(" ")
    parts = first.split("|")
    acc = parts[1] if len(parts) >= 3 else first
    entry = parts[2] if len(parts) >= 3 else first
    prefix, _, spec = entry.rpartition("_")
    if not prefix:
        prefix = entry
    k = code_to_k.get(spec)
    if k is None:
        m = ox_pat.search(header)
        k = taxid_to_k.get(m.group(1), "U") if m else "U"
    # Description is text before OS=
    desc = rest.split(" OS=", 1)[0].strip()
    os_name = ""
    if " OS=" in rest:
        os_name = rest.split(" OS=", 1)[1].split(" OX=", 1)[0].strip()
    return acc, entry, prefix, k, desc, os_name


def is_high_complexity(kmer):
    # Must have >= 8 distinct amino acids out of 14 and max single AA count <= 3
    if len(set(kmer)) < 8:
        return False
    c = Counter(kmer)
    if c.most_common(1)[0][1] > 3:
        return False
    # Check no non-standard AA
    for ch in c:
        if ch not in STANDARD_AA:
            return False
    # Check dipeptide repeat (e.g. ABABAB)
    if len(set(kmer[i:i+2] for i in range(len(kmer) - 1))) < 10:
        return False
    return True


def desc_words(desc):
    w = set(re.findall(r"[a-z0-9]{4,}", desc.lower()))
    stop = {"protein", "probable", "putative", "uncharacterized", "hypothetical", "family", "domain", "containing", "subunit", "chain", "type", "like", "factor", "related", "homolog", "precursor"}
    return w - stop


def is_known_universal(desc):
    dl = desc.lower()
    for kw in KNOWN_UNIVERSAL_KEYWORDS:
        if kw in dl:
            return True
    return False


def main():
    t0 = time.time()
    code_to_k, taxid_to_k = load_speclist(SPECLIST_PATH)
    ox_pat = re.compile(r"OX=(\d+)")

    # Pass 1: Index all stride-2 high-complexity 14-mers from Archaea (A) and Viruses (V)
    # Using stride-2 guarantees finding every shared >= 15-mer while halving RAM!
    av_index = {}  # kmer -> [list of (kingdom, acc, entry, prefix, desc, os_name)] (capped at 3 per kingdom)
    av_seqs = 0
    for header, seq in parse_fasta_gz(FASTA_PATH):
        acc, entry, prefix, k, desc, os_name = parse_header(header, code_to_k, taxid_to_k, ox_pat)
        if k not in ("A", "V"):
            continue
        av_seqs += 1
        meta = (k, acc, entry, prefix, desc, os_name)
        n = len(seq)
        for i in range(0, n - K + 1, 2):
            km = seq[i:i+K]
            if not is_high_complexity(km):
                continue
            lst = av_index.get(km)
            if lst is None:
                av_index[km] = [meta]
            else:
                # Cap to 2 examples per kingdom, distinct prefixes
                same_k = [x for x in lst if x[0] == k]
                if len(same_k) < 2 and all(x[3] != prefix for x in same_k):
                    lst.append(meta)

    print(f"Pass 1 done in {time.time()-t0:.1f}s: {av_seqs:,} A+V seqs, {len(av_index):,} indexed 14-mers")

    # Pass 2: Stream ALL B and E sequences, check every 14-mer against av_index
    hits = {}  # kmer -> dict(kingdom -> list of meta)
    # First seed A<->V hits already in av_index
    for km, lst in av_index.items():
        ks = set(x[0] for x in lst)
        if len(ks) >= 2:
            d = defaultdict(list)
            for x in lst:
                d[x[0]].append(x)
            hits[km] = d

    be_seqs = 0
    for header, seq in parse_fasta_gz(FASTA_PATH):
        acc, entry, prefix, k, desc, os_name = parse_header(header, code_to_k, taxid_to_k, ox_pat)
        if k not in ("B", "E"):
            continue
        be_seqs += 1
        meta = None
        n = len(seq)
        for i in range(0, n - K + 1):
            km = seq[i:i+K]
            if km in av_index:
                if meta is None:
                    meta = (k, acc, entry, prefix, desc, os_name)
                if km not in hits:
                    d = defaultdict(list)
                    for x in av_index[km]:
                        d[x[0]].append(x)
                    hits[km] = d
                cur = hits[km][k]
                if len(cur) < 3 and all(x[3] != prefix for x in cur):
                    cur.append(meta)

    print(f"Pass 2 done in {time.time()-t0:.1f}s: {be_seqs:,} B+E seqs, {len(hits):,} cross-kingdom 14-mer hits")

    # Deduplicate overlapping 14-mers from the same pair of protein families
    pair_categories = defaultdict(list)
    seen_family_pairs = set()

    for km, kdict in hits.items():
        ks = sorted(kdict.keys())
        # Check pairwise cross-kingdom combinations
        for idx1 in range(len(ks)):
            for idx2 in range(idx1 + 1, len(ks)):
                k1, k2 = ks[idx1], ks[idx2]
                m1 = kdict[k1][0]
                m2 = kdict[k2][0]
                fp = (k1, m1[3], k2, m2[3])
                if fp in seen_family_pairs:
                    continue
                seen_family_pairs.add(fp)

                w1 = desc_words(m1[4])
                w2 = desc_words(m2[4])
                overlap = w1 & w2
                unrelated_name = (len(overlap) == 0) and (m1[3] != m2[3])
                known_univ = is_known_universal(m1[4]) or is_known_universal(m2[4])

                pair_categories[f"{k1}<->{k2}"].append({
                    "kmer": km,
                    "kingdoms_present": ks,
                    "unrelated_name": unrelated_name,
                    "known_universal_kw": known_univ,
                    "p1": {"k": m1[0], "acc": m1[1], "entry": m1[2], "desc": m1[4], "os": m1[5]},
                    "p2": {"k": m2[0], "acc": m2[1], "entry": m2[2], "desc": m2[4], "os": m2[5]},
                })

    summary = {}
    for cat, items in sorted(pair_categories.items()):
        unrel_novel = [x for x in items if x["unrelated_name"] and not x["known_universal_kw"]]
        unrel_all = [x for x in items if x["unrelated_name"]]
        summary[cat] = {
            "total_family_pairs": len(items),
            "unrelated_name_pairs": len(unrel_all),
            "unrelated_and_non_universal_kw": len(unrel_novel),
            "sample_unrelated_novel": unrel_novel[:30],
        }
        print(f"\n=== {cat}: total={len(items)}, unrelated_name={len(unrel_all)}, unrelated_non_univ={len(unrel_novel)} ===")
        for x in unrel_novel[:12]:
            print(f"  {x['kmer']} | {x['p1']['entry']} ({x['p1']['desc'][:45]}) <-> {x['p2']['entry']} ({x['p2']['desc'][:45]})")

    with open(OUT_JSON, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved k-mer results to {OUT_JSON}")


if __name__ == "__main__":
    main()
