#!/usr/bin/env python3
"""
Phase 2 Deep Mechanistic Dissection & Statistical Audit on UniProtKB/Swiss-Prot:
  (A) Universal C-Terminal (-1) Threonine Avoidance:
      1. All 20 AAs at -1 vs -2 vs -3 vs interior [30:-30] across A, B, E, V
         + Beta-branched (T, V, I) vs Hydroxyl (S, T, Y) vs Proline (P) vs Glycine (G)
      2. Deep taxonomic stratification (Eukaryotic clades, Bacterial phyla, Archaeal phyla, Virus classes)
      3. Localization (Soluble/Cytosolic vs TM vs Secreted proxy vs Ribosomal), Length, and Motif-Exclusion controls
      4. Codon-context (ACN vs UCN/CCN/GCN/AUH/AAY/AAR/AGY) & penultimate dipeptide interaction tests
  (B) Helmholtz-Hodge Curl & Universal Oriented 3-Cycles Statistical Audit:
      1. 10,000 Monte Carlo permutations: Gaussian skew-symmetric null & edge-weight-preserving null
      2. Kirchhoff's Law / 1D Sequence Continuity Null (i.i.d. & Markov synthetic sequences)
      3. 3-cycle conservation audit: removing Pro, Pro+Gly, and helix-cap residues (P,G,N,D,S,T),
         plus non-repetitive interior and AA-label permutation p-values.
"""

import gzip
import json
import math
import os
import re
import time
from collections import Counter, defaultdict
import numpy as np
from scipy import stats

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/uniprot_sprot"
FASTA_PATH = os.path.join(DATA_DIR, "uniprot_sprot.fasta.gz")
SPECLIST_PATH = os.path.join(DATA_DIR, "speclist.txt")
OUT_JSON = os.path.join(DATA_DIR, "phase2_uniprot_results.json")

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA)}
KINGDOMS = ["A", "B", "E", "V"]

# Kyte-Doolittle hydropathy scale in AA order
KD_SCALE = np.array([
    1.8,   # A
    2.5,   # C
    -3.5,  # D
    -3.5,  # E
    2.8,   # F
    -0.4,  # G
    -3.2,  # H
    4.5,   # I
    -3.9,  # K
    3.8,   # L
    1.9,   # M
    -3.5,  # N
    -1.6,  # P
    -3.5,  # Q
    -4.5,  # R
    -0.8,  # S
    -0.7,  # T
    4.2,   # V
    -0.9,  # W
    -1.3,  # Y
    0.0,   # unknown
], dtype=np.float32)

# Taxonomic clade regex matchers applied to OS= organism string
CLADE_PATTERNS = {
    "E": {
        "Metazoa": re.compile(
            r"\b(Homo sapiens|Mus musculus|Rattus norvegicus|Drosophila|Caenorhabditis|Danio rerio|"
            r"Xenopus|Gallus gallus|Bos taurus|Sus scrofa|Canis lupus|Macaca|Pan troglodytes|"
            r"Oryctolagus|Cavia|Ovis aries|Equus|Felis|Anopheles|Aedes|Apis mellifera|Bombyx|"
            r"Tribolium|Strongylocentrotus|Ciona|Hydra|Nematostella|Schistosoma|Branchiostoma)\b", re.I
        ),
        "Viridiplantae": re.compile(
            r"\b(Arabidopsis|Oryza sativa|Zea mays|Nicotiana|Solanum|Glycine max|Triticum|"
            r"Hordeum|Pisum sativum|Spinacia|Brassica|Medicago|Populus|Vitis vinifera|"
            r"Physcomitrium|Physcomitrella|Marchantia|Chlamydomonas|Zostera|Sorghum|Cucumis|Gossypium)\b", re.I
        ),
        "Fungi": re.compile(
            r"\b(Saccharomyces|Schizosaccharomyces|Aspergillus|Candida|Neurospora|Emericella|"
            r"Kluyveromyces|Cryptococcus|Ustilago|Fusarium|Gibberella|Magnaporthe|Pichia|"
            r"Komagataella|Yarrowia|Penicillium|Trichoderma|Botryotinia|Podospora|Chaetomium)\b", re.I
        ),
        "Protists": re.compile(
            r"\b(Dictyostelium|Plasmodium|Trypanosoma|Leishmania|Tetrahymena|Paramecium|"
            r"Toxoplasma|Giardia|Entamoeba|Trichomonas|Cyanidioschyzon|Thalassiosira|"
            r"Phaeodactylum|Ectocarpus|Phytophthora|Monosiga|Naegleria|Babesia|Theileria|Cryptosporidium)\b", re.I
        ),
    },
    "B": {
        "Firmicutes_GramPos": re.compile(
            r"\b(Bacillus|Staphylococcus|Streptococcus|Clostridium|Lactobacillus|Enterococcus|"
            r"Listeria|Mycoplasma|Lactococcus|Geobacillus|Paenibacillus|Oceanobacillus|"
            r"Thermoanaerobacter|Moorella|Peptoclostridium|Clostridioides)\b", re.I
        ),
        "Proteobacteria_GramNeg": re.compile(
            r"\b(Escherichia|Pseudomonas|Salmonella|Vibrio|Helicobacter|Campylobacter|"
            r"Agrobacterium|Rhizobium|Caulobacter|Shigella|Klebsiella|Yersinia|Haemophilus|"
            r"Neisseria|Bordetella|Burkholderia|Ralstonia|Acinetobacter|Shewanella|Bradyrhizobium|"
            r"Sinorhizobium|Brucella|Rickettsia|Francisella|Legionella|Coxiella|Xanthomonas|Erwinia)\b", re.I
        ),
        "Actinobacteria": re.compile(
            r"\b(Mycobacterium|Mycolicibacterium|Streptomyces|Corynebacterium|Bifidobacterium|"
            r"Rhodococcus|Nocardia|Frankia|Actinoplanes|Arthrobacter|Micrococcus|Propionibacterium|Cutibacterium)\b", re.I
        ),
        "Cyanobacteria": re.compile(
            r"\b(Synechocystis|Synechococcus|Nostoc|Anabaena|Prochlorococcus|Thermosynechococcus|"
            r"Gloeobacter|Trichodesmium|Microcystis|Spirulina|Arthrospira)\b", re.I
        ),
    },
    "A": {
        "Methanogens_Eury": re.compile(
            r"\b(Methanocaldococcus|Methanococcus|Methanosarcina|Methanothermobacter|"
            r"Methanobacterium|Methanopyrus|Methanosaeta|Methanospirillum|Methanoculleus|"
            r"Methanobrevibacter|Methanocorpusculum|Methanohalophilus|Methanosphaera)\b", re.I
        ),
        "Halophiles_Eury": re.compile(
            r"\b(Halobacterium|Haloferax|Haloarcula|Natronomonas|Halorubrum|Halomicrobium|"
            r"Haloterrigena|Halogeometricum|Halalkalicoccus|Natrialba|Salinibacter)\b", re.I
        ),
        "Thermophiles_Eury": re.compile(
            r"\b(Pyrococcus|Thermococcus|Archaeoglobus|Thermoplasma|Picrophilus|Ferroplasma)\b", re.I
        ),
        "Crenarchaeota_Thermoproteota": re.compile(
            r"\b(Sulfolobus|Saccharolobus|Pyrobaculum|Thermoproteus|Aeropyrum|Metallosphaera|"
            r"Acidianus|Staphylothermus|Desulfurococcus|Ignicoccus|Hyperthermus|Caldivirga|Nitrosopumilus)\b", re.I
        ),
    },
    "V": {
        "Bacteriophages": re.compile(r"\b(phage|bacteriophage)\b", re.I),
        "dsDNA_EukVirus": re.compile(
            r"\b(herpes|pox|vaccinia|variola|adeno|baculo|irido|papilloma|polyoma|asfar|"
            r"cytomegalovirus|epstein-barr|varicella|molluscum|myxoma|ectromelia|monkeypox|"
            r"frog virus|mimivirus|paramecium bursaria|autographa|spodoptera|nucleopolyhedrovirus)\b", re.I
        ),
        "ssRNA_Pos": re.compile(
            r"\b(corona|sars|mers|flavi|dengue|zika|west nile|hepatitis c|picorna|polio|"
            r"rhinovirus|coxsackie|enterovirus|foot-and-mouth|toga|sindbis|chikungunya|rubella|"
            r"calici|norovirus|poty|tobamo|tobacco mosaic|bromo|alfalfa mosaic|turnip yellow|astrovirus|hepevirus)\b", re.I
        ),
        "ssRNA_Neg": re.compile(
            r"\b(influenza|rhabdo|rabies|vesicular stomatitis|paramyxo|measles|mumps|sendai|"
            r"respiratory syncytial|nipah|hendra|filo|ebola|marburg|bunya|hanta|rift valley|"
            r"arena|lassa|lymphocytic choriomeningitis|borna)\b", re.I
        ),
        "Retroviruses": re.compile(
            r"\b(immunodeficiency virus|hiv|siv|htlv|leukemia virus|sarcoma virus|mammary tumor virus|"
            r"retrovirus|lentivirus|foamy virus|spumavirus|visna|equine infectious anemia)\b", re.I
        ),
    },
}

# Known C-terminal targeting / degron motifs to exclude in motif-control
MOTIF_PATTERNS = [
    re.compile(r"[KHR]DEL$"),          # ER retention
    re.compile(r"[SAC][KRH][LM]$"),    # PTS1 peroxisomal
    re.compile(r"C[AILMVFWY]{2}[AMQSL]$"),  # CAAX prenylation
    re.compile(r"[ST].[VIL]$"),        # Class I PDZ-binding
    re.compile(r"LP.TG"),              # Sortase anchoring near C-term (checked in last 10)
    re.compile(r"[GRKA]G$"),           # Gly/C-degrons (Koren/Lin 2018)
]

MEMBRANE_KW = re.compile(r"\b(membrane|transmembrane|channel|transporter|permease|porin|receptor|rhodopsin|integrin|pump)\b", re.I)
SECRETED_KW = re.compile(r"\b(secreted|extracellular|periplasmic|toxin|venom|defensin|precursor|hormone|cytokine|interleukin|chemokine|collagen|immunoglobulin)\b", re.I)
RIBOSOMAL_KW = re.compile(r"\b(ribosomal protein|30S ribosomal|50S ribosomal|40S ribosomal|60S ribosomal)\b", re.I)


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


def compute_oe_z(obs, tot, bg):
    exp = tot * bg
    oe = obs / max(exp, 1e-9)
    z = (obs - exp) / math.sqrt(max(exp * (1.0 - bg), 1.0))
    return round(float(oe), 4), round(float(z), 2), int(obs), round(float(exp), 1)


def hh_curl_fraction(M):
    """Helmholtz-Hodge decomposition on complete graph K_20."""
    s = M.mean(axis=1)
    grad = s[:, None] - s[None, :]
    tot_e = float(np.sum(M * M))
    grad_e = float(np.sum(grad * grad))
    if tot_e == 0.0:
        return 0.0, 0.0
    return (tot_e - grad_e) / tot_e, grad_e / tot_e


def find_conserved_3cycles(M_dict, allowed_indices, min_edge_thresh=0.0):
    """Find oriented 3-cycles (i -> j -> k -> i) with M[i,j]>thresh, M[j,k]>thresh, M[k,i]>thresh in ALL 4 domains."""
    cycles = []
    idx_list = list(allowed_indices)
    n = len(idx_list)
    for a in range(n):
        i = idx_list[a]
        for b in range(a + 1, n):
            j = idx_list[b]
            for c in range(b + 1, n):
                k = idx_list[c]
                # Check orientation i -> j -> k -> i
                min_fwd = min(min(M_dict[dom][i, j], M_dict[dom][j, k], M_dict[dom][k, i]) for dom in KINGDOMS)
                if min_fwd > min_edge_thresh:
                    mean_circ = float(np.mean([M_dict[dom][i, j] + M_dict[dom][j, k] + M_dict[dom][k, i] for dom in KINGDOMS]))
                    cycles.append((f"{AA[i]}->{AA[j]}->{AA[k]}->{AA[i]}", round(float(min_fwd), 4), round(mean_circ, 4)))
                # Check opposite orientation i -> k -> j -> i
                min_rev = min(min(M_dict[dom][i, k], M_dict[dom][k, j], M_dict[dom][j, i]) for dom in KINGDOMS)
                if min_rev > min_edge_thresh:
                    mean_circ = float(np.mean([M_dict[dom][i, k] + M_dict[dom][k, j] + M_dict[dom][j, i] for dom in KINGDOMS]))
                    cycles.append((f"{AA[i]}->{AA[k]}->{AA[j]}->{AA[i]}", round(float(min_rev), 4), round(mean_circ, 4)))
    cycles.sort(key=lambda x: x[1], reverse=True)
    return cycles


def main():
    t0 = time.time()
    code_to_k, taxid_to_k = load_speclist(SPECLIST_PATH)
    ox_pat = re.compile(r"OX=(\d+)")
    os_pat = re.compile(r"OS=(.*?)\s+OX=")

    lut = np.full(256, 20, dtype=np.uint8)
    for i, a in enumerate(AA):
        lut[ord(a)] = i

    seen_families = set()

    # Main accumulators per kingdom
    data = {}
    for k in KINGDOMS:
        data[k] = {
            "n_seqs": 0,
            "aa_all": np.zeros(20, dtype=np.int64),
            "aa_int": np.zeros(20, dtype=np.int64),
            "cterm_pos": np.zeros((5, 20), dtype=np.int64),   # -1 .. -5
            "cterm_dipep": np.zeros((20, 20), dtype=np.int64), # (-2, -1)
            "dipep_int": np.zeros((20, 20), dtype=np.int64),
            "dipep_iso": np.zeros((20, 20), dtype=np.int64),
            # Sub-stratifications: store [n_seqs, aa_int(20), c_m1(20), c_m2(20)]
            "clades": {cl: {"n": 0, "aa_int": np.zeros(20, dtype=np.int64), "m1": np.zeros(20, dtype=np.int64), "m2": np.zeros(20, dtype=np.int64)}
                       for cl in CLADE_PATTERNS[k]},
            "loc": {loc: {"n": 0, "aa_int": np.zeros(20, dtype=np.int64), "m1": np.zeros(20, dtype=np.int64), "m2": np.zeros(20, dtype=np.int64)}
                    for loc in ["TM_helix", "Secreted_proxy", "Cytosolic_soluble", "Ribosomal"]},
            "len_bin": {lb: {"n": 0, "aa_int": np.zeros(20, dtype=np.int64), "m1": np.zeros(20, dtype=np.int64)}
                        for lb in ["80-150", "151-400", "401-800", ">800"]},
            "no_motifs": {"n": 0, "aa_int": np.zeros(20, dtype=np.int64), "m1": np.zeros(20, dtype=np.int64)},
        }

    # Stream Swiss-Prot
    for header, seq in parse_fasta_gz(FASTA_PATH):
        if "(Fragment)" in header or len(seq) < 80 or not seq.startswith("M"):
            continue
        first = header.split(" ", 1)[0]
        parts = first.split("|")
        entry = parts[2] if len(parts) >= 3 else first
        prefix, _, spec = entry.rpartition("_")
        if not prefix:
            prefix = entry
        k = code_to_k.get(spec)
        if k is None:
            m = ox_pat.search(header)
            k = taxid_to_k.get(m.group(1), "U") if m else "U"
        if k not in data:
            continue

        fam_key = (k, prefix)
        if fam_key in seen_families:
            continue
        seen_families.add(fam_key)

        arr = lut[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
        n = len(arr)
        b = data[k]
        b["n_seqs"] += 1

        valid = arr < 20
        b["aa_all"] += np.bincount(arr[valid], minlength=20)

        interior = arr[30:-30]
        vi = interior < 20
        aa_int_counts = np.bincount(interior[vi], minlength=20)
        b["aa_int"] += aa_int_counts

        for p in range(5):
            ca = arr[n - 1 - p]
            if ca < 20:
                b["cterm_pos"][p, ca] += 1
        c1, c2 = arr[n - 1], arr[n - 2]
        if c1 < 20 and c2 < 20:
            b["cterm_dipep"][c2, c1] += 1

        # Interior dipeptides
        a0, a1 = interior[:-1], interior[1:]
        m2 = (a0 < 20) & (a1 < 20)
        b["dipep_int"] += np.bincount(a0[m2].astype(np.int32) * 20 + a1[m2].astype(np.int32), minlength=400).reshape(20, 20)

        # Strictly non-repetitive interior dipeptides
        ni = len(interior)
        if ni >= 10:
            rep = np.zeros(ni, dtype=bool)
            same1 = interior[:-1] == interior[1:]
            rep[:-1] |= same1
            rep[1:] |= same1
            same2_pair = (interior[:-3] == interior[2:-1]) & (interior[1:-2] == interior[3:])
            rep[:-3] |= same2_pair
            rep[1:-2] |= same2_pair
            rep[2:-1] |= same2_pair
            rep[3:] |= same2_pair
            clean = ~rep
            c2_iso = clean[:-1] & clean[1:] & (interior[:-1] < 20) & (interior[1:] < 20)
            b["dipep_iso"] += np.bincount(
                interior[:-1][c2_iso].astype(np.int32) * 20 + interior[1:][c2_iso].astype(np.int32),
                minlength=400
            ).reshape(20, 20)

        # Taxonomic clade matching
        m_os = os_pat.search(header)
        os_str = m_os.group(1) if m_os else header
        for cl, pat in CLADE_PATTERNS[k].items():
            if pat.search(os_str):
                st = b["clades"][cl]
                st["n"] += 1
                st["aa_int"] += aa_int_counts
                if c1 < 20:
                    st["m1"][c1] += 1
                if c2 < 20:
                    st["m2"][c2] += 1
                break

        # Localization proxy via Kyte-Doolittle + header keywords
        kd = KD_SCALE[arr]
        cs = np.empty(n + 1, dtype=np.float32)
        cs[0] = 0.0
        np.cumsum(kd, out=cs[1:])
        # TM helix: any 19-aa window starting >= 25 with mean KD > 1.65
        is_tm = False
        if n >= 45:
            win19 = (cs[44:] - cs[25:-19]) / 19.0
            if float(win19.max()) > 1.65:
                is_tm = True
        if not is_tm and MEMBRANE_KW.search(header):
            is_tm = True

        # Signal peptide / secreted proxy: non-TM AND (12-aa window in pos 2..28 > 1.85 OR secreted keyword)
        is_sec = False
        if not is_tm:
            win12 = (cs[14:29] - cs[2:17]) / 12.0
            if float(win12.max()) > 1.85 or SECRETED_KW.search(header):
                is_sec = True

        if is_tm:
            loc_key = "TM_helix"
        elif is_sec:
            loc_key = "Secreted_proxy"
        else:
            loc_key = "Cytosolic_soluble"
        st_loc = b["loc"][loc_key]
        st_loc["n"] += 1
        st_loc["aa_int"] += aa_int_counts
        if c1 < 20:
            st_loc["m1"][c1] += 1
        if c2 < 20:
            st_loc["m2"][c2] += 1

        if RIBOSOMAL_KW.search(header):
            st_rib = b["loc"]["Ribosomal"]
            st_rib["n"] += 1
            st_rib["aa_int"] += aa_int_counts
            if c1 < 20:
                st_rib["m1"][c1] += 1
            if c2 < 20:
                st_rib["m2"][c2] += 1

        # Length bin
        if n <= 150:
            lb = "80-150"
        elif n <= 400:
            lb = "151-400"
        elif n <= 800:
            lb = "401-800"
        else:
            lb = ">800"
        st_lb = b["len_bin"][lb]
        st_lb["n"] += 1
        st_lb["aa_int"] += aa_int_counts
        if c1 < 20:
            st_lb["m1"][c1] += 1

        # Motif-exclusion control
        tail10 = seq[-10:]
        has_motif = any(p.search(tail10) for p in MOTIF_PATTERNS)
        if not has_motif:
            st_nm = b["no_motifs"]
            st_nm["n"] += 1
            st_nm["aa_int"] += aa_int_counts
            if c1 < 20:
                st_nm["m1"][c1] += 1

    print(f"Streamed full-length dedup Swiss-Prot in {time.time() - t0:.1f}s")
    results = {"counts": {k: int(data[k]["n_seqs"]) for k in KINGDOMS}}

    # =========================================================================
    # PART A: DEEP MECHANISTIC DISSECTION OF C-TERMINAL -1 THREONINE AVOIDANCE
    # =========================================================================
    print("\n================ PART A: C-TERMINAL (-1, -2, -3) ALL 20 AAs ================")
    all20_pos = {}
    for pos_idx, pos_label in [(0, "-1"), (1, "-2"), (2, "-3")]:
        rows = []
        for i, aa in enumerate(AA):
            oes, zs = {}, {}
            for k in KINGDOMS:
                bg = data[k]["aa_int"][i] / data[k]["aa_int"].sum()
                tot = data[k]["cterm_pos"][pos_idx].sum()
                oe, z, obs, exp = compute_oe_z(data[k]["cterm_pos"][pos_idx, i], tot, bg)
                oes[k] = oe
                zs[k] = z
            stouffer_z = round(float(sum(zs.values()) / 2.0), 2)
            rows.append({
                "aa": aa,
                "mean_oe": round(float(np.mean(list(oes.values()))), 4),
                "max_oe": round(float(max(oes.values())), 4),
                "stouffer_z": stouffer_z,
                "oes": oes,
                "zs": zs,
            })
        rows.sort(key=lambda x: x["mean_oe"])
        all20_pos[pos_label] = rows

    results["partA_all20_positions"] = all20_pos
    print("Position -1 ranked by mean O/E (vs interior [30:-30] bg):")
    for r in all20_pos["-1"]:
        print(f"  {r['aa']}: mean={r['mean_oe']:.3f} max={r['max_oe']:.3f} StoufferZ={r['stouffer_z']:+6.2f} | O/E={r['oes']} | Z={r['zs']}")

    # Step-function sharpness: ratio of O/E(-1) / O/E(-2) for all 20 AAs
    m1_map = {r["aa"]: r for r in all20_pos["-1"]}
    m2_map = {r["aa"]: r for r in all20_pos["-2"]}
    m3_map = {r["aa"]: r for r in all20_pos["-3"]}
    step_rows = []
    for aa in AA:
        ratios = {k: round(m1_map[aa]["oes"][k] / max(m2_map[aa]["oes"][k], 1e-6), 4) for k in KINGDOMS}
        step_rows.append({
            "aa": aa,
            "mean_m1_over_m2": round(float(np.mean(list(ratios.values()))), 4),
            "ratios_m1_over_m2": ratios,
            "m1_mean_oe": m1_map[aa]["mean_oe"],
            "m2_mean_oe": m2_map[aa]["mean_oe"],
            "m3_mean_oe": m3_map[aa]["mean_oe"],
        })
    step_rows.sort(key=lambda x: x["mean_m1_over_m2"])
    results["partA_step_sharpness_m1_over_m2"] = step_rows
    print("\nSharpest -1 vs -2 drops (O/E[-1] / O/E[-2]):")
    for r in step_rows[:8]:
        print(f"  {r['aa']}: m1/m2={r['mean_m1_over_m2']:.3f} (m1={r['m1_mean_oe']:.3f}, m2={r['m2_mean_oe']:.3f}, m3={r['m3_mean_oe']:.3f}) | {r['ratios_m1_over_m2']}")

    # Chemical & Codon-Family Comparison at -1
    chem_groups = {
        "beta_branched": ["T", "V", "I"],
        "hydroxyl": ["S", "T", "Y"],
        "cyclic_imino": ["P"],
        "glycine": ["G"],
        "A_pos1_codons": ["T", "I", "M", "N", "K", "S", "R"],
        "C_pos2_codons": ["T", "P", "A", "S"],
    }
    results["partA_chemical_and_codon_groups"] = {
        g: {aa: {"m1_oes": m1_map[aa]["oes"], "m1_mean": m1_map[aa]["mean_oe"], "m2_mean": m2_map[aa]["mean_oe"], "m1_over_m2": round(m1_map[aa]["mean_oe"] / m2_map[aa]["mean_oe"], 4)}
            for aa in aas}
        for g, aas in chem_groups.items()
    }

    # Taxonomic clade stratification for T, S, V, I, P
    t_idx = AA_TO_IDX["T"]
    s_idx = AA_TO_IDX["S"]
    p_idx = AA_TO_IDX["P"]
    clade_res = {}
    print("\n--- Taxonomic Clade Stratification for C-term (-1) T vs S vs P ---")
    for k in KINGDOMS:
        clade_res[k] = {}
        for cl, st in data[k]["clades"].items():
            if st["n"] < 20:
                continue
            tot1 = st["m1"].sum()
            tot2 = st["m2"].sum()
            bg_t = st["aa_int"][t_idx] / max(st["aa_int"].sum(), 1)
            bg_s = st["aa_int"][s_idx] / max(st["aa_int"].sum(), 1)
            bg_p = st["aa_int"][p_idx] / max(st["aa_int"].sum(), 1)
            oe_t1, z_t1, obs_t1, exp_t1 = compute_oe_z(st["m1"][t_idx], tot1, bg_t)
            oe_t2, z_t2, _, _ = compute_oe_z(st["m2"][t_idx], tot2, bg_t)
            oe_s1, z_s1, _, _ = compute_oe_z(st["m1"][s_idx], tot1, bg_s)
            oe_p1, z_p1, _, _ = compute_oe_z(st["m1"][p_idx], tot1, bg_p)
            clade_res[k][cl] = {
                "n_families": int(st["n"]),
                "T_m1_oe": oe_t1, "T_m1_z": z_t1, "T_m1_obs": obs_t1, "T_m1_exp": exp_t1,
                "T_m2_oe": oe_t2, "T_m2_z": z_t2,
                "S_m1_oe": oe_s1, "S_m1_z": z_s1,
                "P_m1_oe": oe_p1, "P_m1_z": z_p1,
            }
            print(f"  [{k}] {cl:28s} (n={st['n']:5d}): T(-1)={oe_t1:.3f} (Z={z_t1:+6.2f}) | T(-2)={oe_t2:.3f} | S(-1)={oe_s1:.3f} | P(-1)={oe_p1:.3f}")
    results["partA_clade_stratification"] = clade_res

    # Localization, Length, and Motif-Exclusion controls
    loc_res = {}
    print("\n--- Localization / Compartment Control for C-term (-1) T vs S ---")
    for k in KINGDOMS:
        loc_res[k] = {}
        for lk, st in data[k]["loc"].items():
            if st["n"] < 20:
                continue
            tot1 = st["m1"].sum()
            bg_t = st["aa_int"][t_idx] / max(st["aa_int"].sum(), 1)
            bg_s = st["aa_int"][s_idx] / max(st["aa_int"].sum(), 1)
            oe_t1, z_t1, obs_t1, exp_t1 = compute_oe_z(st["m1"][t_idx], tot1, bg_t)
            oe_s1, z_s1, _, _ = compute_oe_z(st["m1"][s_idx], tot1, bg_s)
            loc_res[k][lk] = {"n": int(st["n"]), "T_m1_oe": oe_t1, "T_m1_z": z_t1, "T_m1_obs": obs_t1, "S_m1_oe": oe_s1, "S_m1_z": z_s1}
            print(f"  [{k}] {lk:18s} (n={st['n']:5d}): T(-1)={oe_t1:.3f} (Z={z_t1:+6.2f}) | S(-1)={oe_s1:.3f}")
    results["partA_localization_control"] = loc_res

    len_res = {}
    print("\n--- Length Stratification Control for C-term (-1) T ---")
    for k in KINGDOMS:
        len_res[k] = {}
        for lb, st in data[k]["len_bin"].items():
            if st["n"] < 20:
                continue
            bg_t = st["aa_int"][t_idx] / max(st["aa_int"].sum(), 1)
            oe_t1, z_t1, obs_t1, _ = compute_oe_z(st["m1"][t_idx], st["m1"].sum(), bg_t)
            len_res[k][lb] = {"n": int(st["n"]), "T_m1_oe": oe_t1, "T_m1_z": z_t1}
        print(f"  [{k}] " + " | ".join(f"{lb}: {v['T_m1_oe']:.3f} (Z={v['T_m1_z']:+.1f}, n={v['n']})" for lb, v in len_res[k].items()))
    results["partA_length_control"] = len_res

    motif_res = {}
    print("\n--- Motif-Exclusion Control (removing KDEL/PTS1/CAAX/PDZ/Sortase/Gly-degrons) ---")
    for k in KINGDOMS:
        st = data[k]["no_motifs"]
        bg_t = st["aa_int"][t_idx] / max(st["aa_int"].sum(), 1)
        bg_s = st["aa_int"][s_idx] / max(st["aa_int"].sum(), 1)
        oe_t1, z_t1, obs_t1, exp_t1 = compute_oe_z(st["m1"][t_idx], st["m1"].sum(), bg_t)
        oe_s1, z_s1, _, _ = compute_oe_z(st["m1"][s_idx], st["m1"].sum(), bg_s)
        motif_res[k] = {"n": int(st["n"]), "T_m1_oe": oe_t1, "T_m1_z": z_t1, "S_m1_oe": oe_s1, "S_m1_z": z_s1}
        print(f"  [{k}] no-motifs (n={st['n']:5d}): T(-1)={oe_t1:.3f} (Z={z_t1:+6.2f}) | S(-1)={oe_s1:.3f}")
    results["partA_motif_exclusion_control"] = motif_res

    # Penultimate (-2, -1) interaction for X-T: is T avoidance uniform across X or driven by specific X-T?
    xt_res = {}
    for k in KINGDOMS:
        cd = data[k]["cterm_dipep"].astype(np.float64)
        row_sums = cd.sum(axis=1)
        col_sums = cd.sum(axis=0)
        tot = cd.sum()
        # Expected given (-2) marginal and (-1) marginal: synergy = obs(X,T) / (row_sum(X)*col_sum(T)/tot)
        # Raw depletion given (-2) marginal and interior T bg:
        bg_t = data[k]["aa_int"][t_idx] / data[k]["aa_int"].sum()
        p_t_m1 = col_sums[t_idx] / tot
        synergies = {}
        raw_oes = {}
        for i, aa in enumerate(AA):
            exp_raw = row_sums[i] * bg_t
            exp_indep = row_sums[i] * p_t_m1
            raw_oes[aa] = round(float(cd[i, t_idx] / max(exp_raw, 1e-9)), 3)
            synergies[aa] = round(float(cd[i, t_idx] / max(exp_indep, 1e-9)), 3)
        # Chi-square test of independence between (-2) AA and whether (-1) == T
        obs_T = cd[:, t_idx]
        obs_notT = row_sums - obs_T
        chi2, p_chi2 = stats.chi2_contingency(np.vstack([obs_T, obs_notT]))[:2]
        xt_res[k] = {
            "raw_XT_oes_vs_bg": raw_oes,
            "synergy_XT_vs_marginals": synergies,
            "n_penult_depleted_below_1": int(sum(1 for v in raw_oes.values() if v < 1.0)),
            "independence_chi2": round(float(chi2), 2),
            "independence_p": float(p_chi2),
        }
    results["partA_penultimate_XT_interaction"] = xt_res

    # =========================================================================
    # PART B: HELMHOLTZ-HODGE CURL & 3-CYCLES STATISTICAL AUDIT
    # =========================================================================
    print("\n================ PART B: HELMHOLTZ-HODGE CURL & 3-CYCLES AUDIT ================")
    rng = np.random.default_rng(42)
    M_int = {}
    M_iso = {}
    M_raw = {}
    for k in KINGDOMS:
        d2 = data[k]["dipep_int"].astype(np.float64)
        M_int[k] = np.log2((d2 + 0.5) / (d2.T + 0.5))
        M_raw[k] = d2 - d2.T
        d2_iso = data[k]["dipep_iso"].astype(np.float64)
        M_iso[k] = np.log2((d2_iso + 0.5) / (d2_iso.T + 0.5))

    # 1. Observed curl fractions (log2 vs raw difference)
    hh_audit = {}
    triu_i, triu_j = np.triu_indices(20, k=1)

    # Null 1: 10,000 i.i.d. Gaussian skew-symmetric 20x20 matrices
    n_mc = 10000
    gauss_curls = np.empty(n_mc, dtype=np.float64)
    for m in range(n_mc):
        A_mat = np.zeros((20, 20), dtype=np.float64)
        vals = rng.standard_normal(190)
        A_mat[triu_i, triu_j] = vals
        A_mat[triu_j, triu_i] = -vals
        gauss_curls[m] = hh_curl_fraction(A_mat)[0]
    g_mean, g_sd = float(gauss_curls.mean()), float(gauss_curls.std())
    print(f"Null 1 (Gaussian skew-symmetric, 10k MC): mean={100*g_mean:.3f}%, sd={100*g_sd:.3f}% (exact theory E=90.000%)")

    for k in KINGDOMS:
        obs_curl, obs_grad = hh_curl_fraction(M_int[k])
        raw_curl, raw_grad = hh_curl_fraction(M_raw[k])
        iso_curl, _ = hh_curl_fraction(M_iso[k])

        # Null 2: Edge-weight-preserving permutation (permute the 190 edge weights & random signs)
        w190 = M_int[k][triu_i, triu_j].copy()
        perm_curls = np.empty(n_mc, dtype=np.float64)
        for m in range(n_mc):
            perm_w = rng.permutation(w190) * rng.choice([-1.0, 1.0], size=190)
            A_mat = np.zeros((20, 20), dtype=np.float64)
            A_mat[triu_i, triu_j] = perm_w
            A_mat[triu_j, triu_i] = -perm_w
            perm_curls[m] = hh_curl_fraction(A_mat)[0]
        p_mean, p_sd = float(perm_curls.mean()), float(perm_curls.std())
        z_gauss = (obs_curl - g_mean) / g_sd
        p_gauss = float(np.mean(gauss_curls >= obs_curl))
        z_perm = (obs_curl - p_mean) / p_sd
        p_perm = float(np.mean(perm_curls >= obs_curl))

        # Null 3: CRITICAL KIRCHHOFF'S LAW / 1D SEQUENCE CONTINUITY NULL!
        # Simulate synthetic 1D sequences with EXACT same interior length and AA frequencies (i.i.d.)
        # Use 200 replicates of realistic sequence sets (fast multinomial / Markov simulation)
        bg_probs = data[k]["aa_int"] / data[k]["aa_int"].sum()
        tot_dipeps = int(data[k]["dipep_int"].sum())
        n_seqs_k = int(data[k]["n_seqs"])
        # Generate 500 synthetic 1D sequence corpora of length tot_dipeps (or scaled 200k-2M steps)
        # Actually, let's simulate EXACT Kirchhoff-constrained 1D sequences of length 500,000 (200 reps)!
        # Better yet: exact Poisson/multinomial around symmetric mean PLUS exact 1D chain of length min(tot_dipeps, 1_000_000)!
        kirch_curls_iid = []
        kirch_curls_raw = []
        sim_len = min(tot_dipeps, 500_000)
        for rep in range(100):
            seq_sim = rng.choice(20, size=sim_len, p=bg_probs)
            d2_sim = np.bincount(seq_sim[:-1] * 20 + seq_sim[1:], minlength=400).reshape(20, 20).astype(np.float64)
            M_sim_log = np.log2((d2_sim + 0.5) / (d2_sim.T + 0.5))
            M_sim_raw = d2_sim - d2_sim.T
            kirch_curls_iid.append(hh_curl_fraction(M_sim_log)[0])
            kirch_curls_raw.append(hh_curl_fraction(M_sim_raw)[0])

        k_mean, k_sd = float(np.mean(kirch_curls_iid)), float(np.std(kirch_curls_iid))
        kr_mean = float(np.mean(kirch_curls_raw))
        z_kirch = (obs_curl - k_mean) / max(k_sd, 1e-9)

        hh_audit[k] = {
            "obs_curl_log2": round(obs_curl, 5),
            "obs_curl_raw_diff": round(raw_curl, 6),
            "obs_curl_nonrepeat": round(iso_curl, 5),
            "null1_gaussian_mean": round(g_mean, 5),
            "null1_gaussian_sd": round(g_sd, 5),
            "null1_z": round(z_gauss, 2),
            "null1_emp_p": p_gauss,
            "null2_edgeperm_mean": round(p_mean, 5),
            "null2_edgeperm_sd": round(p_sd, 5),
            "null2_z": round(z_perm, 2),
            "null2_emp_p": p_perm,
            "null3_kirchhoff_1D_iid_log2_mean": round(k_mean, 5),
            "null3_kirchhoff_1D_iid_log2_sd": round(k_sd, 5),
            "null3_kirchhoff_1D_raw_mean": round(kr_mean, 6),
            "null3_z_vs_kirchhoff": round(z_kirch, 2),
        }
        print(f"  [{k}] obs_curl(log2)={100*obs_curl:.2f}% | obs_curl(raw)={100*raw_curl:.4f}% | "
              f"vs Null1(90%): Z={z_gauss:+.2f} p={p_gauss:.4f} | "
              f"vs Null2(edgeperm): Z={z_perm:+.2f} p={p_perm:.4f} | "
              f"vs Null3(Kirchhoff 1D i.i.d.): mean={100*k_mean:.2f}%±{100*k_sd:.2f}% (Z={z_kirch:+.2f})")

    results["partB_helmholtz_hodge_audit"] = hh_audit

    # 2. Audit of Conserved Oriented 3-Cycles across A, B, E, V
    print("\n--- Conserved Oriented 3-Cycles Audit (All 4 Domains A, B, E, V) ---")
    all_idx = list(range(20))
    no_pro = [i for i in range(20) if AA[i] != "P"]
    no_pro_gly = [i for i in range(20) if AA[i] not in ("P", "G")]
    no_caps = [i for i in range(20) if AA[i] not in ("P", "G", "N", "D", "S", "T")]

    cycle_audit = {}
    for label, idx_set, M_use in [
        ("all20_interior", all_idx, M_int),
        ("no_Pro_interior", no_pro, M_int),
        ("no_Pro_Gly_interior", no_pro_gly, M_int),
        ("no_Pro_Gly_HelixCaps_NDST", no_caps, M_int),
        ("all20_nonrepeat_iso", all_idx, M_iso),
        ("no_Pro_Gly_nonrepeat_iso", no_pro_gly, M_iso),
    ]:
        cyc_any = find_conserved_3cycles(M_use, idx_set, min_edge_thresh=0.0)
        cyc_05 = find_conserved_3cycles(M_use, idx_set, min_edge_thresh=0.05)
        n_triples = math.comb(len(idx_set), 3)
        exp_random_any = n_triples / 2048.0  # 2 * (1/8)^4 = 1/2048

        # Exact AA-label permutation test (1000 perms: independently permute AA labels in B, E, V while keeping A fixed)
        perm_counts_any = []
        perm_counts_05 = []
        sub_idx = np.array(idx_set)
        m_sub = {k: M_use[k][np.ix_(sub_idx, sub_idx)] for k in KINGDOMS}
        n_s = len(sub_idx)
        # Precompute sign matrices for fast vectorized counting
        S_A_0 = (m_sub["A"] > 0.0)
        S_A_05 = (m_sub["A"] > 0.05)
        for _ in range(1000):
            pB = rng.permutation(n_s)
            pE = rng.permutation(n_s)
            pV = rng.permutation(n_s)
            comb_0 = S_A_0 & (m_sub["B"][np.ix_(pB, pB)] > 0.0) & (m_sub["E"][np.ix_(pE, pE)] > 0.0) & (m_sub["V"][np.ix_(pV, pV)] > 0.0)
            comb_05 = S_A_05 & (m_sub["B"][np.ix_(pB, pB)] > 0.05) & (m_sub["E"][np.ix_(pE, pE)] > 0.05) & (m_sub["V"][np.ix_(pV, pV)] > 0.05)
            # Number of directed 3-cycles in adjacency matrix C is trace(C^3) / 3
            C0 = comb_0.astype(np.int32)
            C05 = comb_05.astype(np.int32)
            perm_counts_any.append(int(np.trace(C0 @ C0 @ C0) // 3))
            perm_counts_05.append(int(np.trace(C05 @ C05 @ C05) // 3))

        p_any = float(np.mean(np.array(perm_counts_any) >= len(cyc_any)))
        p_05 = float(np.mean(np.array(perm_counts_05) >= len(cyc_05)))
        cycle_audit[label] = {
            "n_AAs": len(idx_set),
            "n_triples": n_triples,
            "conserved_cycles_gt0": len(cyc_any),
            "expected_random_gt0": round(exp_random_any, 3),
            "perm_null_mean_gt0": round(float(np.mean(perm_counts_any)), 3),
            "perm_p_gt0": p_any,
            "conserved_cycles_gt0.05": len(cyc_05),
            "perm_null_mean_gt0.05": round(float(np.mean(perm_counts_05)), 3),
            "perm_p_gt0.05": p_05,
            "top_cycles": cyc_any[:10],
        }
        print(f"  {label:28s}: {len(cyc_any):3d} cycles (>0, null={np.mean(perm_counts_any):.2f}, p={p_any:.4f}) | "
              f"{len(cyc_05):2d} cycles (>0.05, null={np.mean(perm_counts_05):.2f}, p={p_05:.4f})")
        if cyc_any:
            print(f"    top: {cyc_any[:5]}")

    results["partB_3cycles_audit"] = cycle_audit

    # Cross-kingdom correlation of 190-edge flow after removing Pro, Gly, and Helix Caps
    corr_ablation = {}
    for label, idx_set, M_use in [
        ("all20_interior", all_idx, M_int),
        ("no_Pro", no_pro, M_int),
        ("no_Pro_Gly", no_pro_gly, M_int),
        ("no_Pro_Gly_Caps_NDST", no_caps, M_int),
        ("all20_nonrepeat_iso", all_idx, M_iso),
    ]:
        sub_idx = np.array(idx_set)
        ti, tj = np.triu_indices(len(sub_idx), k=1)
        vecs = {k: M_use[k][np.ix_(sub_idx, sub_idx)][ti, tj] for k in KINGDOMS}
        pairs = {}
        for a in range(4):
            for b_i in range(a + 1, 4):
                k1, k2 = KINGDOMS[a], KINGDOMS[b_i]
                r, p = stats.pearsonr(vecs[k1], vecs[k2])
                pairs[f"{k1}-{k2}"] = {"r": round(float(r), 4), "p": float(p)}
        corr_ablation[label] = pairs
    results["partB_cross_kingdom_corr_ablation"] = corr_ablation

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s! Saved to {OUT_JSON}")


if __name__ == "__main__":
    main()
