#!/usr/bin/env python3
"""Sépare les lectures par espèce d'après l'identifiant porté par la cassette.

    data/01_merged/<ech>/<ech>.fastq.gz
        -> data/02_split/<ech>/<ech>__{ecoli,salmonella,ambiguous,unassigned}.fastq.gz
           data/02_split/<ech>/<ech>__summary.txt
           data/02_split/ALL_SAMPLES_SUMMARY.tsv

Une lecture portant les deux identifiants est classée ambiguous : chimère de
PCR ou index hopping. Sa fréquence sert de mesure de qualité technique.

    python3 02_split_by_species.py [--force]
"""

import argparse
import gzip
import sys
import time
from pathlib import Path

import bashconfig

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
CFG = bashconfig.load(HERE / "config.sh")

INPUT_ROOT = bashconfig.resolve_path(
    CFG.get("DIR_MERGED", PROJECT_ROOT / "data/01_merged"), PROJECT_ROOT)
OUTDIR = bashconfig.resolve_path(
    CFG.get("DIR_SPLIT", PROJECT_ROOT / "data/02_split"), PROJECT_ROOT)
ECOLI_ID = CFG["ECOLI_ID"]
SALMONELLA_ID = CFG["SALMONELLA_ID"]
MAX_MISMATCHES = int(CFG.get("SPECIES_MAX_MISMATCH", 1))

CATEGORIES = ["ecoli", "salmonella", "ambiguous", "unassigned"]
REPORT_EVERY = 1_000_000


def contains_motif(seq, motif, max_mm):
    """Le motif apparaît-il dans seq avec au plus max_mm substitutions ?"""
    if motif in seq:
        return True
    m = len(motif)
    for i in range(len(seq) - m + 1):
        mm = 0
        for a, b in zip(seq[i:i + m], motif):
            if a != b:
                mm += 1
                if mm > max_mm:
                    break
        else:
            return True
    return False


def parse_summary(path):
    d = {"sample": path.parent.name}
    for line in path.read_text().splitlines():
        if ":" in line:
            k, v = (x.strip() for x in line.split(":", 1))
            if k in ["total_reads"] + CATEGORIES:
                d[k] = int(v)
    return d


def process_sample(sample_dir, force):
    name = sample_dir.name
    fastq = sample_dir / f"{name}.fastq.gz"

    if not fastq.exists():
        print(f"  saut {name} : FASTQ introuvable", file=sys.stderr)
        return None

    out_dir = OUTDIR / name
    summary_path = out_dir / f"{name}__summary.txt"

    if summary_path.exists() and not force:
        print(f"  {name} : déjà fait")
        return parse_summary(summary_path)

    out_dir.mkdir(parents=True, exist_ok=True)
    handles = {c: gzip.open(out_dir / f"{name}__{c}.fastq.gz", "wt") for c in CATEGORIES}
    counts = dict.fromkeys(["total_reads"] + CATEGORIES, 0)

    t0 = time.time()
    print(f"  {name} : traitement")

    try:
        with gzip.open(fastq, "rt") as fin:
            while True:
                header = fin.readline()
                if not header:
                    break
                seq, plus, qual = fin.readline(), fin.readline(), fin.readline()
                if not qual:
                    raise ValueError(f"FASTQ tronqué : {fastq}")

                counts["total_reads"] += 1
                s = seq.strip().upper()
                has_ec = contains_motif(s, ECOLI_ID, MAX_MISMATCHES)
                has_sa = contains_motif(s, SALMONELLA_ID, MAX_MISMATCHES)

                if has_ec and has_sa:
                    cat = "ambiguous"
                elif has_ec:
                    cat = "ecoli"
                elif has_sa:
                    cat = "salmonella"
                else:
                    cat = "unassigned"

                handles[cat].write(header + seq + plus + qual)
                counts[cat] += 1

                if counts["total_reads"] % REPORT_EVERY == 0:
                    rate = counts["total_reads"] / (time.time() - t0)
                    print(f"    {counts['total_reads']:,} lectures ({rate:,.0f}/s)")
    finally:
        for h in handles.values():
            h.close()

    with open(summary_path, "w") as f:
        f.write(f"Sample: {name}\n")
        f.write(f"Input: {fastq}\n")
        f.write(f"ECOLI_ID: {ECOLI_ID}\n")
        f.write(f"SALMONELLA_ID: {SALMONELLA_ID}\n")
        f.write(f"MAX_MISMATCHES: {MAX_MISMATCHES}\n\n")
        for k in ["total_reads"] + CATEGORIES:
            f.write(f"{k}: {counts[k]}\n")

    tot = max(counts["total_reads"], 1)
    print(f"    {counts['total_reads']:,} lectures en {(time.time() - t0) / 60:.1f} min | "
          f"ecoli {100 * counts['ecoli'] / tot:.1f} % | "
          f"salmonella {100 * counts['salmonella'] / tot:.1f} % | "
          f"ambigu {100 * counts['ambiguous'] / tot:.2f} % | "
          f"non attribué {100 * counts['unassigned'] / tot:.1f} %")

    return {"sample": name, **counts}


def write_global_summary(rows, path):
    with open(path, "w") as f:
        f.write("sample\ttotal_reads\tecoli\tsalmonella\tambiguous\tunassigned\t"
                "pct_ambiguous\tpct_unassigned\n")
        for r in rows:
            tot = max(r.get("total_reads", 0), 1)
            f.write("\t".join([
                r["sample"],
                str(r.get("total_reads", 0)),
                str(r.get("ecoli", 0)),
                str(r.get("salmonella", 0)),
                str(r.get("ambiguous", 0)),
                str(r.get("unassigned", 0)),
                f"{100 * r.get('ambiguous', 0) / tot:.4f}",
                f"{100 * r.get('unassigned', 0) / tot:.4f}",
            ]) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true",
                    help="retraiter les échantillons déjà faits")
    args = ap.parse_args()

    if not INPUT_ROOT.exists():
        print(f"erreur: dossier absent : {INPUT_ROOT}", file=sys.stderr)
        sys.exit(1)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    global_summary = OUTDIR / "ALL_SAMPLES_SUMMARY.tsv"

    sample_dirs = sorted(p for p in INPUT_ROOT.iterdir() if p.is_dir())
    print(f"02 -- Séparation par espèce ({len(sample_dirs)} échantillons, "
          f"{MAX_MISMATCHES} mésappariement toléré)")

    rows = []
    t0 = time.time()
    for sd in sample_dirs:
        r = process_sample(sd, args.force)
        if r is not None:
            rows.append(r)
            # Réécrit après chaque échantillon : une interruption ne fait pas
            # perdre le résumé global.
            write_global_summary(rows, global_summary)

    print(f"\n02 terminé : {len(rows)} échantillons en {(time.time() - t0) / 60:.1f} min")
    if rows:
        tot = sum(r.get("total_reads", 0) for r in rows)
        amb = sum(r.get("ambiguous", 0) for r in rows)
        una = sum(r.get("unassigned", 0) for r in rows)
        print(f"  lectures       : {tot:,}")
        print(f"  ambiguës       : {amb:,} ({100 * amb / max(tot, 1):.3f} %)")
        print(f"  non attribuées : {una:,} ({100 * una / max(tot, 1):.2f} %)")
    print(f"  résumé         : {global_summary}")


if __name__ == "__main__":
    main()
