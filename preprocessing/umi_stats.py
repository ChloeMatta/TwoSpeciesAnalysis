#!/usr/bin/env python3
"""Statistiques UMI par lignée, sans déduplication.

Lit un fichier *_barcode.txt de bartender_extractor_com (une ligne par lecture,
au format `barcode,UMI`) et écrit :

    <prefixe>_umi_stats.tsv    une ligne par séquence de barcode
    <prefixe>_umi_global.txt   bilan de l'échantillon

Colonnes : lectures, UMI distincts (avec et sans N), lectures par UMI,
saturation (UMI distincts / 4^umi_len) et abondance corrigée des collisions
par m = -N ln(1 - u/N), non définie à saturation complète.

    python3 umi_stats.py barcode.txt prefixe [--umi-len 8] [--top N]
"""

import argparse
import math
import sys
from collections import defaultdict

SATURATED = 0.90   # au-delà, le nombre d'UMI mesure le plafond, pas l'abondance
UNSATURATED = 0.10  # en deçà, la duplication PCR est estimable


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("infile")
    ap.add_argument("outprefix")
    ap.add_argument("--umi-len", type=int, default=8)
    ap.add_argument("--top", type=int, default=0,
                    help="ne garder que les N lignées les plus abondantes")
    args = ap.parse_args()

    ceiling = 4 ** args.umi_len

    reads = defaultdict(int)
    umis = defaultdict(set)
    umis_clean = defaultdict(set)
    n_lines = n_malformed = n_with_n = 0

    with open(args.infile) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            n_lines += 1
            parts = line.split(",")
            if len(parts) < 2:
                n_malformed += 1
                continue
            bc, umi = parts[0], parts[1]
            reads[bc] += 1
            umis[bc].add(umi)
            if "N" in umi:
                n_with_n += 1
            else:
                umis_clean[bc].add(umi)

    if n_lines == 0:
        print(f"erreur: {args.infile} est vide", file=sys.stderr)
        sys.exit(1)

    rows = []
    for bc, n_reads in reads.items():
        u_clean = len(umis_clean[bc])
        rpu = n_reads / u_clean if u_clean else float("nan")
        corrected = (-ceiling * math.log(1 - u_clean / ceiling)
                     if 0 < u_clean < ceiling else float("nan"))
        rows.append((bc, n_reads, len(umis[bc]), u_clean,
                     rpu, u_clean / ceiling, corrected))

    rows.sort(key=lambda r: -r[1])
    if args.top > 0:
        rows = rows[:args.top]

    with open(f"{args.outprefix}_umi_stats.tsv", "w") as f:
        f.write("barcode\tn_reads\tn_umi_total\tn_umi_clean\t"
                "reads_per_umi\tsaturation\tn_corrige\n")
        for bc, nr, u_tot, u_cln, rpu, sat, corr in rows:
            corr_str = "" if math.isnan(corr) else f"{corr:.1f}"
            f.write(f"{bc}\t{nr}\t{u_tot}\t{u_cln}\t{rpu:.4f}\t{sat:.6f}\t{corr_str}\n")

    n_saturated = sum(1 for bc in umis_clean
                      if len(umis_clean[bc]) / ceiling > SATURATED)
    unsat = [(reads[bc], len(umis_clean[bc])) for bc in umis_clean
             if 0 < len(umis_clean[bc]) / ceiling < UNSATURATED]
    rpu_unsat = (sum(r for r, _ in unsat) / sum(u for _, u in unsat)
                 if unsat else float("nan"))

    with open(f"{args.outprefix}_umi_global.txt", "w") as f:
        for key, value in [
            ("fichier", args.infile),
            ("umi_len", args.umi_len),
            ("plafond_umi", ceiling),
            ("lectures", n_lines),
            ("lignes_malformees", n_malformed),
            ("umi_contenant_N", n_with_n),
            ("pct_umi_contenant_N", f"{100 * n_with_n / n_lines:.3f}"),
            ("sequences_barcode_distinctes", len(reads)),
            ("lignees_saturees", n_saturated),
            ("reads_par_umi_lignees_non_saturees", f"{rpu_unsat:.4f}"),
            ("lectures_totales", sum(reads.values())),
        ]:
            f.write(f"{key}: {value}\n")

    print(f"    UMI : {len(reads):,} séquences, {n_saturated} saturée(s), "
          f"{rpu_unsat:.2f} lecture(s) par UMI hors saturation")


if __name__ == "__main__":
    main()
