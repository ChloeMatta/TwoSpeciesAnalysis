#!/usr/bin/env python3
"""Rassemble les statistiques UMI de tous les échantillons.

Lit les `*_umi_global.txt` produits par umi_stats.py pendant l'étape 03 et
écrit results/tables/qc_umi_par_echantillon.tsv, plus un résumé par point
temporel à l'écran.

Deux colonnes portent l'essentiel : `reads_par_umi_lignees_non_saturees`, qui
mesure la duplication PCR loin du plafond des UMI, et `lignees_saturees`, qui
compte les lignées pour lesquelles le nombre d'UMI ne mesure plus l'abondance.

    python3 qc/collecte_umi_qc.py
"""

import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import bashconfig  # noqa: E402

PIPELINE_DIR = Path(__file__).resolve().parent.parent
PROJECT_ROOT = PIPELINE_DIR.parent
CFG = bashconfig.load(PIPELINE_DIR / "config.sh")

DIR_BARTENDER = bashconfig.resolve_path(
    CFG.get("DIR_BARTENDER", PROJECT_ROOT / "data/03_bartender"), PROJECT_ROOT)
OUT_DIR = PROJECT_ROOT / "results" / "tables"

FIELDS = ["umi_len", "plafond_umi", "lectures", "lignes_malformees",
          "umi_contenant_N", "pct_umi_contenant_N",
          "sequences_barcode_distinctes", "lignees_saturees",
          "reads_par_umi_lignees_non_saturees", "lectures_totales"]

TIMEPOINT_ORDER = ["T0", "D1", "D2", "D3", "D6", "D9", "D10"]


def read_global(path):
    d = {}
    for line in path.read_text().splitlines():
        if ":" in line:
            k, v = (x.strip() for x in line.split(":", 1))
            d[k] = v
    return d


def to_float(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return None if f != f else f


def collect(files):
    rows = []
    for f in files:
        name = f.name.replace("_umi_global.txt", "")
        sample, species = name.rsplit("__", 1) if "__" in name else (name, "?")
        m = re.search(r"_(D\d+)$", sample)
        d = read_global(f)
        rows.append({"echantillon": sample,
                     "espece": species,
                     "point": m.group(1) if m else "T0",
                     **{c: d.get(c, "") for c in FIELDS}})
    return rows


def write_table(rows, path):
    header = ["echantillon", "espece", "point"] + FIELDS
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in header) + "\n")


def summarise(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[(r["point"], r["espece"])].append(r)

    print(f"{'point':>8} {'espece':>11} {'n':>3} {'reads/UMI':>11} "
          f"{'saturees':>10} {'% UMI avec N':>13}")

    for point in TIMEPOINT_ORDER:
        for species in ("ecoli", "salmonella"):
            group = groups.get((point, species))
            if not group:
                continue
            values = {c: [v for v in (to_float(r[c]) for r in group) if v is not None]
                      for c in ("reads_par_umi_lignees_non_saturees",
                                "lignees_saturees", "pct_umi_contenant_N")}
            if not all(values.values()):
                continue
            print(f"{point:>8} {species:>11} {len(group):>3} "
                  f"{median(values['reads_par_umi_lignees_non_saturees']):>11.2f} "
                  f"{median(values['lignees_saturees']):>10.0f} "
                  f"{median(values['pct_umi_contenant_N']):>12.2f}%")


def main():
    if not DIR_BARTENDER.exists():
        print(f"erreur: dossier absent : {DIR_BARTENDER}", file=sys.stderr)
        sys.exit(1)

    files = sorted(DIR_BARTENDER.glob("*/03_umi_qc/*_umi_global.txt"))
    if not files:
        print(f"erreur: aucun *_umi_global.txt sous {DIR_BARTENDER} "
              "(l'étape 03 a-t-elle tourné avec RUN_UMI_QC=true ?)",
              file=sys.stderr)
        sys.exit(1)

    rows = collect(files)
    out = OUT_DIR / "qc_umi_par_echantillon.tsv"
    write_table(rows, out)

    plafond = next((r["plafond_umi"] for r in rows if r["plafond_umi"]), "?")
    print(f"{len(rows)} fichiers, plafond des UMI {plafond}\n")
    summarise(rows)

    rpu = [v for v in (to_float(r["reads_par_umi_lignees_non_saturees"]) for r in rows)
           if v is not None]
    sat = [v for v in (to_float(r["lignees_saturees"]) for r in rows)
           if v is not None]

    print()
    if rpu:
        print(f"  lectures par UMI hors saturation : médiane {median(rpu):.2f} "
              f"(min {min(rpu):.2f}, max {max(rpu):.2f})")
    if sat:
        print(f"  échantillons avec au moins une lignée saturée : "
              f"{sum(1 for v in sat if v > 0)} / {len(sat)}")
        print(f"  maximum de lignées saturées : {max(sat):.0f}")
    print(f"  tableau : {out}")


if __name__ == "__main__":
    main()
