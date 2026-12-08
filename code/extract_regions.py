#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Regional extraction for the colocalization parameter sensitivity analysis.

The full OneK1K eQTL tables (14 cell types, > 500 M lines in total) and the
FinnGen R12 summary statistics (7 endpoints, ~21 M lines each) are far too
large to load in memory. This script streams them once, keeps only the rows
that fall inside the colocalization windows of interest, and writes compact
per-cell and per-endpoint files that pipeline.R (Step 6) can read directly.

Author : Shengdi Miao
Contact: miaoshengdi@hunnu.edu.cn

Usage
    python extract_regions.py <project_root>

Inputs
    output/coloc/coloc_all_regions.csv   gene / cell / endpoint of each region
    data/reference/refer.genePos.txt     gene coordinates
    data/eqtl/<cell>_eqtl_table.tsv.gz
    data/gwas/<phenotype>.gz

Outputs (output/coloc_sensitivity/)
    eqtl_<cell>.tsv      rows within gene +/- 700 kb
    lead.tsv             lead variant per cell-gene pair
    gwas_<phenotype>.tsv rows within lead +/- 520 kb
"""

import gzip
import csv
import os
import sys
import time
import bisect
from multiprocessing import Pool

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
EQTL_DIR = os.path.join(ROOT, "data", "eqtl")
GWAS_DIR = os.path.join(ROOT, "data", "gwas")
REF_DIR = os.path.join(ROOT, "data", "reference")
COLOC_CSV = os.path.join(ROOT, "output", "coloc", "coloc_all_regions.csv")
OUT = os.path.join(ROOT, "output", "coloc_sensitivity")

PAD_EQTL = 700000      # extraction window around the gene
PAD_GWAS = 520000      # extraction window around the lead variant
LEAD_WIN = 100000      # lead variant searched within gene +/- 100 kb
NCORE = 4

PHENO_FILES = {
    "SpA": "finngen_R12_SPONDYLOARTHRITIS.gz",
    "AS": "finngen_R12_M13_ANKYLOSPON.gz",
    "AS_strict": "finngen_R12_M13_ANKYLOSPON_STRICT.gz",
    "PsO": "finngen_R12_L12_PSORIASIS.gz",
    "CD": "finngen_R12_K11_CD_STRICT2.gz",
    "UC": "finngen_R12_K11_UC_STRICT2.gz",
    "IBD": "finngen_R12_K11_IBD_STRICT.gz",
}


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def read_gene_positions():
    pos = {}
    with open(os.path.join(REF_DIR, "refer.genePos.txt"), encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 4:
                pos[parts[0]] = (parts[1], int(float(parts[2])), int(float(parts[3])))
    return pos


def read_tasks(pos):
    tasks = []
    with open(COLOC_CSV, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["gene"] in pos:
                tasks.append((row["pheno"], row["cell"], row["gene"]))
    return tasks


pos = read_gene_positions()
tasks = read_tasks(pos)
CELLS = sorted({c for _, c, _ in tasks})
PHENOS = sorted({p for p, _, _ in tasks})


def do_eqtl(cell):
    genes = {g for _, c, g in tasks if c == cell}
    src = os.path.join(EQTL_DIR, "%s_eqtl_table.tsv.gz" % cell)
    dst = os.path.join(OUT, "eqtl_%s.tsv" % cell)
    t0 = time.time()
    kept = 0
    total = 0
    with gzip.open(src, "rt", encoding="utf-8", newline="") as fin, \
            open(dst, "w", encoding="utf-8", newline="") as fout:
        reader = csv.reader(fin, delimiter="\t")
        idx = {k: i for i, k in enumerate(next(reader))}
        cols = ["RSID", "CHR", "POS", "A1", "A2", "A2_FREQ_ONEK1K",
                "P_VALUE", "beta", "se", "GENE"]
        sel = [idx[k] for k in cols]
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        gi, ci, pi = idx["GENE"], idx["CHR"], idx["POS"]
        for row in reader:
            total += 1
            gene = row[gi]
            if gene in genes:
                g = pos[gene]
                if row[ci] == g[0]:
                    v = float(row[pi])
                    if g[1] - PAD_EQTL <= v <= g[2] + PAD_EQTL:
                        writer.writerow([row[i] for i in sel])
                        kept += 1
    log("EQTL %s: %.1fM rows, kept %d, %.0fs"
        % (cell, total / 1e6, kept, time.time() - t0))
    return cell


def merge_intervals(lst):
    lst = sorted(lst)
    out = []
    for lo, hi in lst:
        if out and lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def do_gwas(job):
    pheno, regions = job
    src = os.path.join(GWAS_DIR, PHENO_FILES[pheno])
    dst = os.path.join(OUT, "gwas_%s.tsv" % pheno)
    t0 = time.time()
    kept = 0
    total = 0
    with gzip.open(src, "rt", encoding="utf-8", newline="") as fin, \
            open(dst, "w", encoding="utf-8", newline="") as fout:
        reader = csv.reader(fin, delimiter="\t")
        idx = {k: i for i, k in enumerate(next(reader))}
        chrom_key = "#chrom" if "#chrom" in idx else "chrom"
        cols = ["rsids", "chrom", "pos", "ref", "alt", "af_alt", "beta", "sebeta", "pval"]
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        ci, pi, ri = idx[chrom_key], idx["pos"], idx["rsids"]
        tail = [idx[k] for k in ["ref", "alt", "af_alt", "beta", "sebeta", "pval"]]
        for row in reader:
            total += 1
            chrom = row[ci]
            if chrom in regions:
                v = int(float(row[pi]))
                lst = regions[chrom]
                i = bisect.bisect_right(lst, [v, float("inf")]) - 1
                if i >= 0 and lst[i][0] <= v <= lst[i][1]:
                    writer.writerow([row[ri], chrom, row[pi]] + [row[i] for i in tail])
                    kept += 1
    log("GWAS %s: %.1fM rows, kept %d, %.0fs"
        % (pheno, total / 1e6, kept, time.time() - t0))
    return pheno


def main():
    os.makedirs(OUT, exist_ok=True)
    log("tasks %d, cells %s, endpoints %s" % (len(tasks), CELLS, PHENOS))

    t0 = time.time()
    with Pool(NCORE) as pool:
        for cell in pool.imap_unordered(do_eqtl, CELLS):
            log("done %s" % cell)
    log("eQTL extraction finished in %.0fs" % (time.time() - t0))

    lead = {}
    for cell in CELLS:
        path = os.path.join(OUT, "eqtl_%s.tsv" % cell)
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gene = row["GENE"]
                g = pos[gene]
                v = float(row["POS"])
                if not (g[1] - LEAD_WIN <= v <= g[2] + LEAD_WIN):
                    continue
                key = (cell, gene)
                pv = float(row["P_VALUE"])
                if key not in lead or pv < lead[key][0]:
                    lead[key] = (pv, v, row["RSID"])

    with open(os.path.join(OUT, "lead.tsv"), "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell", "gene", "lead_snp", "lead_pos", "lead_p"])
        for (cell, gene), (pv, v, snp) in lead.items():
            writer.writerow([cell, gene, snp, int(v), pv])
    log("lead variants: %d" % len(lead))

    by_pheno = {}
    for pheno, cell, gene in tasks:
        key = (cell, gene)
        if key not in lead:
            continue
        v = lead[key][1]
        by_pheno.setdefault(pheno, {}).setdefault(pos[gene][0], []).append(
            (v - PAD_GWAS, v + PAD_GWAS))

    jobs = []
    for pheno in by_pheno:
        for chrom in by_pheno[pheno]:
            by_pheno[pheno][chrom] = merge_intervals(by_pheno[pheno][chrom])
        jobs.append((pheno, by_pheno[pheno]))

    t1 = time.time()
    with Pool(NCORE) as pool:
        for pheno in pool.imap_unordered(do_gwas, jobs):
            log("done %s" % pheno)
    log("GWAS extraction finished in %.0fs" % (time.time() - t1))
    log("DONE")


if __name__ == "__main__":
    main()
