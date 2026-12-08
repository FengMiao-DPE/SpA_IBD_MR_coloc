# Input data

This folder is not distributed with the repository because the raw summary
statistics are large (OneK1K eQTL tables exceed 500 M lines in total). Place
the files as follows before running `code/pipeline.R`.

```
data/
├── eqtl/
│   ├── bin_eqtl_table.tsv.gz
│   ├── bmem_eqtl_table.tsv.gz
│   ├── cd4et_eqtl_table.tsv.gz
│   ├── cd4nc_eqtl_table.tsv.gz
│   ├── cd4sox4_eqtl_table.tsv.gz
│   ├── cd8et_eqtl_table.tsv.gz
│   ├── cd8nc_eqtl_table.tsv.gz
│   ├── cd8s100b_eqtl_table.tsv.gz
│   ├── dc_eqtl_table.tsv.gz
│   ├── monoc_eqtl_table.tsv.gz
│   ├── mononc_eqtl_table.tsv.gz
│   ├── nkr_eqtl_table.tsv.gz
│   ├── nk_eqtl_table.tsv.gz
│   └── plasma_eqtl_table.tsv.gz
├── gwas/
│   ├── finngen_R12_SPONDYLOARTHRITIS.gz
│   ├── finngen_R12_M13_ANKYLOSPON.gz
│   ├── finngen_R12_M13_ANKYLOSPON_STRICT.gz
│   ├── finngen_R12_L12_PSORIASIS.gz
│   ├── finngen_R12_K11_CD_STRICT2.gz
│   ├── finngen_R12_K11_UC_STRICT2.gz
│   └── finngen_R12_K11_IBD_STRICT.gz
└── reference/
    ├── refer.genePos.txt
    ├── R12_manifest_7phenotypes.tsv
    ├── data_maf0.01_rs_ref.bed
    ├── data_maf0.01_rs_ref.bim
    ├── data_maf0.01_rs_ref.fam
    └── plink_win64/
        └── plink.exe
```

## Sources

- OneK1K single-cell eQTL summary statistics: 14 immune cell types,
  European ancestry, n = 982.
- FinnGen release 12 endpoint summary statistics.
- 1000 Genomes Phase 3 European reference panel, used for LD clumping.

## Notes

The OneK1K tables carry GRCh37 coordinates; FinnGen R12 carries GRCh38.
Variants are matched by rsID. Regions whose variant panels do not overlap
sufficiently between the two builds cannot be evaluated by coloc and are
reported as such in the manuscript.
