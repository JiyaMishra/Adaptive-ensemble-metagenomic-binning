# Data provenance

Computed from the files in this repository by `scripts/make_provenance.py` (re-run after any data change; verify with `cd data && sha256sum -c checksums.sha256`).

## Files

| file | bytes | contigs / rows | length min / max / total bp | first id | SHA-256 (first 16) |
|---|---|---|---|---|---|
| assemblies/ERR13958310_1500/final.contigs.fa | 105725955 | 19482 | 1500 / 502181 / 104902832 | k141_75028 | 577874d3724c5136 (Git LFS: matches pointer oid) |
| assemblies/metagem_1500/final.contigs.fa | 1168992 | 494 | 1501 / 10633 / 1148704 | k119_28 | b8684580e3ed1244 |
| processed/ERR13958310/depth.txt | 774565 | 19482 rows | - | - | 1200df945bc743ea |
| processed/ERR13958310/maxbin_abundance.txt | 368039 | 19481 rows | - | - | abb525782b6ebc61 |
| processed/ERR13958310_1500/featurematrix.csv | 58608487 | 19482 rows | - | - | 93f8deda3855a4d1 |
| processed/ERR13958310_1500/vamb_abundance.tsv | 368058 | 19482 rows | - | - | 8c52f625e58d66c2 |
| processed/metagem_1500/depth.txt | 19240 | 494 rows | - | - | 73e5ad63fd5bcb38 |
| processed/metagem_1500/featurematrix.csv | 1473177 | 494 rows | - | - | 7923942186511e9f |

## Datasets

| directory | what the files show |
|---|---|
| ERR13958310 | see rows above |
| ERR13958310_1500 | see rows above |
| metagem_1500 | see rows above |

## To be filled in by the data owner (cannot be derived from the files)

- [ ] Source accession and run metadata for ERR13958310 (the name comes from the directory only; confirm against ENA/SRA).
- [ ] Origin of the 494-contig `metagem_1500` set, and whether it is a subset of anything above.
- [ ] The ~40,000-contig starting assembly mentioned in the patent report (not in this repository).
- [ ] Read QC tool, version, parameters.
- [ ] Assembler name, version, exact command (contig ids like `k141_*` look like MEGAHIT k-mer names - verify).
- [ ] Read mapper + version + command, and how `depth.txt` was produced (e.g. `jgi_summarize_bam_contig_depths`).
- [ ] MetaBAT2, MaxBin2, VAMB versions and exact command lines (`run_*.py` wrappers hold the parameters; record versions per run in `run_*.json`).
- [ ] Minimum contig length filter (config says 1500) and which step applied it.
