# Demo metagenome (synthetic)
788 contigs, 3.5 Mbp, 12 genomes, 3 simulated binners (MetaBAT2-, MaxBin2- and VAMB-style outputs with wrong, merged, split and unassigned contigs).
Rebuild with `PYTHONPATH=. python scripts/make_demo_dataset.py`; run every feature with `bash scripts/run_demo.sh`.
Files: `assembly.fa`, `depth.txt`, `binners/*_assignments.csv` (same Contig,Bin format as the real wrappers), `assignments.csv` (merged),
`ground_truth.csv` (known only because it is synthetic). Not evidence for any claim about real data.
