"""Write data/checksums.sha256 and data/PROVENANCE.md from the files actually present.

Facts (sizes, SHA-256, contig counts, length range, header style) are computed.
Fields that cannot be derived from files (accession metadata, QC, assembler version,
mapper, parameters) are left as explicit TODO lines for the data owner to fill in.
"""
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def fasta_stats(p):
    n, lens, cur, first = 0, [], 0, None
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                if n:
                    lens.append(cur)
                n += 1; cur = 0
                first = first or line[1:].split()[0]
            else:
                cur += len(line.strip())
    if n:
        lens.append(cur)
    return n, (min(lens), max(lens), sum(lens)) if lens else (0, 0, 0), first


def lfs_expected_oid(p):
    """sha256 recorded in the committed Git LFS pointer for p, or None if p is not LFS-tracked."""
    import subprocess
    try:
        txt = subprocess.run(["git", "show", f"HEAD:{p.relative_to(ROOT).as_posix()}"], cwd=ROOT,
                             capture_output=True, text=True, timeout=30).stdout
    except Exception:
        return None
    m = re.search(r"^oid sha256:([0-9a-f]{64})$", txt, re.M) if txt.startswith("version https://git-lfs") else None
    return m.group(1) if m else None


def csv_rows(p):
    with open(p) as f:
        return sum(1 for _ in f) - 1


def main():
    files = sorted(p for p in DATA.rglob("*") if p.is_file() and p.suffix in {".fa", ".fasta", ".csv", ".tsv", ".txt"}
                   and not {"raw", "simulated"} & set(p.relative_to(DATA).parts) and p.name != "PROVENANCE.md")
    (DATA / "checksums.sha256").write_text("".join(f"{sha(p)}  {p.relative_to(DATA).as_posix()}\n" for p in files))
    md = ["# Data provenance", "",
          "Computed from the files in this repository by `scripts/make_provenance.py` (re-run after any data change; "
          "verify with `cd data && sha256sum -c checksums.sha256`).", "", "## Files", "",
          "| file | bytes | contigs / rows | length min / max / total bp | first id | SHA-256 (first 16) |", "|---|---|---|---|---|---|"]
    for p in files:
        rel = p.relative_to(DATA).as_posix()
        if p.suffix in {".fa", ".fasta"}:
            n, (mn, mx, tot), first = fasta_stats(p)
            digest = sha(p)
            exp = lfs_expected_oid(p)
            note = "" if exp is None else (" (Git LFS: matches pointer oid)" if exp == digest else
                                           " (**Git LFS pointer only - real file not downloaded; run `git lfs pull`**)" if n == 0 else
                                           " (**MISMATCH with Git LFS pointer oid**)")
            md.append(f"| {rel} | {p.stat().st_size} | {n} | {mn} / {mx} / {tot} | {first} | {digest[:16]}{note} |")
        else:
            md.append(f"| {rel} | {p.stat().st_size} | {csv_rows(p)} rows | - | - | {sha(p)[:16]} |")
    md += ["", "## Datasets", "",
           "| directory | what the files show |", "|---|---|"]
    for d in sorted({p.relative_to(DATA).parts[1] for p in files if len(p.relative_to(DATA).parts) > 2
                     and p.relative_to(DATA).parts[0] in ("assemblies", "processed")}):
        md.append(f"| {d} | see rows above |")
    md += ["", "## To be filled in by the data owner (cannot be derived from the files)", "",
           "- [ ] Source accession and run metadata for ERR13958310 (the name comes from the directory only; confirm against ENA/SRA).",
           "- [ ] Origin of the 494-contig `metagem_1500` set, and whether it is a subset of anything above.",
           "- [ ] The ~40,000-contig starting assembly mentioned in the patent report (not in this repository).",
           "- [ ] Read QC tool, version, parameters.",
           "- [ ] Assembler name, version, exact command (contig ids like `k141_*` look like MEGAHIT k-mer names - verify).",
           "- [ ] Read mapper + version + command, and how `depth.txt` was produced (e.g. `jgi_summarize_bam_contig_depths`).",
           "- [ ] MetaBAT2, MaxBin2, VAMB versions and exact command lines (`run_*.py` wrappers hold the parameters; record versions per run in `run_*.json`).",
           "- [ ] Minimum contig length filter (config says 1500) and which step applied it.", ""]
    (DATA / "PROVENANCE.md").write_text("\n".join(md))
    print(f"{len(files)} files hashed")


if __name__ == "__main__":
    main()
