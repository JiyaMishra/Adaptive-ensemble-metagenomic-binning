import pandas as pd
import pytest

from src.binning.parsers import (BinnerOutputError, build_assignment_table, parse_bin_directory,
                                 parse_vamb_clusters, read_fasta_ids)


def _fa(path, ids):
    path.write_text("".join(f">{i} extra\nACGT\n" for i in ids))


def test_parse_bin_directory(tmp_path):
    _fa(tmp_path / "bin.1.fa", ["a", "b"]); _fa(tmp_path / "bin.2.fa", ["c"])
    df = parse_bin_directory(tmp_path, "bin*.fa", r"^bin\.")
    assert dict(zip(df.contig_id, df.bin)) == {"a": "1", "b": "1", "c": "2"}


def test_parse_errors(tmp_path):
    with pytest.raises(BinnerOutputError, match="no bin files"):
        parse_bin_directory(tmp_path, "*.fa")
    _fa(tmp_path / "bin.1.fa", ["a"]); _fa(tmp_path / "bin.2.fa", ["a"])
    with pytest.raises(BinnerOutputError, match="more than one bin"):
        parse_bin_directory(tmp_path, "bin*.fa")
    with pytest.raises(BinnerOutputError, match="not found"):
        parse_vamb_clusters(tmp_path / "nope.tsv")
    (tmp_path / "v.tsv").write_text("clustername\tcontigname\nx\ta\nx\ta\n")
    with pytest.raises(BinnerOutputError, match="more than one"):
        parse_vamb_clusters(tmp_path / "v.tsv")


def test_build_table_keeps_all_contigs_and_rejects_foreign(tmp_path):
    (tmp_path / "v.tsv").write_text("clustername\tcontigname\nx\ta\ny\tb\n")
    v = parse_vamb_clusters(tmp_path / "v.tsv")
    m = pd.DataFrame({"contig_id": ["a"], "bin": ["1"]}); x = pd.DataFrame({"contig_id": [], "bin": []})
    t = build_assignment_table(["a", "b", "c"], m, x, v)
    assert list(t.contig_id) == ["a", "b", "c"] and t.maxbin_bin.isna().all() and t.vamb_bin.notna().sum() == 2
    with pytest.raises(BinnerOutputError, match="not in the assembly"):
        build_assignment_table(["a"], pd.DataFrame({"contig_id": ["zzz"], "bin": ["1"]}), x, v.iloc[:0])


def test_read_fasta_ids(tmp_path):
    _fa(tmp_path / "x.fa", ["k1", "k2"])
    assert read_fasta_ids(tmp_path / "x.fa") == ["k1", "k2"]


def test_unbinned_files_are_not_bins(tmp_path):
    _fa(tmp_path / "bin.1.fa", ["a"]); _fa(tmp_path / "bin.unbinned.fa", ["b", "c"])
    _fa(tmp_path / "bin.lowDepth.fa", ["d"]); _fa(tmp_path / "bin.tooShort.fa", ["e"])
    df = parse_bin_directory(tmp_path, "bin*.fa", r"^bin\.")
    assert list(df.contig_id) == ["a"]


def test_min_bin_size_filter_is_tool_agnostic_and_keeps_contigs():
    from src.binning.parsers import apply_min_bin_size
    t = pd.DataFrame({"contig_id": ["a", "b", "c", "d"], "metabat_bin": ["1", "1", "2", None],
                      "maxbin_bin": ["x", "y", "y", "y"], "vamb_bin": [None] * 4})
    L = {"a": 100, "b": 100, "c": 50, "d": 400}
    out = apply_min_bin_size(t, L, 150)
    assert list(out.contig_id) == list("abcd")                 # nothing dropped
    assert out.metabat_bin.tolist()[:2] == ["1", "1"] and pd.isna(out.metabat_bin[2])   # bin 2 = 50 bp < 150
    assert pd.isna(out.maxbin_bin[0]) and out.maxbin_bin[1] == "y"                      # x=100 removed, y=550 kept
    with pytest.raises(ValueError):
        apply_min_bin_size(t, L, -1)
    with pytest.raises(BinnerOutputError):
        apply_min_bin_size(t, {"a": 1}, 10)
