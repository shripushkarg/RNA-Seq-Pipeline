import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from filter_counts import filter_counts  # noqa: E402
from merge_counts import merge  # noqa: E402
from parse_gtf import parse_gtf  # noqa: E402


def write_fc(path, counts):
    rows = "\n".join(f"{g}\tchr1\t1\t9\t+\t9\t{n}" for g, n in counts.items())
    path.write_text(f"# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tx.bam\n{rows}\n")
    return path


def test_merge_aligns_on_gene_not_row_order(tmp_path):
    a = write_fc(tmp_path / "a.txt", {"g1": 1, "g2": 2})
    b = write_fc(tmp_path / "b.txt", {"g2": 20, "g1": 10})
    m = merge([a, b], ["A", "B"])
    assert m.loc["g1"].tolist() == [1, 10]
    assert m.loc["g2"].tolist() == [2, 20]


def test_merge_rejects_different_gene_sets(tmp_path):
    a = write_fc(tmp_path / "a.txt", {"g1": 1})
    b = write_fc(tmp_path / "b.txt", {"g9": 1})
    with pytest.raises(ValueError, match="different gene set"):
        merge([a, b], ["A", "B"])


def test_merge_reads_verse(tmp_path):
    f = tmp_path / "s.exon.txt"
    f.write_text("gene\tcount\ng1\t5\n")
    assert merge([f], ["S"], "verse").loc["g1", "S"] == 5


def test_filter_keeps_genes_expressed_in_only_one_group():
    # The old "non-zero in all 8 samples" rule threw this gene away.
    c = pd.DataFrame({"a1": [0, 1], "a2": [0, 1], "b1": [50, 1], "b2": [60, 1]}, index=["on_off", "low"])
    assert filter_counts(c, 10, 2).index.tolist() == ["on_off"]


def test_filter_rejects_impossible_threshold():
    with pytest.raises(ValueError):
        filter_counts(pd.DataFrame({"a": [1]}), 1, 2)


def test_parse_gtf_handles_comments_and_missing_names():
    lines = [
        "#comment\n",
        'chr1\tx\tgene\t1\t2\t.\t+\t.\tgene_id "G1"; gene_name "Actb";\n',
        'chr1\tx\texon\t1\t2\t.\t+\t.\tgene_id "G1"; gene_name "Actb";\n',
        'chr1\tx\tgene\t1\t2\t.\t+\t.\tgene_id "G2";\n',
    ]
    assert parse_gtf(lines) == {"G1": "Actb", "G2": "G2"}
