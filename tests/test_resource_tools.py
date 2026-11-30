import gzip
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from core import registry
from tools.alphamissense.run import _select_prediction
from tools._resource_common import iter_tabix_rows, read_vcf_records


def test_resource_tools_are_discovered_without_registry_edits():
    tools = registry.load_all("tools")

    assert {"cadd", "alphamissense", "dbscsnv"} <= set(tools)
    assert registry.check(tools) == []


def test_read_vcf_records_preserves_variation_id_and_no_alt(tmp_path):
    vcf = tmp_path / "input.vcf.gz"
    content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr22\t100\t7654321\tA\tG\t.\tPASS\t.\n"
        "chr22\t200\t7654322\tC\t.\t.\t.\t.\n"
    )
    with gzip.open(vcf, "wt", encoding="utf-8") as handle:
        handle.write(content)

    records = read_vcf_records(vcf)

    assert records == [
        {
            "VariationID": "7654321",
            "chrom": "chr22",
            "pos": "100",
            "ref": "A",
            "alt": "G",
        },
        {
            "VariationID": "7654322",
            "chrom": "chr22",
            "pos": "200",
            "ref": "C",
            "alt": ".",
        },
    ]


def test_alphamissense_selects_highest_score_with_stable_tie_break():
    predictions = [
        {
            "transcript_id": "ENST2",
            "protein_variant": "A2V",
            "am_pathogenicity": "0.91",
            "am_class": "likely_pathogenic",
        },
        {
            "transcript_id": "ENST1",
            "protein_variant": "A1V",
            "am_pathogenicity": "0.91",
            "am_class": "likely_pathogenic",
        },
        {
            "transcript_id": "ENST3",
            "protein_variant": "A3V",
            "am_pathogenicity": "0.44",
            "am_class": "ambiguous",
        },
    ]

    selected = _select_prediction(predictions)

    assert selected["transcript_id"] == "ENST1"
    assert selected["am_pathogenicity"] == "0.91"


def test_iter_tabix_rows_queries_only_requested_positions(tmp_path, monkeypatch):
    tabix = shutil.which("tabix")
    bgzip = shutil.which("bgzip")
    if tabix is None or bgzip is None:
        pytest.skip("tabix and bgzip are required for indexed-resource tests")
    monkeypatch.setenv(
        "PATH",
        os.pathsep.join(
            [str(Path(tabix).parent), str(Path(bgzip).parent), os.environ["PATH"]]
        ),
    )

    source = tmp_path / "scores.tsv"
    source.write_text(
        "#Chrom\tPos\tRef\tAlt\tScore\n"
        "22\t100\tA\tG\t0.75\n"
        "22\t200\tC\tT\t0.25\n",
        encoding="utf-8",
    )
    resource = tmp_path / "scores.tsv.gz"
    with resource.open("wb") as output:
        subprocess.run([bgzip, "-c", str(source)], stdout=output, check=True)
    subprocess.run(
        [tabix, "-f", "-s", "1", "-b", "2", "-e", "2", "-c", "#", str(resource)],
        check=True,
    )

    rows = list(iter_tabix_rows(resource, [("22", 100)]))

    assert rows == [["22", "100", "A", "G", "0.75"]]
