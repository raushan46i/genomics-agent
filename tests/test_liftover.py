from pathlib import Path

import pysam

from tools.liftover import run as liftover


def _write_vcf(path: Path, header: str, records: list[str]) -> None:
    path.write_text(header + "\n" + "\n".join(records) + "\n", encoding="utf-8")


def test_synthetic_liftover_filters_symbolic_and_checks_target_ref(
    tmp_path: Path, monkeypatch
):
    reference = tmp_path / "target.fa"
    reference.write_text(">chr22\n" + "A" * 20 + "\n", encoding="utf-8")
    pysam.faidx(str(reference))

    chain = tmp_path / "tiny.chain"
    chain.write_text(
        "chain 100 chr22 200 + 100 110 chr22 20 + 0 10 1\n10\n",
        encoding="utf-8",
    )
    source = tmp_path / "source.vcf"
    _write_vcf(
        source,
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##contig=<ID=22,length=200>",
                '##INFO=<ID=PR,Number=0,Type=Flag,Description="Provisional reference">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
            ]
        ),
        [
            "22\t101\trs100\tA\tC\t.\tPASS\tPR\tGT\t0/1\t0/0",
            "22\t105\trs101\tA\tG\t.\tPASS\tPR\tGT\t0/1\t0/0",
            "22\t103\trs102\tC\tG\t.\tPASS\tPR\tGT\t0/1\t0/0",
            "22\t107\trs105\tA\tT\t.\tPASS\tPR\tGT\t0/1\t0/0",
            "22\t150\trs103\tT\tC\t.\tPASS\tPR\tGT\t0/1\t0/0",
            "22\t104\trs104\tT\t<CN0>\t.\tPASS\tPR\tGT\t0/1\t0/0",
        ],
    )
    clinvar = tmp_path / "clinvar.vcf"
    _write_vcf(
        clinvar,
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##INFO=<ID=RS,Number=.,Type=String,Description="dbSNP ID">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            ]
        ),
        [
            "chr22\t1\t.\tA\tC\t.\t.\tRS=rs100",
            "chr22\t5\t.\tG\tA\t.\t.\tRS=rs101",
            "chr22\t3\t.\tA\tG\t.\t.\tRS=rs102",
            "chr22\t7\t.\tA\tC\t.\t.\tRS=rs105",
            "chr22\t50\t.\tT\tC\t.\t.\tRS=rs103",
        ],
    )
    monkeypatch.setattr(liftover, "REPO_ROOT", tmp_path)
    config = {
        "input_build": "hg19",
        "input_vcf": str(clinvar),
        "reference_fasta": str(reference),
        "tools": {
            "liftover": {
                "input_vcf": str(source),
                "chain_file": str(chain),
                "crossmap_executable": "CrossMap",
            }
        },
    }

    outputs = liftover.run({}, str(tmp_path / "out"), {"global_cfg": config})

    assert Path(outputs["lifted_vcf"]).is_file()
    assert Path(outputs["lifted_vcf_index"]).is_file()
    with pysam.VariantFile(outputs["lifted_vcf"]) as lifted:
        records = list(lifted)
    assert [(record.contig, record.pos) for record in records] == [
        ("chr22", 1),
        ("chr22", 3),
        ("chr22", 5),
        ("chr22", 7),
    ]
    assert records[1].ref == "A"
    assert records[0].samples["S1"]["GT"] == (0, 1)
    assert all(record.info.get("PR") is True for record in records)

    report = (tmp_path / "reports" / "phase7_liftover.md").read_text(
        encoding="utf-8"
    )
    assert "| Input records | 6 |" in report
    assert "| PR flag records | 6 / 6 |" in report
    assert "| Symbolic structural records dropped before lifting | 1 |" in report
    assert "| Lifted records | 4 |" in report
    assert "| Unmapped records | 1 |" in report
    assert "| REF changed/corrected or strand-flipped by CrossMap | 1 |" in report
    assert "| Lifted records still mismatching the GRCh38 reference | 0 |" in report
    assert "| Before lift: those records sharing position | 0 |" in report
    assert "| After lift: records sharing position, REF, and ALT | 2 |" in report
    assert "| After lift: swapped-allele records at shared positions | 1 |" in report
    assert "| After lift: different-allele records at shared positions | 1 |" in report
