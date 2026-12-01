import subprocess
from pathlib import Path

from tools.intervar.run import (
    CRITERIA,
    _agreement_statistics,
    _collapse_rows,
    _intervar_env_command,
    _metrics,
    _native_rows,
    _report,
    _run_batch,
    _tier_statistics,
    parse_evidence,
)


def test_intervar_commands_use_the_dedicated_environment():
    command = _intervar_env_command(
        {
            "conda_executable": "/opt/conda/condabin/conda",
            "environment": "intervar_env",
        },
        ["python", "Intervar.py"],
    )

    assert command == [
        "/opt/conda/condabin/conda",
        "run",
        "-n",
        "intervar_env",
        "python",
        "Intervar.py",
    ]


def test_run_batch_passes_absolute_paths_when_invoked_from_install_directory(
    tmp_path: Path, monkeypatch
):
    commands = []

    def fake_run(command, **kwargs):
        commands.append(command)
        if any("convert2annovar.pl" in part for part in command):
            return subprocess.CompletedProcess(
                command, 0, stdout="22\t1\t1\tA\tC\n", stderr=""
            )
        prefix = Path(command[command.index("-o") + 1])
        output = Path(f"{prefix}.hg38_multianno.txt.intervar")
        output.write_text(
            "#Chr\tStart\tEnd\tRef\tAlt\tRef.Gene\tClinvar\t"
            "InterVar and Evidence\tOtherinfo\n"
            f"22\t1\t1\tA\tC\tGENE\t.\t{_evidence()}\tvar-1\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(command, 0, stdout="", stderr="")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("tools.intervar.run.subprocess.run", fake_run)
    selected = [{"VariationID": "var-1", "line": "22\t1\tvar-1\tA\tC\t.\tPASS\t.\n"}]
    params = {
        "conda_executable": "/opt/conda/condabin/conda",
        "environment": "intervar_env",
        "annovar_dir": str(tmp_path / "annovar"),
        "dir": str(tmp_path / "InterVar"),
        "config_file": str(tmp_path / "config.ini"),
        "intervar_db": str(tmp_path / "intervardb"),
        "humandb": str(tmp_path / "humandb"),
    }

    calls, native_count, unmapped_rows, _elapsed = _run_batch(
        "validation", selected, [], Path("relative/output"), params
    )

    assert Path(commands[0][-1]).is_absolute()
    assert Path(commands[1][commands[1].index("-i") + 1]).is_absolute()
    assert Path(commands[1][commands[1].index("-o") + 1]).is_absolute()
    assert set(calls) == {"var-1"}
    assert native_count == 1
    assert unmapped_rows == 0


def _evidence(tier="Pathogenic", pvs1=0, pm1=0):
    arrays = {
        "PS": [0, 0, 0, 0, 0],
        "PM": [pm1, 0, 0, 0, 0, 0, 0],
        "PP": [0, 0, 0, 0, 0, 0],
        "BS": [0, 0, 0, 0, 0],
        "BP": [0, 0, 0, 0, 0, 0, 0, 0],
    }
    return (
        f"InterVar: {tier} PVS1={pvs1} PS={arrays['PS']} PM={arrays['PM']} "
        f"PP={arrays['PP']} BA1=0 BS={arrays['BS']} BP={arrays['BP']}"
    )


def test_intervar_evidence_parser_keeps_criteria_and_normalizes_vus():
    tier, criteria = parse_evidence(_evidence("Uncertain significance", pvs1=1, pm1=1))

    assert tier == "VUS"
    assert set(criteria) == set(CRITERIA)
    assert criteria["PVS1"] == 1
    assert criteria["PM1"] == 1
    assert criteria["PP5"] == 0
    assert criteria["BP6"] == 0


def test_intervar_mapping_uses_otherinfo_and_counts_unmapped_rows(tmp_path: Path):
    output = tmp_path / "calls.intervar"
    output.write_text(
        "#Chr\tStart\tEnd\tRef\tAlt\tRef.Gene\tClinvar\tInterVar and Evidence\tOtherinfo\n"
        f"22\t1\t1\tA\tC\tGENE\tclinvar: Pathogenic\t{_evidence(pvs1=1)}\tvar-1\n"
        f"22\t2\t2\tG\tT\tOTHER\tclinvar: Benign\t{_evidence('Benign')}\tmissing-id\n",
        encoding="utf-8",
    )

    calls, native_count, unmapped_rows = _native_rows(output, {"var-1"})

    assert native_count == 2
    assert unmapped_rows == 1
    assert set(calls) == {"var-1"}
    assert calls["var-1"][0]["PVS1"] == "1"


def test_conflicting_gene_rows_collapse_to_vus_and_union_criteria():
    base = {
        "VariationID": "var-1",
        "tier": "Pathogenic",
        "gene": "GENE1",
        "clinvar_annotation": "",
        "evidence": "pathogenic evidence",
        **{criterion: "0" for criterion in CRITERIA},
    }
    other = {**base, "tier": "Benign", "gene": "GENE2", "PM1": "1"}

    merged = _collapse_rows([base, other])

    assert merged["tier"] == "VUS"
    assert merged["tier_conflict"] == "1"
    assert merged["source_rows"] == "2"
    assert merged["PM1"] == "1"
    assert merged["gene"] == "GENE1|GENE2"


def test_non_vus_metrics_exclude_uncertain_calls():
    rows = [
        {"VariationID": "1", "label": 1, "tier": "Pathogenic"},
        {"VariationID": "2", "label": 0, "tier": "Benign"},
        {"VariationID": "3", "label": 1, "tier": "VUS"},
    ]

    result = _metrics(rows, replicates=100, seed=7)

    assert result["records"] == "3"
    assert result["non_vus_calls"] == "2"
    assert result["accuracy"] == "1.0000"
    assert result["sensitivity"] == "1.0000"
    assert result["specificity"] == "1.0000"


def test_tier_bootstrap_and_three_group_agreement_include_confidence_intervals():
    records = [
        {"VariationID": "1", "label": 1},
        {"VariationID": "2", "label": 0},
        {"VariationID": "3", "label": 1},
    ]
    calls = {
        "1": {"tier": "Pathogenic"},
        "2": {"tier": "Benign"},
        "3": {"tier": "VUS"},
    }

    tiers, vus_share = _tier_statistics(records, calls, replicates=100, seed=3)
    agreement, kappa = _agreement_statistics(
        records, calls, calls, replicates=100, seed=4
    )

    assert next(row for row in tiers if row["tier"] == "Pathogenic")["count"] == "1"
    assert vus_share["vus_share"] == "0.3333"
    assert len(agreement) == 9
    assert kappa["cohen_kappa"] == "1.0000"
    assert kappa["cohen_kappa_ci95"] == "[1.0000, 1.0000]"


def test_comparison_report_contains_circularity_and_metric_sections(tmp_path: Path):
    calls = {
        "1": {"tier": "Pathogenic", **{criterion: "0" for criterion in CRITERIA}},
        "2": {"tier": "Benign", **{criterion: "0" for criterion in CRITERIA}},
    }
    records = [
        {"VariationID": "1", "label": 1, "model_group": "missense"},
        {"VariationID": "2", "label": 0, "model_group": "missense"},
    ]
    timing = {
        "validation_records": "2",
        "validation_seconds": "1",
        "estimated_full_hours": "0.1",
        "comparison_seconds": "1",
        "runtime_limit_hours": "2",
        "run_scope": "all eligible normalized chr22 variants",
        "requested_records": "2",
        "test_labelled_records": "2",
        "strict_labelled_records": "2",
        "unmapped_variation_ids": "0",
    }
    report = tmp_path / "phase6_intervar.md"

    _report(
        report,
        "2.2.2 20210727",
        timing,
        calls,
        native_count=2,
        unmapped_rows=0,
        test_records=records,
        acmg={"1": {"tier": "VUS"}, "2": {"tier": "Benign"}},
        replicates=100,
        seed=11,
    )
    text = report.read_text(encoding="utf-8")

    assert "Non-VUS classification metrics" in text
    assert "Three-group agreement" in text
    assert "Cohen's kappa" in text
    assert "including PS1, PP5 and BP6" in text
