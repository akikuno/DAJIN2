from __future__ import annotations

import pytest

from src.DAJIN2 import main


###########################################################
# validate_columns
###########################################################
def test_validate_columns_all_required_present():
    columns = {"sample", "control", "allele", "name"}
    # No error should be raised
    main.validate_headers_of_batch_file(columns, "test_filepath")


def test_validate_columns_missing_required():
    columns = {"sample", "control", "allele"}
    with pytest.raises(
        ValueError, match='test_filepath must contain "sample", "control", "allele" and "name" in the header'
    ):
        main.validate_headers_of_batch_file(columns, "test_filepath")


def test_validate_columns_extra_not_accepted():
    columns = {"sample", "control", "allele", "name", "extra_column"}
    with pytest.raises(
        ValueError,
        match='Accepted header names of test_filepath are "sample", "control", "allele", "name", "genome", "genome_coordinate", or "bed".',
    ):
        main.validate_headers_of_batch_file(columns, "test_filepath")


def test_execute_batch_mode_rejects_empty_required_values(tmp_path):
    path_batch = tmp_path / "batch.csv"
    path_batch.write_text("sample,control,allele,name\ns1,c,a,n1\ns2,  ,a,n2\n")

    with pytest.raises(ValueError, match="control"):
        main.execute_batch_mode({"file": str(path_batch)})


def test_batch_file_without_samples_is_explained(tmp_path):
    path_batch = tmp_path / "batch.csv"
    path_batch.write_text("sample,control,allele,name\n")
    with pytest.raises(ValueError, match="contains no samples"):
        main.execute_batch_mode({"file": str(path_batch)})


def test_outputs_of_failed_samples_are_discarded(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    tempdir = tmp_path / "DAJIN_Results" / ".tempdir" / "n"
    for sample in ("a-1", "b"):
        (tempdir / "report" / "BAM" / sample).mkdir(parents=True)
        (tempdir / "result").mkdir(exist_ok=True)
        (tempdir / "result" / f"{sample}.jsonl").touch()
    main.discard_outputs("n", "data/a 1")
    main.discard_outputs("not_started", "data/a 1")
    assert [path.name for path in (tempdir / "result").iterdir()] == ["b.jsonl"]
    assert [path.name for path in (tempdir / "report" / "BAM").iterdir()] == ["b"]


def test_create_argument_dict_keeps_the_genome_of_each_row():
    urls = {"gggenome": "url1", "goldenpath": "url2"}
    for genome in ("mm39", "hg38"):
        args = {"sample": "s", "control": "c", "allele": "a", "name": "n", "genome": genome}
        assert main.create_argument_dict(args, urls, is_control=False)["genome"] == genome


@pytest.mark.parametrize(
    "failures, expected_samples, expected_reports",
    [
        ({"ctrl": ["ctrl"]}, "n1: A .control: ctrl.\nn1: B .control: ctrl.", [("n2", ["C"])]),
        ({"sample": ["A"]}, "n1: A$", [("n1", ["B"]), ("n2", ["C"])]),
        ({}, None, [("n1", ["A", "B"]), ("n2", ["C"])]),
    ],
)
def test_batch_mode_notifies_failed_samples_after_analyzing_the_others(
    tmp_path, monkeypatch, failures, expected_samples, expected_reports
):
    reports = []

    def get_results(name: str) -> list[str]:
        return [path.stem for path in (tmp_path / "DAJIN_Results" / ".tempdir" / name / "result").glob("*.jsonl")]

    def run(function, contents, *args, **kwargs):
        failed = failures.get("ctrl" if function is main.core.execute_control else "sample", [])
        failed = [content["sample"] for content in contents if content["sample"] in failed]
        for content in contents:
            path_result = tmp_path / "DAJIN_Results" / ".tempdir" / content["name"] / "result"
            if function is main.core.execute_control and failed:
                continue  # A control can fail before the directories are created
            path_result.mkdir(parents=True, exist_ok=True)
            # A sample can fail after its result is saved
            if function is main.core.execute_sample:
                (path_result / f"{content['sample']}.jsonl").touch()
        return failed

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(main.input_validator, "validate_files", lambda *args: None)
    monkeypatch.setattr(main.multiprocess, "run", run)
    monkeypatch.setattr(
        main, "generate_report", lambda name, logger: reports.append((name, sorted(get_results(name))))
    )
    (tmp_path / "batch.csv").write_text("sample,control,allele,name\nA,ctrl,a,n1\nB,ctrl,a,n1\nC,ctrl2,a,n2\n")
    arguments = {"file": "batch.csv", "threads": 1, "debug": False, "no_filter": False}

    if expected_samples:
        with pytest.raises(RuntimeError, match=expected_samples):
            main.execute_batch_mode(arguments)
    else:
        main.execute_batch_mode(arguments)
    assert reports == expected_reports
    assert not list((tmp_path / "DAJIN_Results" / ".tempdir").iterdir())
