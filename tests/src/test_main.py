from __future__ import annotations

import logging

import pytest

from src.DAJIN2 import main


def test_report_logs_absolute_result_path(tmp_path, monkeypatch, caplog):
    workdir = tmp_path / "experiment directory"
    workdir.mkdir()
    monkeypatch.chdir(workdir)
    monkeypatch.setattr(main.report_generator, "report", lambda name: None)
    with caplog.at_level(logging.INFO):
        main.generate_report("sample1", logging.getLogger(__name__))
    expected = workdir.resolve() / "DAJIN_Results" / "sample1"
    assert f"Open {expected} to see the report." in caplog.text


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


###########################################################
# Output directories
###########################################################


def _make_directories(tmp_path) -> list:
    paths = [
        tmp_path / "outside",
        tmp_path / "DAJIN_Results" / "other",
        tmp_path / "DAJIN_Results" / ".tempdir" / "other",
    ]
    for path in paths:
        path.mkdir(parents=True)
        (path / "data.txt").write_text("data")
    return paths


@pytest.mark.parametrize("name", ["../outside", "ABSOLUTE", ".", "..", ".tempdir"])
@pytest.mark.parametrize("mode", ["single", "batch"])
def test_directories_are_not_deleted_by_unsafe_names(tmp_path, monkeypatch, mode, name):
    monkeypatch.chdir(tmp_path)
    paths = _make_directories(tmp_path)
    name = str(tmp_path / "outside") if name == "ABSOLUTE" else name
    # Files are regarded as valid so that only the name can stop the analysis
    monkeypatch.setattr(main.input_validator, "validate_files", lambda *args: None)

    with pytest.raises(ValueError, match="Invalid name"):
        if mode == "single":
            main.execute_single_mode({"sample": "s", "control": "c", "allele": "a", "name": name, "debug": False})
        else:
            # The first record is valid, but nothing must be deleted before all the names are validated
            (tmp_path / "batch.csv").write_text(f"sample,control,allele,name\ns,c,a,other\ns,c,a,{name}\n")
            main.execute_batch_mode({"file": "batch.csv", "threads": 1, "debug": False, "no_filter": False})

    assert all((path / "data.txt").exists() for path in paths)


def test_remove_previous_results_removes_only_the_given_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    paths = _make_directories(tmp_path)
    for path in (tmp_path / "DAJIN_Results" / "target", tmp_path / "DAJIN_Results" / ".tempdir" / "target"):
        path.mkdir()

    main.remove_previous_results("target")

    assert not (tmp_path / "DAJIN_Results" / "target").exists()
    assert not (tmp_path / "DAJIN_Results" / ".tempdir" / "target").exists()
    assert all((path / "data.txt").exists() for path in paths)


def test_batch_mode_deletes_nothing_when_output_directories_overlap(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    paths = _make_directories(tmp_path)
    (tmp_path / "batch.csv").write_text("sample,control,allele,name\ns,c,a,other\ns,c,a,other/\n")

    with pytest.raises(ValueError, match="same output directory"):
        main.execute_batch_mode({"file": "batch.csv", "threads": 1, "debug": False, "no_filter": False})

    assert all((path / "data.txt").exists() for path in paths)


@pytest.mark.parametrize("invalid", ["sample", "allele", "bed", "bed_columns", "bed_strand", "same_directory"])
@pytest.mark.parametrize("mode", ["single", "batch"])
def test_previous_results_are_kept_when_inputs_are_invalid(tmp_path, monkeypatch, mode, invalid):
    monkeypatch.chdir(tmp_path)
    paths = _make_directories(tmp_path)
    (tmp_path / "reads").mkdir()
    (tmp_path / "reads" / "reads.fa").write_text(">read\nACGT\n")
    (tmp_path / "allele.fa").write_text(">control\nACGT\n")
    (tmp_path / "copy").mkdir()
    (tmp_path / "copy" / "reads").symlink_to(tmp_path / "reads")
    (tmp_path / "control").mkdir()
    (tmp_path / "control" / "reads.fa").write_text(">read\nACGT\n")
    (tmp_path / "region.bed").write_text("chr1\t0\t4\tmm39\t1000\t+\n")
    (tmp_path / "bed_columns.bed").write_text("chr1\t0\t4\n")
    (tmp_path / "bed_strand.bed").write_text("chr1\t0\t4\tmm39\t1000\t?\n")
    inputs = {"sample": "reads", "allele": "allele.fa", "bed": "region.bed", "control": "control"}
    if invalid.startswith("bed_"):
        inputs["bed"] = f"{invalid}.bed"
    elif invalid == "same_directory":
        inputs["control"] = "copy/reads"
    else:
        inputs[invalid] = f"missing.{invalid}"

    with pytest.raises((FileNotFoundError, ValueError, main.bed_handler.BEDError)):
        if mode == "single":
            arguments = {"control": inputs["control"], "name": "other", "debug": False, "genome": "", "threads": 1}
            arguments |= {"sample": inputs["sample"], "allele": inputs["allele"], "genome_coordinate": inputs["bed"]}
            main.execute_single_mode(arguments)
        else:
            row = f"{inputs['sample']},{inputs['control']},{inputs['allele']},other,{inputs['bed']}"
            (tmp_path / "batch.csv").write_text(f"sample,control,allele,name,bed\n{row}\n")
            main.execute_batch_mode({"file": "batch.csv", "threads": 1, "debug": False, "no_filter": False})

    assert all((path / "data.txt").exists() for path in paths)


def _run_batch_without_analysis(tmp_path, monkeypatch, rows: list[str]) -> list[tuple[str, str]]:
    """Return the pairs of (sample, control) to be analyzed."""
    jobs = []
    monkeypatch.setattr(main.input_validator, "validate_files", lambda *args: None)
    monkeypatch.setattr(main.input_validator, "get_available_servers", dict)
    monkeypatch.setattr(
        main.multiprocess, "run", lambda function, contents, *args, **kwargs: jobs.extend(contents) or []
    )
    monkeypatch.setattr(main, "generate_report", lambda name, logger: (tmp_path / "DAJIN_Results" / name).mkdir())
    monkeypatch.setattr(main, "remove_temporary_directory", lambda name: None)
    (tmp_path / "DAJIN_Results").mkdir()
    (tmp_path / "batch.csv").write_text("\n".join(["sample,control,allele,name,genome,bed", *rows]) + "\n")
    main.execute_batch_mode({"file": "batch.csv", "threads": 1, "debug": False, "no_filter": False})
    return [(job["sample"], job["control"]) for job in jobs]


def test_paths_are_unified_without_changing_their_destinations(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rows = ["current/../A,ctrl,a,n,,", "reads,ctrl,a,n,,", "./reads/,./ctrl,a,n,,"]
    jobs = _run_batch_without_analysis(tmp_path, monkeypatch, rows)
    # `current` can be a symbolic link, so that "current/../A" is not always "A"
    assert sorted(jobs) == [("ctrl", "ctrl"), ("current/../A", "ctrl"), ("reads", "ctrl")]


def test_different_genome_coordinates_for_the_same_name_are_rejected(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "left.bed").write_text("chr1\t0\t4\tmm39\t1000\t+\n")
    (tmp_path / "right.bed").write_text("chr2\t0\t4\tmm39\t1000\t+\n")
    for i, (first, second) in enumerate([(",left.bed", ",right.bed"), ("mm39,", "hg38,"), ("mm39,", ",")]):
        directory = tmp_path / str(i)
        directory.mkdir()
        monkeypatch.chdir(directory)
        for bed in ("left.bed", "right.bed"):
            (directory / bed).symlink_to(tmp_path / bed)
        with pytest.raises(ValueError, match="Different genome coordinates"):
            _run_batch_without_analysis(directory, monkeypatch, [f"A,ctrl,a,n,{first}", f"B,ctrl,a,n,{second}"])


def test_the_same_genome_coordinates_are_accepted(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "left.bed").write_text("chr1\t0\t4\tmm39\t1000\t+\n")
    jobs = _run_batch_without_analysis(tmp_path, monkeypatch, ["A,ctrl,a,n,,left.bed", "B,ctrl,a,n,,left.bed"])
    assert sorted(jobs) == [("A", "ctrl"), ("B", "ctrl"), ("ctrl", "ctrl")]


def test_control_is_analyzed_once_when_notations_of_bed_files_are_different(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for bed in ("left.bed", "copy.bed"):
        (tmp_path / bed).write_text("chr1\t0\t4\tmm39\t1000\t+\n")
    rows = ["A,ctrl,a,n,,left.bed", "B,ctrl,a,n,,./left.bed", "C,ctrl,a,n,,copy.bed", "D,ctrl2,a,n,mm39,left.bed"]
    jobs = _run_batch_without_analysis(tmp_path, monkeypatch, rows)
    # Analyzing the same control in parallel would write the same intermediate files at the same time
    assert [sample for sample, _ in jobs] == ["ctrl", "ctrl2", "A", "B", "C", "D"]
