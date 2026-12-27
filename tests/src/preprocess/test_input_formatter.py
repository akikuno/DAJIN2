from __future__ import annotations

import pytest

from DAJIN2.core.preprocess.infrastructure import input_formatter


@pytest.mark.parametrize("control", ["../../../../outside/control", "./data/control"])
def test_no_directory_is_created_from_the_path_of_control(tmp_path, monkeypatch, control):
    work = tmp_path / "a" / "b"
    work.mkdir(parents=True)
    monkeypatch.chdir(work)
    path_allele = work / "allele.fa"
    path_allele.write_text(">control\nACGT\n")

    arguments = {"name": "test", "sample": "sample", "control": control, "allele": str(path_allele), "threads": 1}
    args = input_formatter.format_inputs(arguments)

    assert args.control_name == "control"
    created = {path.relative_to(tmp_path).as_posix() for path in tmp_path.rglob("*") if path.is_dir()}
    root = "a/b/DAJIN_Results"
    assert created == {"a", "a/b", root, f"{root}/.tempdir", f"{root}/.tempdir/test", f"{root}/.tempdir/test/cache"}
