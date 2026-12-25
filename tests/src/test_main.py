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


def test_create_argument_dict_keeps_the_genome_of_each_row():
    urls = {"gggenome": "url1", "goldenpath": "url2"}
    for genome in ("mm39", "hg38"):
        args = {"sample": "s", "control": "c", "allele": "a", "name": "n", "genome": genome}
        assert main.create_argument_dict(args, urls, is_control=False)["genome"] == genome
