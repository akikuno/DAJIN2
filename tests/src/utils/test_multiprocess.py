from __future__ import annotations

import logging
import os
import queue
import tempfile
from multiprocessing import Queue

import pytest

from src.DAJIN2.utils import multiprocess

###########################################################
# generate_chunks
###########################################################


def test_generate_chunks():
    # Basic test to check if it chunks correctly
    iterable = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    chunk_size = 3
    result = list(multiprocess.generate_chunks(iterable, chunk_size))
    assert result == [(1, 2, 3), (4, 5, 6), (7, 8, 9), (10,)]


def test_generate_chunks_larger():
    # Chunk size larger than iterable
    iterable = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    chunk_size = 20
    result = list(multiprocess.generate_chunks(iterable, chunk_size))
    assert result == [(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)]


def test_generate_chunks_empty():
    # Empty iterable
    iterable = []
    chunk_size = 3
    result = list(multiprocess.generate_chunks(iterable, chunk_size))
    assert result == []


def test_generate_chunks_one():
    # Chunk size of 1
    iterable = [1, 2, 3, 4, 5]
    chunk_size = 1
    result = list(multiprocess.generate_chunks(iterable, chunk_size))
    assert result == [(1,), (2,), (3,), (4,), (5,)]


###########################################################
# target
###########################################################


def sample_function(arg: dict) -> None:
    """Sample function to demonstrate how the `run` function works."""
    if "error" in arg["sample"]:
        raise ValueError("Sample error!")


def test_target_without_exception():
    queue = Queue()
    multiprocess.target(sample_function, {"sample": "normal"}, queue)
    assert queue.empty()  # Queue should be empty if no error


def test_target_with_exception():
    queue = Queue()
    with pytest.raises(ValueError):
        multiprocess.target(sample_function, {"sample": "error"}, queue)

    error_message = queue.get()
    assert "Sample error!" in error_message
    assert "An unexpected error occurred at error" in error_message


###########################################################
# run_multiprocess
###########################################################


def test_run_without_exception(caplog):
    arguments = [{"sample": "normal1"}, {"sample": "normal2"}]
    multiprocess.run(sample_function, arguments, num_workers=2)
    assert "An unexpected error occurred" not in caplog.text


def test_run_with_exception(caplog):
    arguments = [{"sample": "normal1"}, {"sample": "error"}]
    multiprocess.run(sample_function, arguments, num_workers=2)
    assert "Sample error!" in caplog.text


def test_run_reports_all_failed_samples(caplog):
    arguments = [{"sample": "error1"}, {"sample": "error2"}, {"sample": "normal"}, {"sample": "error3"}]
    assert multiprocess.run(sample_function, arguments, num_workers=2) == ["error1", "error2", "error3"]
    for i in range(1, 4):
        assert f"An unexpected error occurred at error{i}\nTraceback" in caplog.text


def kill_itself(arg: dict) -> None:
    os._exit(137 if arg["sample"] == "killed" else 0)


def test_run_reports_processes_stopped_without_error_messages(caplog):
    assert multiprocess.run(kill_itself, [{"sample": "killed"}, {"sample": "normal"}], num_workers=2) == ["killed"]
    assert "An unexpected error occurred at killed" in caplog.text
    assert "exit code 137" in caplog.text


def write_value_to_file(args: dict) -> None:
    """
    Writes the given value to the specified file and sets up logging.
    """
    value = args["value"]
    file_path = args["path"]

    with open(file_path, "a") as f:
        f.write(str(value) + "\n")


def write_log_message(args: dict) -> None:
    logger = logging.getLogger(__name__)
    logger.info(f"{args['sample']} is now processing...")


@pytest.mark.slow
def test_multiprocessing_execution():
    """
    Test if the function `write_value_to_file` can be executed in parallel using multiple processes.
    """
    # Create a temporary file to store the values
    with tempfile.NamedTemporaryFile(delete=True) as temp_file:
        file_path = temp_file.name

        # Prepare arguments for parallel execution
        values_to_write = [{"value": i, "path": file_path, "sample": "test"} for i in range(1, 11)]

        # Execute the function in parallel using 3 worker processes
        multiprocess.run(write_value_to_file, values_to_write, num_workers=3)

        # Verify if all values are written correctly
        with open(file_path) as f:
            written_values = set(map(int, map(str.strip, f.readlines())))

        assert written_values == set(range(1, 11))


def test_run_forwards_child_logs_to_progress_queue():
    progress_queue = queue.Queue()
    arguments = [{"sample": "normal1"}]

    multiprocess.run(write_log_message, arguments, num_workers=1, progress_queue=progress_queue)

    updates = []
    while not progress_queue.empty():
        updates.append(progress_queue.get_nowait())

    assert any(
        update.get("status") == "log" and "normal1 is now processing..." in update.get("message", "")
        for update in updates
    )
