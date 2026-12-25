from __future__ import annotations

import io
import logging
import queue
import subprocess
import threading

import pytest
from werkzeug.datastructures import FileStorage

from src.DAJIN2 import gui


def test_build_completion_message_with_result_path():
    message = gui.build_completion_message("/tmp/DAJIN_Results")

    assert "analysis results are saved" in message
    assert "/tmp/DAJIN_Results" in message


def test_build_completion_message_for_batch():
    message = gui.build_completion_message("/tmp/DAJIN_Results", is_batch=True)

    assert "batch analysis results are saved" in message
    assert "/tmp/DAJIN_Results" in message


def test_parse_threads_returns_clamped_value():
    assert gui.parse_threads("0") == 1
    assert gui.parse_threads("64") == 32
    assert gui.parse_threads("4") == 4


def test_validate_project_name_returns_the_name_as_entered(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("Study", "Study_", "_Study", "v1.0", " Study "):
        assert gui.validate_project_name(name) == name.strip()


@pytest.mark.parametrize("name", ["", "%%%", "project name", ".Study", "..", "a/b", "../a", "a\nb"])
def test_validate_project_name_rejects_names_instead_of_changing_them(name):
    with pytest.raises(ValueError, match="Project name can contain only"):
        gui.validate_project_name(name)


def test_uploaded_files_with_the_same_saved_name_are_rejected(tmp_path):
    files = [FileStorage(io.BytesIO(name.encode()), filename=name) for name in ("lane 1.fa", "lane_2.fa", "lane_1.fa")]
    with pytest.raises(ValueError, match="same file name"):
        gui.validate_uploaded_file_names(files)

    gui.validate_uploaded_file_names(files[:2])
    assert len(gui.save_uploaded_files_to_directory(files[:2], tmp_path)) == 2
    assert (tmp_path / "lane_1.fa").read_text() == "lane 1.fa"


@pytest.mark.parametrize(
    "filename, expected",
    [
        ("sample.fastq.gz", "sample.fastq.gz"),
        ("試料.fastq", "upload.fastq"),
        ("試料.FASTQ.GZ", "upload.FASTQ.GZ"),
        ("試料1.fq", "1.fq"),
        ("解析.xlsx", "upload.xlsx"),
    ],
)
def test_extensions_of_uploaded_files_are_kept(filename, expected):
    assert gui.convert_to_safe_filename(filename) == expected


def test_too_long_project_name_is_rejected_with_an_explanation(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    response = gui.app.test_client().post("/submit", data={"name": "a" * 300})
    assert response.status_code == 400
    assert "too long" in response.get_json()["error"]


def test_open_browser_uses_webbrowser_outside_wsl(monkeypatch):
    opened_urls = []

    monkeypatch.setattr(gui, "is_wsl_environment", lambda: False)
    monkeypatch.setattr(gui.webbrowser, "open_new", lambda url: opened_urls.append(url))

    gui.open_browser(12345)

    assert opened_urls == ["http://localhost:12345/"]


def test_open_browser_does_not_use_linux_webbrowser_on_wsl(monkeypatch):
    opened_urls = []
    windows_open_calls = []

    monkeypatch.setattr(gui, "is_wsl_environment", lambda: True)
    monkeypatch.setattr(gui, "open_url_in_windows_default_browser", lambda url: windows_open_calls.append(url) or True)
    monkeypatch.setattr(gui.webbrowser, "open_new", lambda url: opened_urls.append(url))

    gui.open_browser(23456)

    assert windows_open_calls == ["http://localhost:23456/"]
    assert opened_urls == []


def test_open_url_in_windows_default_browser_returns_false_on_failure(monkeypatch):
    def raise_file_not_found(*args, **kwargs):
        raise FileNotFoundError

    monkeypatch.setattr(gui.subprocess, "run", raise_file_not_found)

    assert gui.open_url_in_windows_default_browser("http://localhost:34567/") is False


def test_open_url_in_windows_default_browser_uses_cmd_first(monkeypatch):
    executed_commands = []

    def mock_run(command, **kwargs):
        executed_commands.append(command)
        return None

    monkeypatch.setattr(gui.subprocess, "run", mock_run)

    result = gui.open_url_in_windows_default_browser("http://localhost:45678/")

    assert result is True
    assert executed_commands == [["cmd.exe", "/c", "start", "", "http://localhost:45678/"]]


def test_open_url_in_windows_default_browser_falls_back_to_powershell(monkeypatch):
    executed_commands = []

    def mock_run(command, **kwargs):
        executed_commands.append(command)
        if command[0] == "cmd.exe":
            raise subprocess.CalledProcessError(returncode=1, cmd=command)
        return None

    monkeypatch.setattr(gui.subprocess, "run", mock_run)

    result = gui.open_url_in_windows_default_browser("http://localhost:56789/")

    assert result is True
    assert executed_commands == [
        ["cmd.exe", "/c", "start", "", "http://localhost:56789/"],
        ["powershell.exe", "-NoProfile", "-Command", 'Start-Process "http://localhost:56789/"'],
    ]


def test_progress_log_handler_echoes_parent_logs_to_stdout(capsys):
    progress_queue = queue.Queue()
    handler = gui.ProgressLogHandler(progress_queue, echo_to_stdout=True)

    logger = logging.getLogger("DAJIN2.tests.gui")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    logger.addHandler(handler)

    try:
        logger.info("\N{PARTY POPPER} Finished! Open DAJIN_Results/test to see the report.")
    finally:
        logger.removeHandler(handler)
        logger.propagate = True

    update = progress_queue.get_nowait()
    assert update["status"] == "log"
    assert "Finished! Open DAJIN_Results/test to see the report." in update["message"]

    captured = capsys.readouterr()
    assert "Finished! Open DAJIN_Results/test to see the report." in captured.out


def test_only_one_analysis_runs_at_a_time(tmp_path, monkeypatch):
    is_started, can_finish = threading.Event(), threading.Event()

    def analyze(arguments):
        is_started.set()
        can_finish.wait(timeout=30)

    def submit(name="test"):
        files = {
            "sample": (io.BytesIO(b"@r\nA\n+\nI\n"), "sample/a.fastq"),
            "control": (io.BytesIO(b"@r\nA\n+\nI\n"), "control/a.fastq"),
            "allele": (io.BytesIO(b">control\nA\n"), "a.fa"),
        }
        return gui.app.test_client().post("/submit", data={"name": name, **files})

    def wait_for_the_end_of_analysis():
        assert gui.analysis_lock.acquire(timeout=30)
        gui.analysis_lock.release()

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(gui.main, "execute_batch_mode", analyze)

    assert submit(name="").status_code == 400  # A rejected submission does not prevent the next one
    assert submit().status_code == 200
    assert is_started.wait(timeout=30)
    uploaded_files = sorted(tmp_path.rglob("*.fastq"))
    assert len(uploaded_files) == 2

    assert submit().status_code == 409
    assert sorted(tmp_path.rglob("*.fastq")) == uploaded_files

    can_finish.set()
    wait_for_the_end_of_analysis()
    assert submit().status_code == 200
    wait_for_the_end_of_analysis()


###########################################################
# Access control
###########################################################


def test_execute_accepts_connections_only_from_this_computer(monkeypatch):
    served = {}
    monkeypatch.setattr(gui, "serve", lambda app, **kwargs: served.update(kwargs))
    monkeypatch.setattr(gui, "open_browser", lambda port: None)

    gui.execute()

    assert served["host"] == "127.0.0.1"


@pytest.mark.parametrize(
    "path, headers, status",
    [
        ("/", {"Host": "localhost:5000"}, 200),
        ("/", {"Host": "127.0.0.1:5000"}, 200),
        ("/", {"Host": "localhost:5000", "Sec-Fetch-Site": "cross-site"}, 200),
        ("/status/a", {"Host": "localhost:5000", "Sec-Fetch-Site": "same-origin"}, 404),
        ("/status/a", {"Host": "localhost:5000", "Sec-Fetch-Site": "cross-site"}, 403),
        ("/status/a", {"Host": "localhost:5000", "Sec-Fetch-Site": "same-site"}, 403),
        ("/", {"Host": "attacker.example:5000"}, 403),
        ("/", {"Host": "localhost.attacker.example"}, 403),
    ],
)
def test_pages_are_available_only_from_the_gui(path, headers, status):
    assert gui.app.test_client().get(path, headers=headers).status_code == status


@pytest.mark.parametrize("path", ["/submit", "/submit-batch"])
@pytest.mark.parametrize(
    "origin, status",
    [
        (None, 400),
        ("http://localhost:5000", 400),  # 400 means that the request was accepted, but it has no files
        ("http://localhost:5001", 403),
        ("https://attacker.example", 403),
        ("null", 403),
    ],
)
def test_submission_from_other_websites_is_rejected(path, origin, status):
    headers = {"Host": "localhost:5000"} | ({"Origin": origin} if origin else {})
    assert gui.app.test_client().post(path, headers=headers).status_code == status


def test_malformed_host_is_rejected():
    assert gui.is_request_from_gui("[invalid", None, None, "/") is False
