from __future__ import annotations

import io
import logging
import queue
import subprocess
import threading

import pytest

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


def test_normalize_project_name_removes_unsafe_characters():
    assert gui.normalize_project_name("project name!!") == "project_name"


def test_normalize_project_name_raises_error_for_empty_name():
    with pytest.raises(ValueError, match="Project name must include"):
        gui.normalize_project_name("%%%")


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
