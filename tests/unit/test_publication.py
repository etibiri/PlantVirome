"""Failure injection for publication, with no external scientific tools."""

import errno
import multiprocessing
import os
import signal
import sys

import pytest

from plantvirome import publication
from plantvirome.publication import run_atomic, staged_directory
from plantvirome.runner import ToolError


def test_commit(tmp_path):
    dest = tmp_path / "result"
    with staged_directory(dest) as attempt:
        run_atomic([sys.executable, "-c", "print('ok')"], stdout=attempt / "data")
        assert not dest.exists()
    assert (dest / "data").read_text() == "ok\n"
    assert not list(tmp_path.glob(".attempt-*"))
    assert not list(dest.glob(".stdout-*"))


def test_nonzero(tmp_path):
    dest = tmp_path / "data"
    with pytest.raises(ToolError, match="rc=7"):
        run_atomic([sys.executable, "-c", "print('partial'); raise SystemExit(7)"], stdout=dest)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("error", [KeyboardInterrupt, RuntimeError])
def test_interruption(tmp_path, error):
    dest = tmp_path / "result"
    with pytest.raises(error):
        with staged_directory(dest) as attempt:
            (attempt / "partial").touch()
            raise error()
    assert not list(tmp_path.iterdir())
    with staged_directory(dest) as attempt:
        assert not list(attempt.iterdir())
    assert dest.is_dir()


@pytest.mark.parametrize("kind", ["empty", "file", "dangling"])
def test_no_clobber(tmp_path, kind):
    dest = tmp_path / "result"
    if kind == "empty":
        dest.mkdir()
    elif kind == "file":
        dest.write_text("original")
    else:
        dest.symlink_to("missing")
    original = dest.lstat()
    with pytest.raises(FileExistsError):
        with staged_directory(dest):
            pytest.fail("Should reject before execution")
    with pytest.raises(FileExistsError):
        run_atomic(["never-execute"], stdout=dest)
    assert dest.lstat() == original


def test_publish_failure(tmp_path, monkeypatch):
    def full(*args):
        raise OSError(errno.ENOSPC, "disk full")

    monkeypatch.setattr(publication.os, "link", full)
    with pytest.raises(OSError) as caught:
        run_atomic([sys.executable, "-c", "print(1)"], stdout=tmp_path / "data")
    assert caught.value.errno == errno.ENOSPC
    assert not list(tmp_path.iterdir())


def test_competing_file(tmp_path, monkeypatch):
    dest = tmp_path / "data"

    def competing(cmd, *, stdout, cwd):
        stdout.write_text("new")
        dest.write_text("winner")

    monkeypatch.setattr(publication, "run", competing)
    with pytest.raises(FileExistsError):
        run_atomic(["fake"], stdout=dest)
    assert dest.read_text() == "winner"


def _kill_attempt(dest):
    with staged_directory(dest) as attempt:
        (attempt / "partial").touch()
        os.kill(os.getpid(), signal.SIGKILL)


def test_killed_attempt_and_retry(tmp_path):
    dest = tmp_path / "result"
    child = multiprocessing.get_context("spawn").Process(
        target=_kill_attempt, args=(dest,)
    )
    child.start()
    child.join(15)
    if child.is_alive():
        child.kill()
        child.join()
        pytest.fail("Child timed out")
    assert child.exitcode == -signal.SIGKILL
    assert not dest.exists()
    (orphan,) = tmp_path.glob(".attempt-*")
    with staged_directory(dest) as attempt:
        (attempt / "complete").touch()
    assert (dest / "complete").exists()
    assert not (dest / "partial").exists()
    assert (orphan / "payload" / "partial").exists()


def _compete(dest, ready, label):
    try:
        with staged_directory(dest) as attempt:
            (attempt / label).touch()
            ready.wait(timeout=10)
    except FileExistsError:
        raise SystemExit(3)


def test_two_processes(tmp_path):
    ctx = multiprocessing.get_context("spawn")
    ready = ctx.Barrier(2)
    dest = tmp_path / "result"
    children = [
        ctx.Process(target=_compete, args=(dest, ready, label))
        for label in ("a", "b")
    ]
    for child in children:
        child.start()
    for child in children:
        child.join(15)
        if child.is_alive():
            child.kill()
            child.join()
    assert sorted(child.exitcode for child in children) == [0, 3]
    winner = "a" if children[0].exitcode == 0 else "b"
    assert list(dest.iterdir()) == [dest / winner]
    assert not list(tmp_path.glob(".attempt-*"))


def test_engine_rollback_and_retry(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from plantvirome.steps import species_global as engine

    dest = tmp_path / "work"
    refs = (SimpleNamespace(accession="placeholder"),)
    marker = object()

    def failure(sequence, references, workdir, threads):
        (workdir / "partial").touch()
        raise ToolError("injected failure")

    def success(sequence, references, workdir, threads):
        assert not list(workdir.iterdir())
        assert not dest.exists()
        (workdir / "finished").touch()
        return marker

    monkeypatch.setattr(engine, "_compare_in_attempt", failure)
    with pytest.raises(ToolError, match="injected failure"):
        engine.compare_global("", refs, dest, 1)
    assert not dest.exists()
    monkeypatch.setattr(engine, "_compare_in_attempt", success)
    assert engine.compare_global("", refs, dest, 1) is marker
    assert (dest / "finished").exists()


def test_directory_publish_failure(tmp_path, monkeypatch):
    from pathlib import Path

    def fail_rename(*args):
        raise OSError(errno.EIO, "injected I/O error")

    dest = tmp_path / "work"
    monkeypatch.setattr(Path, "rename", fail_rename)
    with pytest.raises(OSError) as caught:
        with staged_directory(dest) as attempt:
            (attempt / "part").touch()
    assert caught.value.errno == errno.EIO
    assert not dest.exists()
    assert not list(tmp_path.glob(".attempt-*"))
