"""Independent validation of collaborative download hardening."""

import io
import threading

from concurrent.futures import ThreadPoolExecutor

import pytest

from plantvirome.steps import download_db


PAYLOAD = b"PlantVirome synthetic resource\n" * 100

URL = "https://example.invalid/reference.dat"


def test_dl01_successful_download(tmp_path, monkeypatch):

    destination = tmp_path / "resource.dat"

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        lambda *args, **kwargs: io.BytesIO(PAYLOAD),
    )

    download_db.fetch(
        URL,
        destination,
    )

    assert destination.read_bytes() == PAYLOAD

    assert list(tmp_path.iterdir()) == [
        destination
    ]


def test_dl02_timeout_forwarded(tmp_path, monkeypatch):

    observed = []

    def fake_urlopen(url, *, timeout):

        observed.append((
            url,
            timeout,
        ))

        return io.BytesIO(PAYLOAD)

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        fake_urlopen,
    )

    download_db.fetch(
        URL,
        tmp_path / "resource.dat",
        timeout=17,
    )

    assert observed == [
        (URL, 17)
    ]


def test_dl03_existing_file_not_downloaded(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    destination.write_bytes(PAYLOAD)

    def unexpected_download(*args, **kwargs):

        pytest.fail(
            "Existing file downloaded again"
        )

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        unexpected_download,
    )

    download_db.fetch(
        URL,
        destination,
    )

    assert destination.read_bytes() == PAYLOAD


def test_dl04_timeout_no_publication(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    def failed_urlopen(*args, **kwargs):

        raise TimeoutError(
            "Synthetic network timeout"
        )

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        failed_urlopen,
    )

    with pytest.raises(TimeoutError):

        download_db.fetch(
            URL,
            destination,
        )

    assert not destination.exists()

    assert list(tmp_path.iterdir()) == []


def test_dl05_interrupted_copy_cleanup(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        lambda *args, **kwargs: io.BytesIO(PAYLOAD),
    )

    def interrupted_copy(source, target, length):

        target.write(
            PAYLOAD[:50]
        )

        raise OSError(
            "Synthetic copy failure"
        )

    monkeypatch.setattr(
        download_db.shutil,
        "copyfileobj",
        interrupted_copy,
    )

    with pytest.raises(OSError):

        download_db.fetch(
            URL,
            destination,
        )

    assert not destination.exists()

    assert list(tmp_path.iterdir()) == []


def test_dl06_no_partial_publication(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    observations = []

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        lambda *args, **kwargs: io.BytesIO(PAYLOAD),
    )

    def observed_copy(source, target, length):

        first = source.read(100)

        target.write(first)

        target.flush()

        observations.append(
            destination.exists()
        )

        target.write(
            source.read()
        )

    monkeypatch.setattr(
        download_db.shutil,
        "copyfileobj",
        observed_copy,
    )

    download_db.fetch(
        URL,
        destination,
    )

    assert observations == [False]

    assert destination.read_bytes() == PAYLOAD


def test_dl07_concurrent_staging_isolation(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    barrier = threading.Barrier(
        2,
        timeout=10,
    )

    lock = threading.Lock()

    staging_paths = []

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        lambda *args, **kwargs: io.BytesIO(PAYLOAD),
    )

    original_copy = (
        download_db.shutil.copyfileobj
    )

    def concurrent_copy(source, target, length):

        with lock:

            staging_paths.append(
                target.name
            )

        barrier.wait()

        original_copy(
            source,
            target,
            length,
        )

    monkeypatch.setattr(
        download_db.shutil,
        "copyfileobj",
        concurrent_copy,
    )

    with ThreadPoolExecutor(
        max_workers=2
    ) as executor:

        futures = [
            executor.submit(
                download_db.fetch,
                URL,
                destination,
            )
            for _ in range(2)
        ]

        for future in futures:

            future.result(
                timeout=20
            )

    assert len(staging_paths) == 2

    assert len(set(staging_paths)) == 2

    assert destination.read_bytes() == PAYLOAD

    assert list(tmp_path.iterdir()) == [
        destination
    ]


def test_dl08_retry_after_failure(
    tmp_path,
    monkeypatch,
):

    destination = tmp_path / "resource.dat"

    attempts = []

    def fake_urlopen(*args, **kwargs):

        attempts.append(1)

        if len(attempts) == 1:

            raise TimeoutError(
                "First attempt interrupted"
            )

        return io.BytesIO(PAYLOAD)

    monkeypatch.setattr(
        download_db.urllib.request,
        "urlopen",
        fake_urlopen,
    )

    with pytest.raises(TimeoutError):

        download_db.fetch(
            URL,
            destination,
        )

    assert not destination.exists()

    download_db.fetch(
        URL,
        destination,
    )

    assert len(attempts) == 2

    assert destination.read_bytes() == PAYLOAD
