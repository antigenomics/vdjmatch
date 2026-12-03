"""The reference a run resolves, and what happens when it may not reach the network.

Two properties a reproduction recipe needs and neither of which held before 3 December
2026: an unpinned run resolves a fixed catalogue rather than whatever was released last,
and a host with no network access fails with the command that stages the cache rather
than with a connection error several frames down.
"""
import json
import os
import zipfile

import pytest

from vdjmatch.db import vdjdb


def test_reference_tag_is_a_pin_and_not_the_package_version():
    """The data tag and the code version are released on different days.

    arda records cold installs failing with HTTP 404 for as long as the two were out of
    step, which is why this constant is its own thing.
    """
    from vdjmatch import __version__

    assert vdjdb.reference_tag() == vdjdb._REFERENCE_TAG
    assert vdjdb.reference_tag() != __version__


def test_the_environment_overrides_the_pin(monkeypatch):
    monkeypatch.setenv("VDJMATCH_REFERENCE_TAG", "2026-06-03")
    assert vdjdb.reference_tag() == "2026-06-03"
    monkeypatch.setenv("VDJMATCH_REFERENCE_TAG", "latest")
    assert vdjdb.reference_tag() == "latest"


def test_fetch_latest_still_means_newest_when_asked(monkeypatch):
    """``pin=None`` keeps its long-standing contract; the default lives at the run layer.

    Changing it here instead broke forty-two tests that encode exactly this, which is the
    evidence that callers rely on it.
    """
    seen = {}

    def release(pin):
        seen["pin"] = pin
        raise RuntimeError("stop before the network")

    monkeypatch.setattr(vdjdb, "_release_json", release)
    for requested, expected in ((None, None), ("latest", None), ("2026-11-06", "2026-11-06")):
        with pytest.raises(RuntimeError, match="stop before the network"):
            vdjdb.fetch_latest(pin=requested)
        assert seen["pin"] == expected


def test_the_run_layer_passes_the_pin(monkeypatch, tmp_path):
    """`vdjmatch update` with no --pin asks for the pinned tag, not for latest."""
    from vdjmatch.cli.__main__ import main

    seen = {}

    def fetch_latest(*, asset, pin, force, cache):
        seen["pin"] = pin
        raise RuntimeError("stop before the network")

    monkeypatch.setattr(vdjdb, "fetch_latest", fetch_latest)
    monkeypatch.setattr("vdjmatch.db.fetch_latest", fetch_latest, raising=False)
    # The CLI turns an exception from a command into argparse's exit 2, so the stop
    # signal arrives as SystemExit; what this test is about is the pin it recorded first.
    with pytest.raises(SystemExit):
        main(["update", "--cache", str(tmp_path)])
    assert seen["pin"] == vdjdb.reference_tag()


# --------------------------------------------------------------------- offline

def test_offline_refusal_names_the_staging_command(monkeypatch, tmp_path):
    monkeypatch.setenv(vdjdb._NO_AUTO_FETCH, "1")

    def never(*args, **kwargs):                      # pragma: no cover - must not run
        raise AssertionError("the network was contacted while fetching was disabled")

    monkeypatch.setattr(vdjdb, "_release_json", never)
    with pytest.raises(RuntimeError) as failure:
        vdjdb.fetch_latest(cache=tmp_path)
    message = str(failure.value)
    assert vdjdb._NO_AUTO_FETCH in message
    assert "vdjmatch update --pin" in message
    assert vdjdb.reference_tag() in message


def staged(cache, tag, role, name="records.tsv"):
    """A published cache entry, written the way fetch_latest publishes one."""
    import hashlib

    url = f"https://example.invalid/{tag}/{role}.zip"
    folder = cache / "github" / hashlib.sha256(url.encode()).hexdigest()[:24]
    folder.mkdir(parents=True)
    archive = folder / "release.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(name, "complex.id\tgene\n1\tTRB\n")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    (folder / "release.json").write_text(json.dumps(
        {"source": "github", "tag": tag, "url": url, "bundle": role, "sha256": digest}))
    return archive


def test_a_staged_cache_is_served_without_the_network(monkeypatch, tmp_path):
    """The switch refuses a fetch, not a cache: the staged-cluster case has to work."""
    archive = staged(tmp_path, "2026-11-06", "primary")
    monkeypatch.setenv(vdjdb._NO_AUTO_FETCH, "1")

    def never(*args, **kwargs):                      # pragma: no cover - must not run
        raise AssertionError("the network was contacted while fetching was disabled")

    monkeypatch.setattr(vdjdb, "_release_json", never)
    monkeypatch.setattr(vdjdb, "_release_checksum", never)
    assert vdjdb.fetch_latest(asset="primary", pin="2026-11-06", cache=tmp_path) == archive


def test_a_staged_cache_for_another_release_is_not_silently_used(monkeypatch, tmp_path):
    """A different tag in the cache is a miss, not a near-enough hit."""
    staged(tmp_path, "2026-06-03", "primary")
    monkeypatch.setenv(vdjdb._NO_AUTO_FETCH, "1")
    with pytest.raises(RuntimeError, match="not in the cache"):
        vdjdb.fetch_latest(asset="primary", pin="2026-11-06", cache=tmp_path)


def test_the_switch_is_off_by_default():
    assert os.environ.get(vdjdb._NO_AUTO_FETCH) in (None, "")
