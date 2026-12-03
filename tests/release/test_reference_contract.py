"""The contract between this package and a published VDJdb release.

A different tier from ``tests/unit`` because it takes a different INPUT, not because it is
slower: it runs only against a real frozen release archive, named by
``VDJMATCH_REFERENCE_ZIP``. The unit suite builds its own small archives and so can only
check that the loader is self-consistent; it cannot notice that a basename moved or a
column was renamed in the catalogue, which is the failure that reaches a user first and
reaches us last.

    VDJMATCH_REFERENCE_ZIP=~/path/vdjdb-legacy-2026-11-06.zip pytest tests/release -q

The archive is an immutable published input. Nothing here writes to it and nothing
computed is stored beside it.
"""
import hashlib
import os
import zipfile
from pathlib import Path

import pytest

from vdjmatch.db import schema, vdjdb

ARCHIVE = os.environ.get("VDJMATCH_REFERENCE_ZIP")
pytestmark = [
    pytest.mark.release,
    pytest.mark.skipif(not ARCHIVE, reason="set VDJMATCH_REFERENCE_ZIP to a published release archive"),
]


@pytest.fixture(scope="module")
def archive():
    path = Path(ARCHIVE).expanduser()
    if not path.is_file():
        pytest.skip(f"VDJMATCH_REFERENCE_ZIP does not name a file: {path}")
    return path


def test_the_archive_passes_the_loader_s_own_validation(archive):
    """Zip budget, member safety and a recognised reference table, as a fetch would check."""
    vdjdb._validate_zip(archive)


def test_every_basename_the_loader_looks_up_is_present(archive):
    """``_MEMBER`` is a contract with the release, and it is keyed on basename only.

    The directory prefix inside the archive has never mattered and is not asserted; the
    basenames are, because a rename there is silent until a fetch fails in the field.
    """
    with zipfile.ZipFile(archive) as zf:
        present = vdjdb._archive_members(zf)
    for asset, member in vdjdb._MEMBER.items():
        assert member in present, f"asset {asset!r} wants {member!r}, which this release does not ship"


def test_the_legacy_table_normalizes_to_the_schema_the_package_expects(archive):
    """Load the release the way a fetch does, and hold the column contract it produces."""
    frame = vdjdb._load_archive(archive, "legacy")
    normalized = schema.normalize(frame)
    for column in ("cdr3", "v", "j", "gene", "epitope", "mhc_a", "mhc_b", "mhc_class"):
        assert column in normalized.columns, f"{column} is gone from the normalized reference"
    assert normalized.height > 0


def test_the_release_carries_more_than_one_species_and_both_chains(archive):
    """A release that lost a lane would still load; the paper's lanes would quietly empty."""
    normalized = schema.normalize(vdjdb._load_archive(archive, "legacy"))
    assert set(normalized["gene"].unique()) >= {"TRA", "TRB"}
    assert normalized["species"].n_unique() >= 2 if "species" in normalized.columns else True


def test_the_digest_is_recorded_when_one_is_declared(archive):
    """If the caller pinned a digest, it is the bytes on disk, not a near-enough archive."""
    expected = os.environ.get("VDJMATCH_REFERENCE_SHA256")
    if not expected:
        pytest.skip("set VDJMATCH_REFERENCE_SHA256 to assert the exact archive")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest == expected.lower()
