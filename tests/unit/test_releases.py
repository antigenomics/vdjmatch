"""Tiny release contracts: offline formats, identity, joins and atomic bootstrap."""

import hashlib
import io
import json
import multiprocessing
import sys
import zipfile
from pathlib import Path

import polars as pl
import pytest

from vdjmatch import db
from vdjmatch.db import vdjdb
from vdjmatch.db.cache import locked, publish, staging, valid


def rich_tables(directory, parquet=False):
    records = pl.DataFrame(
        {
            "record_id": ["R1", "R2"],
            "antigen_epitope": ["PEP", "PEP"],
            "mhc_a": ["HLA-A*01:01", "HLA-A*02:01"],
            "mhc_class": ["MHCI"] * 2,
            "vdjdb_score": [2, 1],
            "reference_id": ["PMID:1", "PMID:2"],
            "species": ["HomoSapiens"] * 2,
            "method_verification": ["positive", "unknown"],
        }
    )
    chains = pl.DataFrame(
        {
            "record_id": ["R1", "R1", "R2"],
            "gene": ["TRA", "TRB", "TRB"],
            "cdr3": ["CAVF", "CASSF", "CASSF"],
            "v_segm": ["TRAV1", "TRBV1", "TRBV2"],
            "j_segm": ["TRAJ1", "TRBJ1", "TRBJ2"],
            "clonotype_id": ["CT1", "CT2", "CT3"],
            "clone_id": ["CX1", "CX1", ""],
            "cdr3nt_pgen": [0.1, 0.2, 0.3],
        }
    )
    directory.mkdir(parents=True, exist_ok=True)
    for name, frame in {"records": records, "chains": chains}.items():
        if parquet:
            frame.write_parquet(directory / (name + ".parquet"))
        else:
            frame.write_csv(directory / (name + ".tsv"), separator="\t")
    return chains.join(records, on="record_id", how="left")


@pytest.mark.parametrize("parquet", [True, False])
def test_rich_join_preserves_observations_and_metadata(tmp_path, parquet):
    rich_tables(tmp_path, parquet)
    pl.DataFrame(
        {
            "record_id": ["R1", "R1"],
            "evidence_id": ["E1", "E2"],
            "gene": ["TRA", "TRB"],
            "evidence_type": ["structure_native", "independent_study"],
        }
    ).write_csv(tmp_path / "evidence.tsv", separator="\t")
    out = db.load(tmp_path)
    assert out.height == 3
    assert out["complex_id"].to_list() == ["R1", "R1", "0"]
    assert out["v"].to_list() == ["TRAV1", "TRBV1", "TRBV2"]
    assert out["clonotype_id"].to_list() == ["CT1", "CT2", "CT3"]
    assert out["method_verification"].to_list() == ["positive", "positive", "unknown"]
    assert len(out["evidence"][0]) == 2
    assert db.load(tmp_path, paired_only=True).height == 2
    assert db.load(tmp_path, min_score=2, gene="TRB").height == 1


def test_joined_and_split_equivalent(tmp_path):
    joined = rich_tables(tmp_path)
    expected = db.load(tmp_path)
    joined.write_parquet(tmp_path / "vdjdb.parquet")
    observed = db.load(tmp_path)
    assert observed.select(
        "record_id", "gene", "cdr3", "v", "epitope", "complex_id"
    ).equals(expected.select("record_id", "gene", "cdr3", "v", "epitope", "complex_id"))
    assert db.load(tmp_path / "records.tsv").height == 3


def test_schema_registry_and_quoted_tsv(tmp_path):
    rich_tables(tmp_path)
    records = pl.read_csv(tmp_path / "records.tsv", separator="\t").with_columns(
        pl.lit('a\tb\n"c"').alias("comment")
    )
    records.write_csv(tmp_path / "records.tsv", separator="\t")
    registry = {
        "tables": {
            "records": ["record_id", "antigen.epitope"],
            "chains": ["gene", "v.segm"],
        },
        "fields": [
            {"name": "record_id", "ships_as": "record_id"},
            {"name": "antigen.epitope", "ships_as": "antigen_epitope"},
            {"name": "gene", "ships_as": "gene"},
            {"name": "v.segm", "ships_as": "v_segm"},
        ],
    }
    (tmp_path / "vdjdb.schema.json").write_text(json.dumps(registry))
    assert db.load(tmp_path)["comment"][0] == 'a\tb\n"c"'
    registry["tables"]["records"].append("missing")
    (tmp_path / "vdjdb.schema.json").write_text(json.dumps(registry))
    with pytest.raises(ValueError, match="match schema"):
        db.load(tmp_path)


@pytest.mark.parametrize("defect", ["orphan", "duplicate", "missing"])
def test_rich_join_validation(tmp_path, defect):
    rich_tables(tmp_path)
    if defect == "missing":
        (tmp_path / "records.tsv").unlink()
    else:
        table = pl.read_csv(tmp_path / "records.tsv", separator="\t")
        if defect == "duplicate":
            table = pl.concat([table, table.head(1)])
        else:
            table = table.filter(pl.col("record_id") != "R1")
        table.write_csv(tmp_path / "records.tsv", separator="\t")
    with pytest.raises(ValueError):
        db.load(tmp_path)


def airr_tables(directory):
    # Frozen exporter schemas from vdjdb.emit.airr (5f20c32e). Receptor species is absent.
    chains = ('sequence_id', 'sequence', 'rev_comp', 'productive', 'v_call', 'd_call', 'j_call', 'sequence_alignment', 'germline_alignment', 'junction', 'junction_aa', 'v_cigar', 'd_cigar', 'j_cigar', 'locus', 'cdr3_aa', 'cell_id')
    reactivity = ('reactivity_id', 'cell_id', 'ligand_type', 'antigen_type', 'antigen', 'antigen_source_species', 'peptide_sequence_aa', 'mhc_class', 'mhc_allele_1', 'mhc_allele_2', 'reactivity_method', 'reactivity_readout', 'reactivity_value', 'reactivity_unit', 'reactivity_refs')

    def export(frame, columns, name):
        frame.with_columns(pl.lit(None).alias(c) for c in columns if c not in frame.columns).select(
            columns).write_csv(directory / f"vdjdb.{name}.tsv", separator="\t")

    export(pl.DataFrame(
        {
            "sequence_id": ["S1", "S2"],
            "cell_id": ["R1", "R1"],
            "locus": ["TRA", "TRB"],
            "junction_aa": ["CAVF", "CASSF"],
            "cdr3_aa": ["AV", "ASS"],
            "v_call": ["TRAV1", "TRBV1"],
            "j_call": ["TRAJ1", "TRBJ1"],
        }
    ), chains, "rearrangement")
    export(pl.DataFrame(
        {
            "cell_id": ["R1"],
            "reactivity_id": ["R1"],
            "antigen_source_species": ["virus"],
            "peptide_sequence_aa": ["PEP"],
            "mhc_class": ["MHC-I"],
            "mhc_allele_1": ["HLA-A*02:01"],
            "reactivity_value": [3],
            "reactivity_readout": ["confidence"],
            "reactivity_unit": ["vdjdb.score"],
            "reactivity_refs": ["PMID:1"],
        }
    ), reactivity, "reactivity")


def test_airr_uses_junction_and_cell_identity(tmp_path):
    airr_tables(tmp_path)
    out = db.load(tmp_path, asset="airr")
    assert out["cdr3"].to_list() == ["CAVF", "CASSF"]
    assert out["cdr3_aa"].to_list() == ["AV", "ASS"]
    assert out["complex_id"].to_list() == ["R1", "R1"]
    assert out["mhc_class"].to_list() == ["MHCI", "MHCI"]
    assert out["vdjdb_score"].to_list() == [3, 3]
    with pytest.raises(ValueError, match="no receptor species"):
        db.load(tmp_path, species="HomoSapiens")
    chains = pl.read_csv(tmp_path / "vdjdb.rearrangement.tsv", separator="\t").drop(
        "junction_aa"
    )
    chains.write_csv(tmp_path / "vdjdb.rearrangement.tsv", separator="\t")
    with pytest.raises(ValueError, match="junction_aa"):
        db.load(tmp_path)


def test_local_legacy_zip_and_read_only_directory(tmp_path, monkeypatch):
    monkeypatch.setattr(
        vdjdb, "_release_json", lambda pin: pytest.fail("offline network access")
    )
    archive = tmp_path / "legacy.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(
            "release/vdjdb.txt",
            "gene\tcdr3\tantigen.epitope\tmethod\nTRB\tCASSF\tPEP\tcustom\n",
        )
    assert db.load(archive)["method"].to_list() == ["custom"]
    directory = tmp_path / "readonly"
    rich_tables(directory)
    for p in directory.iterdir():
        p.chmod(0o444)
    directory.chmod(0o555)
    try:
        assert db.load(directory).height == 3
    finally:
        directory.chmod(0o755)
        for p in directory.iterdir():
            p.chmod(0o644)


@pytest.mark.parametrize("member", ["../vdjdb.txt", "/vdjdb.txt", "dir\\vdjdb.txt"])
def test_unsafe_archive(tmp_path, member):
    archive = tmp_path / "bad.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(member, "bad")
    with pytest.raises(ValueError, match="unsafe"):
        db.load(archive)


def test_empty_and_bare_cdr3(tmp_path):
    pl.DataFrame(
        schema={"gene": pl.String, "cdr3": pl.String, "antigen.epitope": pl.String}
    ).write_csv(tmp_path / "empty.tsv", separator="\t")
    assert db.load(tmp_path / "empty.tsv").height == 0
    pl.DataFrame({"locus": ["TRB"], "cdr3_aa": ["ASS"], "epitope": ["PEP"]}).write_csv(
        tmp_path / "bare.tsv", separator="\t"
    )
    with pytest.raises(ValueError, match="bare cdr3_aa"):
        db.load(tmp_path / "bare.tsv")


def mock_release(monkeypatch, payload, manifest=None):
    rel = {
        "tag_name": "test-tag",
        "assets": [
            {
                "name": "test.zip",
                "browser_download_url": "https://example.test/test.zip",
            }
        ],
    }
    if manifest:
        rel["assets"].append(
            {
                "name": "manifest.json",
                "browser_download_url": "https://example.test/manifest.json",
            }
        )
    monkeypatch.setattr(vdjdb, "_release_json", lambda pin: rel)
    monkeypatch.setattr(vdjdb, "_json_url", lambda url: manifest)
    calls = []

    def open_url(req, timeout):
        calls.append(req.full_url)
        return io.BytesIO(payload)

    monkeypatch.setattr(vdjdb.urllib.request, "urlopen", open_url)
    return calls


def legacy_zip():
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr(
            "release/vdjdb.txt", "gene\tcdr3\tantigen.epitope\nTRB\tCASSF\tPEP\n"
        )
    return buf.getvalue()


def test_atomic_fetch_cache_corruption_and_interruption(tmp_path, monkeypatch):
    calls = mock_release(monkeypatch, legacy_zip())
    path = db.fetch_latest(cache=tmp_path)
    assert db.load(path).height == 1
    assert db.fetch_latest(cache=tmp_path) == path and len(calls) == 1
    path.write_text("corrupted table")
    assert db.load(db.fetch_latest(cache=tmp_path)).height == 1
    archive = path.parent / "release.zip"
    archive.write_bytes(b"truncated zip")
    assert db.fetch_latest(cache=tmp_path) == path and len(calls) == 2

    def interrupted(req, timeout):
        raise OSError("interrupted")

    monkeypatch.setattr(vdjdb.urllib.request, "urlopen", interrupted)
    with pytest.raises(OSError, match="interrupted"):
        db.fetch_latest(cache=tmp_path, force=True)
    assert valid(archive) and db.load(path).height == 1
    assert not list(path.parent.glob(".release.zip.*"))
    assert db.provenance(path)["tag"] == "test-tag"


def test_manifest_role_and_checksum(tmp_path, monkeypatch):
    rich = tmp_path / "rich"
    rich_tables(rich)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for p in rich.iterdir():
            zf.write(p, "release/" + p.name)
    payload = buf.getvalue()
    manifest = {
        "tag": "test-tag",
        "bundles": [
            {
                "role": "primary",
                "file": "test.zip",
                "sha256": hashlib.sha256(payload).hexdigest(),
                "bytes": len(payload),
                "members": ["release/chains.tsv", "release/records.tsv"],
            }
        ],
    }
    calls = mock_release(monkeypatch, payload, manifest)
    path = db.fetch_latest(cache=tmp_path)
    assert path.suffix == ".zip" and len(calls) == 1
    manifest["bundles"][0]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="SHA256"):
        db.fetch_latest(cache=tmp_path, force=True)
    assert db.load(path).height == 3
    manifest["tag"] = "wrong-tag"
    with pytest.raises(ValueError, match="tag"):
        db.fetch_latest(cache=tmp_path)


def test_multiple_assets_require_manifest(monkeypatch):
    monkeypatch.setattr(
        vdjdb,
        "_release_json",
        lambda pin: {
            "tag_name": "test",
            "assets": [{"name": "one.zip"}, {"name": "two.zip"}],
        },
    )
    with pytest.raises(ValueError, match="manifest"):
        db.fetch_latest()


def _bootstrap_worker(path, queue):
    path = Path(path)
    with locked(path, timeout=10):
        if not valid(path):
            with staging(path) as stage:
                stage.write_bytes(b"complete resource")
                publish(stage, path)
            queue.put("writer")
        else:
            queue.put("reader")


def test_process_coordinated_publication(tmp_path):
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()
    workers = [
        context.Process(
            target=_bootstrap_worker, args=(str(tmp_path / "resource"), queue)
        )
        for _ in range(3)
    ]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join(15)
        if worker.is_alive():
            worker.terminate()
            worker.join(2)
        assert worker.exitcode == 0
    outcomes = [queue.get(timeout=2) for _ in workers]
    assert outcomes.count("writer") == 1
    assert valid(tmp_path / "resource")


def test_hf_source_isolation_and_local_digest(tmp_path, monkeypatch):
    import gzip
    from types import SimpleNamespace

    source = tmp_path / "source.gz"
    with gzip.open(source, "wb") as fh:
        fh.write(b"gene\tcdr3\tantigen.epitope\nTRB\tCASSF\tPEP\n")
    calls = []

    def download(**kwargs):
        calls.append(kwargs)
        return str(source)

    monkeypatch.setitem(
        sys.modules, "huggingface_hub", SimpleNamespace(hf_hub_download=download)
    )
    first = db.fetch_hf(tag="tag", repo="owner/one", cache=tmp_path)
    second = db.fetch_hf(tag="tag", repo="owner/two", cache=tmp_path)
    assert first != second
    assert first.parent.parent.name == "huggingface"
    assert db.fetch_hf(tag="tag", repo="owner/one", cache=tmp_path) == first
    assert len(calls) == 2
    first.write_text("broken")
    with pytest.raises(ValueError, match="checksum mismatch"):
        db.load(first)
    assert db.load(db.fetch_hf(tag="tag", repo="owner/one", cache=tmp_path)).height == 1
    assert len(calls) == 3
    assert calls[0]["cache_dir"] == str(tmp_path / "hf_hub")
    assert calls[0]["revision"] == "main"
    from vdjmatch.db.vdjdb import _HF_REVISION
    pinned = db.fetch_hf(tag="tag", cache=tmp_path)
    other = db.fetch_hf(tag="tag", cache=tmp_path, revision="other-revision")
    assert pinned != other
    assert calls[-2]["revision"] == _HF_REVISION
    assert calls[-1]["revision"] == "other-revision"
    assert db.provenance(pinned)["revision"] == _HF_REVISION
    assert db.provenance(other)["revision"] == "other-revision"


def test_concurrent_fetch_downloads_once(tmp_path, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor

    calls = mock_release(monkeypatch, legacy_zip())
    with ThreadPoolExecutor(max_workers=3) as pool:
        paths = list(pool.map(lambda _: db.fetch_latest(cache=tmp_path), range(3)))
    assert len(set(paths)) == 1 and len(calls) == 1
    assert db.load(paths[0]).height == 1


def test_malformed_new_download_not_published(tmp_path, monkeypatch):
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w") as zf:
        zf.writestr("release/vdjdb.txt", "unexpected\theader\nno\tjunction\n")
    mock_release(monkeypatch, payload.getvalue())
    with pytest.raises(ValueError, match="junction"):
        db.fetch_latest(cache=tmp_path)
    assert not list(tmp_path.rglob("release.zip"))
    assert not list(tmp_path.rglob(".release.zip.*"))


def test_historical_sha256sums_checked(tmp_path, monkeypatch):
    payload = legacy_zip()
    release = {
        "tag_name": "test",
        "assets": [
            {
                "name": "test.zip",
                "browser_download_url": "https://example.test/test.zip",
            },
            {
                "name": "SHA256SUMS",
                "browser_download_url": "https://example.test/SHA256SUMS",
            },
        ],
    }
    monkeypatch.setattr(vdjdb, "_release_json", lambda pin: release)
    digest = hashlib.sha256(payload).hexdigest()

    def response(req, timeout):
        data = (
            f"{digest}  test.zip\n".encode()
            if req.full_url.endswith("SHA256SUMS")
            else payload
        )
        return io.BytesIO(data)

    monkeypatch.setattr(vdjdb.urllib.request, "urlopen", response)
    assert db.load(db.fetch_latest(cache=tmp_path)).height == 1
    digest = "0" * 64
    with pytest.raises(ValueError, match="SHA256"):
        db.fetch_latest(cache=tmp_path, force=True)


def test_reference_selectors_preserve_metadata_and_observation_order(tmp_path):
    rich_tables(tmp_path)
    selected = db.load(
        tmp_path, epitope="PEP", mhc_a=["HLA-A*02:01"], reference_id="PMID:2"
    )
    assert selected["record_id"].to_list() == ["R2"]
    assert selected["method_verification"].to_list() == ["unknown"]
    assert selected["clonotype_id"].to_list() == ["CT3"]
    assert db.load(tmp_path, exclude_reference_ids=["PMID:2"])[
        "record_id"
    ].to_list() == ["R1", "R1"]
    assert db.load(tmp_path, reference_id=["PMID:1", "PMID:2"]).height == 3
    assert db.load(tmp_path, epitope=[]).height == 0
    with pytest.raises(ValueError, match="list of strings"):
        db.load(tmp_path, mhc_a=[2])


def test_reference_mhc_b_selection(tmp_path):
    joined = rich_tables(tmp_path).with_columns(pl.lit("B2M").alias("mhc_b"))
    path = tmp_path / "joined.tsv"
    joined.write_csv(path, separator="\t")
    assert db.load(path, mhc_b="B2M").height == 3
    assert db.load(path, mhc_b=["OTHER"]).height == 0


def test_evidence_selector_matches_record_without_discarding_other_evidence(tmp_path):
    rich_tables(tmp_path)
    pl.DataFrame(
        {
            "record_id": ["R1", "R1", "R2"],
            "evidence_id": ["E1", "E2", "E3"],
            "evidence_type": ["structure_native", "independent_study", "other"],
        }
    ).write_csv(tmp_path / "evidence.tsv", separator="\t")
    selected = db.load(tmp_path, evidence_type="structure_native")
    assert selected["record_id"].to_list() == ["R1", "R1"]
    assert len(selected["evidence"][0]) == 2
    assert db.load(tmp_path, evidence_type=["structure_native", "other"]).height == 3
    assert db.load(tmp_path, evidence_type="absent").height == 0


def test_evidence_predicate_requires_metadata_even_after_other_filters_empty(tmp_path):
    rich_tables(tmp_path)
    with pytest.raises(ValueError, match="no evidence_type"):
        db.load(tmp_path, epitope="absent", evidence_type="structure_native")


def test_flat_evidence_type_selector(tmp_path):
    joined = rich_tables(tmp_path).with_columns(
        pl.when(pl.col("record_id") == "R1")
        .then(pl.lit("positive"))
        .otherwise(pl.lit("unknown"))
        .alias("evidence_type")
    )
    path = tmp_path / "joined.tsv"
    joined.write_csv(path, separator="\t")
    assert db.load(path, evidence_type="positive").height == 2


def test_explicit_primary_does_not_use_historical_bundle():
    release = {"assets": [{"name": "vdjdb.zip", "browser_download_url": "unused"}]}
    with pytest.raises(ValueError, match="primary"):
        vdjdb._select_asset(release, "primary")
    assert vdjdb._select_asset(release, "default")[1] is None


def test_directory_provenance_binds_names_and_bytes_independent_of_location(tmp_path):
    import hashlib
    from vdjmatch import db
    roots=[tmp_path/'first',tmp_path/'second']
    for root in roots:
        root.mkdir();(root/'b').write_bytes(b'B');(root/'a').write_bytes(b'A')
    left,right=map(db.provenance,roots)
    assert left['input_sha256']==right['input_sha256']
    expected=hashlib.sha256()
    for name,value in sorted(left['files'].items()):expected.update(name.encode()+b'\0'+bytes.fromhex(value))
    assert left['input_sha256']==expected.hexdigest()
    (roots[1]/'a').rename(roots[1]/'c')
    assert db.provenance(roots[1])['input_sha256']!=left['input_sha256']
    (roots[0]/'a').write_bytes(b'changed')
    assert db.provenance(roots[0])['input_sha256']!=left['input_sha256']


def compress_tables(directory):
    import gzip
    for path in directory.glob('*'):
        if path.suffix in {'.txt', '.tsv'}:
            path.with_name(path.name + '.gz').write_bytes(gzip.compress(path.read_bytes(), mtime=0))
            path.unlink()


@pytest.mark.parametrize('layout', ['rich', 'airr', 'legacy'])
def test_gzip_directory_archive_and_direct_table(tmp_path, layout):
    if layout == 'rich':
        rich_tables(tmp_path)
        member = 'records.tsv.gz'
        count = 3
    elif layout == 'airr':
        airr_tables(tmp_path)
        member = 'vdjdb.rearrangement.tsv.gz'
        count = 2
    else:
        (tmp_path / 'vdjdb.txt').write_text('gene\tcdr3\tantigen.epitope\tcomment\nTRB\tCASSF\tPEP\t"literal"\n')
        member = 'vdjdb.txt.gz'
        count = 1
    compress_tables(tmp_path)
    assert db.load(tmp_path).height == count
    out = db.load(tmp_path / member)
    assert out.height == count
    if layout == 'legacy':
        assert out['comment'][0] == '"literal"'
    archive = tmp_path / 'compressed.zip'
    with zipfile.ZipFile(archive, 'w') as zf:
        for path in tmp_path.glob('*.gz'):
            zf.write(path, 'release/' + path.name)
    assert db.load(archive).height == count


def test_gzip_physical_duplicates_rejected(tmp_path):
    import gzip
    plain = tmp_path / 'vdjdb.txt'
    plain.write_text('gene\tcdr3\tantigen.epitope\nTRB\tCASSF\tPEP\n')
    plain.with_suffix('.txt.gz').write_bytes(gzip.compress(plain.read_bytes()))
    with pytest.raises(ValueError, match='ambiguous'):
        db.load(tmp_path)
    archive = tmp_path / 'duplicate.zip'
    with zipfile.ZipFile(archive, 'w') as zf:
        for path in tmp_path.glob('vdjdb*'):
            zf.write(path, path.name)
    with pytest.raises(ValueError, match='ambiguous'):
        db.load(archive)


@pytest.mark.parametrize('tag', ['test-tag', '2026-10-01', '2026-06-11-ZENODO'])
def test_explicit_pin_is_exact(tmp_path, monkeypatch, tag):
    calls = mock_release(monkeypatch, legacy_zip())
    monkeypatch.setattr(vdjdb, '_release_json', lambda pin: {'tag_name': tag, 'assets': [{'name': 'test.zip', 'browser_download_url': 'https://example.test/test.zip'}]})
    with pytest.raises(ValueError, match='pin'):
        db.fetch_latest(cache=tmp_path, pin='other-tag')
    assert not calls
    assert db.load(db.fetch_latest(cache=tmp_path, pin=tag)).height == 1


@pytest.mark.parametrize('declaration', ['manifest', 'digest', 'sums'])
def test_nonhex_digest_rejected(tmp_path, monkeypatch, declaration):
    rel = {'tag_name': 'tag', 'assets': [{'name': 'test.zip', 'browser_download_url': 'https://example.test/test.zip'}]}
    monkeypatch.setattr(vdjdb, '_release_json', lambda pin: rel)
    if declaration == 'manifest':
        rel['assets'].append({'name': 'manifest.json', 'browser_download_url': 'https://example.test/manifest.json'})
        monkeypatch.setattr(vdjdb, '_json_url', lambda url: {'tag': 'tag', 'bundles': [{'role': 'primary', 'file': 'test.zip', 'sha256': 'z' * 64}]})
    elif declaration == 'digest':
        rel['assets'][0]['digest'] = 'sha256:' + 'z' * 64
    else:
        rel['assets'].append({'name': 'SHA256SUMS', 'browser_download_url': 'https://example.test/SHA256SUMS'})
        monkeypatch.setattr(vdjdb.urllib.request, 'urlopen', lambda req, timeout: io.BytesIO(('z' * 64 + '  test.zip\n').encode()))
    with pytest.raises(ValueError, match='SHA256'):
        db.fetch_latest(cache=tmp_path)


@pytest.mark.parametrize('reverse', [False, True])
def test_reordered_manifest_gzip_roles_and_failed_replacement(tmp_path, monkeypatch, reverse):
    import gzip
    rich = tmp_path / 'rich'
    rich_tables(rich)
    compress_tables(rich)
    payloads = {}
    members = {}
    for role in ['primary', 'legacy', 'airr', 'web-structures']:
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, 'w') as zf:
            if role == 'primary':
                for path in rich.iterdir():
                    zf.write(path, 'release/' + path.name)
            else:
                zf.writestr('release/vdjdb.txt.gz', gzip.compress(b'gene\tcdr3\tantigen.epitope\nTRB\tCASSF\tPEP\n', mtime=0))
            members[role] = zf.namelist()
        payloads[role + '.zip'] = buf.getvalue()
    manifest = {'tag': 'test-tag', 'bundles': [
        {'role': role, 'file': role + '.zip', 'sha256': hashlib.sha256(payloads[role + '.zip']).hexdigest(), 'members': members[role]}
        for role in ['web-structures', 'legacy', 'airr', 'primary']]}
    assets = [{'name': name, 'browser_download_url': 'https://example.test/' + name} for name in payloads]
    assets.append({'name': 'manifest.json', 'browser_download_url': 'https://example.test/manifest.json'})
    if reverse:
        assets.reverse()
        manifest['bundles'].reverse()
    rel = {'tag_name': 'test-tag', 'assets': assets}
    monkeypatch.setattr(vdjdb, '_release_json', lambda pin: rel)
    monkeypatch.setattr(vdjdb, '_json_url', lambda url: manifest)
    monkeypatch.setattr(vdjdb.urllib.request, 'urlopen', lambda req, timeout: io.BytesIO(payloads[req.full_url.rsplit('/', 1)[1]]))
    primary = db.fetch_latest(cache=tmp_path / 'cache')
    assert primary.suffix == '.zip' and db.load(primary).height == 3
    legacy = db.fetch_latest(asset='legacy', cache=tmp_path / 'cache')
    assert legacy.name == 'vdjdb.txt.gz' and db.load(legacy).height == 1
    assert db.provenance(legacy)['path'] == str(legacy.resolve())
    assert vdjdb._select_asset(rel, 'airr')[1]['role'] == 'airr'
    old_archive = (legacy.parent / 'release.zip').read_bytes()
    old_table = legacy.read_bytes()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as zf:
        zf.writestr('release/vdjdb.txt.gz', b'not gzip')
    payloads['legacy.zip'] = buf.getvalue()
    entry = next(e for e in manifest['bundles'] if e['role'] == 'legacy')
    entry['sha256'] = hashlib.sha256(payloads['legacy.zip']).hexdigest()
    with pytest.raises(Exception):
        db.fetch_latest(asset='legacy', cache=tmp_path / 'cache', force=True)
    assert legacy.read_bytes() == old_table
    assert (legacy.parent / 'release.zip').read_bytes() == old_archive
    assert db.load(legacy).height == 1


def test_hf_preserves_gzip_quoting_and_failed_replacement(tmp_path, monkeypatch):
    import gzip
    from types import SimpleNamespace
    source = tmp_path / 'remote.txt.gz'
    payload = gzip.compress(b'gene\tcdr3\tantigen.epitope\tcomment\nTRB\tCASSF\tPEP\t"literal"\n', mtime=0)
    source.write_bytes(payload)
    monkeypatch.setitem(sys.modules, 'huggingface_hub', SimpleNamespace(hf_hub_download=lambda **kwargs: str(source)))
    path = db.fetch_hf(cache=tmp_path / 'cache')
    assert path.name == 'vdjdb.txt.gz'
    assert path.read_bytes() == payload
    assert not path.with_suffix('').exists()
    assert db.load(path)['comment'][0] == '"literal"'
    assert db.provenance(path)['file'].endswith('/vdjdb.txt.gz')
    source.write_bytes(gzip.compress(b'unexpected\theader\nno\tjunction\n', mtime=0))
    with pytest.raises(ValueError):
        db.fetch_hf(cache=tmp_path / 'cache', force=True)
    assert path.read_bytes() == payload
    assert valid(path) and db.load(path).height == 1


def test_hf_old_plain_cache_readable_without_download(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from vdjmatch.db.vdjdb import _HF_REPO, _HF_REVISION, _HF_TAG
    filename = f'vdjdb/vdjdb-{_HF_TAG}/vdjdb.txt.gz'
    identity = hashlib.sha256(f'{_HF_REPO}/{_HF_REVISION}/{filename}'.encode()).hexdigest()[:24]
    old = tmp_path / 'huggingface' / identity / 'vdjdb.txt'
    old.parent.mkdir(parents=True)
    with staging(old) as stage:
        stage.write_text('gene\tcdr3\tantigen.epitope\nTRB\tCASSF\tPEP\n')
        publish(stage, old)
    monkeypatch.setitem(sys.modules, 'huggingface_hub', SimpleNamespace(hf_hub_download=lambda **kwargs: pytest.fail('old cache should remain usable')))
    assert db.fetch_hf(cache=tmp_path) == old
    assert db.load(old).height == 1
