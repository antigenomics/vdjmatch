"""Prepared reference assets: normalized observations, native indexes and profiles."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

from seqtree import Index

from .cache import locked, publish, sha256, staging


def _identity(source, *, asset, species, filters):
    from importlib import import_module
    from importlib.metadata import version
    from ..provenance import seqtree_native
    native = seqtree_native()
    from ..aggregate import fast_profiles, structure, profile_noise
    from ..aggregate import epitope
    from ..match import engine
    from ..evalue import epitope_rules
    from . import schema, vdjdb
    from .. import reference
    from ..io import airr, columns
    overlap = import_module('vdjmatch.cluster.overlap')

    if not all(callable(getattr(Index, name, None)) for name in ('build', 'save', 'load')):
        raise RuntimeError('prepared references require native seqtree index save/load support')
    validation = [source.parent/'release.json']
    if source.is_file():
        validation += [source.with_name(source.name+'.sha256'), source.parent/'SHA256SUMS']
    return dict(format='vdjmatch-reference-index-v1', source=vdjdb.provenance(source),
        validation_files={p.name: sha256(p) for p in validation if p.is_file()},
        asset=asset, species=species, filters=json.loads(json.dumps(
            {k: v for k, v in filters.items() if v is not None}, default=os.fspath)),
        profile_recipe=fast_profiles.PROFILE_RECIPE,
        source_sha256={name: sha256(Path(module.__file__)) for name, module in
            [('normalizer', schema), ('loader', vdjdb), ('reader', airr), ('junctions', columns),
             ('species', reference), ('engine', engine), ('profiles', fast_profiles),
             ('profile_genes', structure), ('profile_populations', epitope), ('profile_graph', overlap),
             ('profile_noise', profile_noise), ('profile_tokens', epitope_rules)]} |
            {'bundle': sha256(Path(__file__))},
        numerics={name: version(name) for name in ['numpy', 'scipy', 'polars']},
        native=dict(version=version('seqtree'), sha256=sha256(Path(native.__file__)),
            capabilities=['Index.build', 'Index.save', 'Index.load']))


def load_or_build_index(source, *, asset='default', species=None, threads=0, export=True, **filters):
    """Build the index and profiles from source. Explicit preparation also exports a bundle."""
    from .. import db
    from ..aggregate.fast_profiles import reference_profiles, joint_reference_profiles
    from ..match.engine import VdjdbIndex

    from vdjtools.cores import kernel_threads
    threads = kernel_threads(threads)
    source = Path(source).expanduser().resolve()
    if not source.exists():
        raise FileNotFoundError(source)
    identity = _identity(source, asset=asset, species=species, filters=filters)
    reference = db.load(source, asset=asset, species=species, **filters)
    index = VdjdbIndex.build(reference)
    reference = index.reference
    profiles = reference_profiles(reference, threads=threads)
    manifest = dict(identity=identity, fresh=True, artifact_path=None, genes=index.genes,
                    reference_rows=reference.height, profile_rows=profiles.height, threads=threads)
    if _identity(source, asset=asset, species=species, filters=filters) != identity:
        raise ValueError('reference source or implementation changed during preparation')
    if not export:
        return index, profiles, manifest

    encoded = json.dumps(identity, sort_keys=True, separators=(',', ':'))
    digest = hashlib.sha256(encoded.encode()).hexdigest()
    root = source.with_name(source.name+'.vdjmatch')
    root.mkdir(parents=True, exist_ok=True)
    directory = root/digest
    with locked(directory):
        directory.mkdir(exist_ok=True)
        (directory/'manifest.json').unlink(missing_ok=True)
        files = {}
        def write(name, writer):
            target = directory/name
            with staging(target) as temporary:
                writer(temporary)
                publish(temporary, target)
            files[name] = dict(sha256=target.with_name(target.name+'.sha256').read_text().strip())
        write('normalized-reference.parquet', reference.write_parquet)
        write('profiles.parquet', profiles.write_parquet)
        write('profiles.tsv', lambda path: profiles.write_csv(path, separator='\t'))
        write('joint-profiles.tsv', lambda path: joint_reference_profiles(profiles).write_csv(path, separator='\t'))
        for gene, (native, keys, _) in index._by_gene.items():
            write(gene+'.seqtree', lambda path, native=native: native.save(str(path)))
            write(gene+'.keys.parquet', keys.write_parquet)
        if _identity(source, asset=asset, species=species, filters=filters) != identity:
            raise ValueError('reference source or implementation changed during preparation; bundle not committed')
        manifest.update(artifact_path=str(directory), files=files)
        with staging(directory/'manifest.json') as temporary:
            temporary.write_text(json.dumps(manifest, indent=2)+'\n')
            publish(temporary, directory/'manifest.json')
        return index, profiles, manifest
