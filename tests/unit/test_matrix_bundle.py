"""M4 bundle invariants: neutral geometry, residue/gap effects, and asset validation."""
import hashlib
import json
import numpy as np
import pytest
from vdjmatch.match.matrix_bundle import load_matrix_bundle, sequence_weights, gap_prior
from test_position_profile import frames, counts


def bundle(path, multiplier=1.):
    path.mkdir()
    (path/'residue.tsv').write_text('species\tlocus\tlength\tposition\taa\tmultiplier\n'
        f'human\tTRB\t13\t4\tL\t{multiplier}\n')
    (path/'gaps.tsv').write_text('species\tlocus\tlength\tgap\tmultiplier\n'
        f'human\tTRB\t13\t1\t{multiplier}\n')
    (path/'manifest.json').write_text(json.dumps({'format':'vdjam-bundle-v1','outputs_sha256':{
        name:hashlib.sha256((path/name).read_bytes()).hexdigest() for name in ['residue.tsv','gaps.tsv']}}))
    return load_matrix_bundle(path)


@pytest.mark.parametrize('paired',[False,True])
def test_neutral_bundle_is_exact_for_single_and_paired_native_counts(tmp_path,paired):
    model=bundle(tmp_path/'model')
    q,r=frames(paired)
    # Ladder in residue ceilings, so it spans the same range on the deployed table.
    from vdjmatch.match.geometry import distance_units
    unit=distance_units()[0]
    cuts=list(range(0,3000*unit+1,max(1,(37*unit)//4)))
    baseline=counts(q,r,cuts,paired,threads=2)
    result=counts(q,r,cuts,paired,threads=2,matrix_bundle=model)
    np.testing.assert_array_equal(result,baseline)
    assert baseline.sum()>0


def test_residue_and_gap_terms_have_distinct_effects_and_neutral_fallback(tmp_path):
    model=bundle(tmp_path/'model',2.)
    q='CASSLGQAYEQYF'
    weights=sequence_weights(model,'human','TRB',[q,'CASSLGQF'],3)
    assert weights[0]==[0,0,0,100,200,100,100,100,100,100,0,0,0]
    assert weights[1]==[0,0,0,100,100,0,0,0]
    prior=gap_prior(model,'human','TRB',lambda i,d,m:0,2,1)
    assert prior(4,1,14)==4
    assert prior(4,2,15)==3  # undeclared gap retains its baseline cost
    assert prior(4,0,13)==0


def test_bundle_rejects_negative_or_unverified_assets(tmp_path):
    with pytest.raises(ValueError,match='nonnegative'):
        bundle(tmp_path/'negative',-1.)
    modeldir=tmp_path/'hash'
    bundle(modeldir)
    (modeldir/'residue.tsv').write_text('changed')
    with pytest.raises(ValueError,match='hash'):
        load_matrix_bundle(modeldir)


@pytest.mark.parametrize('paired',[False,True])
def test_cli_explicit_core_preserves_evidence(tmp_path,paired):
    import polars as pl
    from polars.testing import assert_frame_equal
    from annotation_inputs_fixture import evidence_inputs as fixture
    from vdjmatch.cli.__main__ import main
    from vdjmatch.match.geometry import _substitution_costs,amino_acids
    sample,reference=fixture(tmp_path,paired)
    aa=amino_acids();cost=_substitution_costs('full','blosum62')
    table=tmp_path/'core.tsv'
    table.write_text('aa.1\taa.2\tcost\n'+''.join(f'{x}\t{y}\t{cost[i,j]}\n' for i,x in enumerate(aa) for j,y in enumerate(aa) if i<j))
    args=['evidence',str(sample),'--vdjdb',str(reference),'--locus','paired' if paired else 'TRB','--all-targets','--evidence-only','--exclude-exact']
    for name,extra in [('baseline',[]),('explicit-core',['--distance-matrix',str(table)])]:
        assert main(args+extra+['--output-prefix',str(tmp_path/name)])==0
    for lane in ['', '.TRA','.TRB'] if paired else ['']:
        for kind in ['queries','selection','enrichment']:
            left=pl.read_csv(str(tmp_path/'baseline')+lane+'.'+kind+'.tsv',separator='\t',infer_schema_length=None)
            right=pl.read_csv(str(tmp_path/'explicit-core')+lane+'.'+kind+'.tsv',separator='\t',infer_schema_length=None)
            assert_frame_equal(left,right)
    manifest=json.loads((tmp_path/'explicit-core.manifest.json').read_text())
    assert manifest['core_matrix_sha256']==hashlib.sha256(table.read_bytes()).hexdigest()


def test_the_rearrangement_table_can_be_written_in_the_form_the_scorer_loads(tmp_path):
    """A table the verb reports on must be one the scorer can actually be given.

    Every other table has a file somewhere -- BLOSUM62 and the MJ matrix ship with
    seqtree, VDJAM with this package. The rearrangement table is derived from a bundled
    model at call time, so without an export there is no path from `matrix-scale`'s
    verdict to `--neighborhood-cost-table`.
    """
    from vdjmatch.cli.__main__ import main
    from vdjmatch.match.scoring import load_cost_table

    junctions = tmp_path / "j.tsv"
    junctions.write_text("cdr3\nCASSLAPGATNEKLFF\nCASSQDRGQETQYF\nCSARDRTGNGYTF\n")
    prefix = tmp_path / "out"
    assert main(["matrix-scale", "--matrix", "rearrangement-human-TRB",
                 "--junctions", str(junctions), "--output-prefix", str(prefix),
                 "--write-cost-table", "rearrangement-human-TRB"]) == 0

    from vdjmatch.match.geometry import amino_acids

    # The loader pads to the scorer's 24-symbol alphabet -- B, Z, X and the stop are
    # positions the table says nothing about -- so the written table is read back over
    # the twenty standard residues it actually carries.
    costs = load_cost_table(f"{prefix}.rearrangement-human-TRB.cost.tsv")
    full = amino_acids()
    index = [full.index(a) for a in "ACDEFGHIKLMNPQRSTVWY"]
    assert len(costs) == len(full) and all(len(row) == len(full) for row in costs)
    assert all(costs[i][i] == 0 for i in index), "a residue costs nothing against itself"
    assert all(costs[i][j] == costs[j][i] for i in index for j in index)
    assert min(costs[i][j] for i in index for j in index) == 0
    assert max(costs[i][j] for i in index for j in index) > 0


def test_only_a_rearrangement_table_is_exportable(tmp_path):
    """The other tables are files already; writing a second copy would be a second
    source of truth for the same matrix."""
    import pytest

    from vdjmatch.cli.__main__ import main

    junctions = tmp_path / "j.tsv"
    junctions.write_text("cdr3\nCASSLAPGATNEKLFF\nCASSQDRGQETQYF\n")
    with pytest.raises(SystemExit):
        main(["matrix-scale", "--matrix", "blosum62", "--junctions", str(junctions),
              "--output-prefix", str(tmp_path / "a"), "--write-cost-table", "blosum62"])
    with pytest.raises(SystemExit):
        main(["matrix-scale", "--matrix", "blosum62", "--junctions", str(junctions),
              "--output-prefix", str(tmp_path / "b"),
              "--write-cost-table", "rearrangement-human-TRG"])
