"""Independent geometry3==0.3 default-model oracle, generated2026-10-10."""
import numpy as np
import pytest
from vdjmatch.match.geometry import distance_matrix, load_v_loops, paired_distance_matrix


@pytest.fixture(scope="module")
def comparator_table(tmp_path_factory):
    """The external comparator's substitution costs, as an explicit cost table.

    The landmarks below are that implementation's published distances, so reproducing them
    needs its table: ``min(4, [4 - B62]+)``. The construction belongs to the comparator,
    not to VDJmatch, so it is written here rather than carried as a selectable option in
    the package. What these tests check is our IMGT templates, gap handling and rectangular
    gather against an independent implementation -- not our deployed score, which uses the
    VDJAM log-odds and is pinned separately.
    """
    from seqtree import SubstitutionMatrix
    from vdjmatch.match.geometry import amino_acids

    b62 = SubstitutionMatrix.blosum62()
    symbols = [a for a in amino_acids() if a in "ACDEFGHIKLMNPQRSTVWY"]
    path = tmp_path_factory.mktemp("comparator") / "costs.tsv"
    with open(path, "w") as fh:
        fh.write("aa.1\taa.2\tcost\n")
        for i, a in enumerate(symbols):
            for c in symbols[i:]:
                fh.write(f"{a}\t{c}\t{0 if a == c else min(4, max(0, 4 - b62.similarity(a, c)))}\n")
    return str(path)


def test_matrix_rescaling_includes_gaps_and_v_loops(monkeypatch):
    from vdjmatch.match import geometry
    q=['CASSLGQAYEQYF','CASSLGQAWAYEQYF']
    v=['TRBV19*01','TRBV7-9*01']
    baseline=geometry.distance_matrix(q,q,v,v,ctrim=3)
    matrix=geometry._substitution_costs()
    monkeypatch.setattr(geometry,'_substitution_costs',lambda alphabet='full',matrix_name='vdjam':2*matrix)
    np.testing.assert_array_equal(geometry.distance_matrix(q,q,v,v,ctrim=3),2*baseline)


def test_short_junction_gap_survives_overlapping_terminal_trims():
    seqs = ['CAAAF', 'CAAAAF', 'CAAAAAF']
    genes = ['TRBV19*01'] * len(seqs)
    total, cdr3 = distance_matrix(seqs, seqs, genes, genes, ctrim=3,
                                  allow_short=True, return_cdr3=True)
    from vdjmatch.match import geometry
    gap = 3 * geometry.distance_units()[0]
    expected = [[0, gap, 2 * gap], [gap, 0, gap], [2 * gap, gap, 0]]
    np.testing.assert_array_equal(cdr3, expected)
    np.testing.assert_array_equal(total, expected)




def test_native_matches_geometry3_germline_and_cdr3_oracle(comparator_table):
    junctions=['CTSKGMKF','CPNKNINGEEPQLCF','CGNKELKNMHITGNARHAGFF','CSTNRTCCVAFAATHEDQYMWMNQTSYRWF']
    genes=['TRBV19*01','TRBV7-9*01','TRBV5-1*01','TRBV20-1*01']
    expected=[[0,153,239,360],[153,0,214,357],[239,214,0,331],[360,357,331,0]]
    a=distance_matrix(junctions,junctions,genes,genes,threads=1,matrix=comparator_table)
    b=distance_matrix(junctions,junctions,genes,genes,threads=2,matrix=comparator_table)
    assert np.array_equal(a,expected) and np.array_equal(a,b)
    with pytest.raises(ValueError,match='unknown human V'):
        distance_matrix(junctions[:1],junctions[:1],['unknown'],genes[:1],matrix=comparator_table)


@pytest.mark.parametrize('species,genes,expected',[
    ('mouse',['TRAV1*01','TRAV2*01','TRAV4D-2*01','TRAV5-2*01'],
     [[0,166,221,358],[166,0,228,339],[221,228,0,319],[358,339,319,0]]),
    ('mouse',['TRBV1*01','TRBV2*01','TRBV3*01','TRBV4*01'],
     [[0,166,238,363],[166,0,223,322],[238,223,0,317],[363,322,317,0]]),
    ('human',['TRAV1-1*01','TRAV1-2*01','TRAV12-1*01','TRAV14/DV4*01'],
     [[0,118,234,353],[118,0,228,349],[234,228,0,322],[353,349,322,0]]),
])
def test_species_templates_match_installed_oracle(species,genes,expected,comparator_table):
    # TCRrep 0.3, combo_xcr_2024-03-05.tsv, cpus=1, deduplicate=False. These are the
    # comparator's own numbers, so the comparison uses the comparator's table: it checks
    # that our alignment machinery reproduces it, not that our deployed score equals it.
    # Mouse alpha includes dot/star templates and its29-position alignment.
    seq=['CTSKGMKF','CPNKNINGEEPQLCF','CGNKELKNMHITGNARHAGFF','CSTNRTCCVAFAATHEDQYMWMNQTSYRWF']
    assert np.array_equal(distance_matrix(seq,seq,genes,genes,species=species,matrix=comparator_table),expected)
    # Repeated/out-of-order alleles exercise the small lookup's rectangular gather.
    qi=[3,0,3];ri=[2,0]
    assert np.array_equal(distance_matrix([seq[i] for i in qi],[seq[i] for i in ri],
        [genes[i].split('*')[0] for i in qi],[genes[i] for i in ri],species=species,threads=2,matrix=comparator_table),
        np.asarray(expected)[np.ix_(qi,ri)])


def test_paired_distance_uses_linked_reference_pairs(comparator_table):
    a='CASSLGQAYEQYF';b='CASSLGRAYEQYF'
    # Each marginal chain has an exact reference; neither linked pair is exact.
    result=paired_distance_matrix([a],[a],[a,b],[b,a],['TRAV1*01'],['TRBV1*01'],
                                  ['TRAV1*01']*2,['TRBV1*01']*2,species='mouse',matrix=comparator_table)
    assert result.tolist()==[[9,9]]
    with pytest.raises(ValueError,match='linked pair'):
        paired_distance_matrix([a],[],[a],[a],['TRAV1*01'],[],['TRAV1*01'],['TRBV1*01'],species='mouse')
    with pytest.raises(ValueError,match='locus'):
        paired_distance_matrix([a],[a],[a],[a],['TRBV1*01'],['TRBV1*01'],
                               ['TRBV1*01'],['TRBV1*01'],species='mouse')
    with pytest.raises(ValueError,match='species'):
        load_v_loops('rat')














@pytest.mark.parametrize('species,raw,expected',[
 ('human','TRAV29','TRAV29/DV5*01'),('human','TRAV14','TRAV14/DV4*01'),
 ('human','TRAV38-2','TRAV38-2/DV8*01'),('human','TRAV23','TRAV23/DV6*01'),
 ('human','TRAV36','TRAV36/DV7*01'),('human','TRAV14DV4','TRAV14/DV4*01'),
 ('human','TRAV14DV4*02','TRAV14/DV4*02'),
 ('human','TRAV14_DV4*02','TRAV14/DV4*02'),
 ('human','TRAV38-2_DV8','TRAV38-2/DV8*01'),
 ('mouse','TRAV16D_DV11*03','TRAV16D/DV11*03'),
 ('mouse','TRAV16D','TRAV16D/DV11*01'),('mouse','TRAV14D-3','TRAV14D-3/DV8*01'),
 ('mouse','TRAV16D-DV11*03','TRAV16D/DV11*03')])
def test_native_model_proven_v_aliases_preserve_alleles_and_distances(species,raw,expected):
    from vdjmatch.match.geometry import resolve_v_alleles
    model=load_v_loops(species);calls=[raw,raw]
    assert resolve_v_alleles(calls,model,locus='TRA').to_list()==[expected,expected]
    q='CASSLGQAYEQYF';r='CASSLGRAYEQYF'
    assert np.array_equal(distance_matrix([q],[r],[raw],[raw],species=species),
                          distance_matrix([q],[r],[expected],[expected],species=species))
    assert calls==[raw,raw]


def test_v_aliases_reject_ambiguity_unknown_alleles_and_wrong_roles():
    from vdjmatch.match.geometry import resolve_v_alleles
    model=load_v_loops('human')
    calls=[None,'','TRAV14*99','TRAV14,TRAV29','TRDV1','TRBV19','TRAV3']
    resolved=resolve_v_alleles(calls,model,locus='TRA')
    assert resolved.to_list()==[None]*6+['TRAV3*01']
    # Distinct genes with identical loops never make an ambiguous short call certain.
    ambiguous={k:v for k,v in model.items() if k=='TRAV14/DV4*01'}
    ambiguous['TRAV14/DV7*01']=dict(ambiguous['TRAV14/DV4*01'])
    assert resolve_v_alleles(['TRAV14'],ambiguous).to_list()==[None]
    assert resolve_v_alleles(['TRAV14/DV4*01'],ambiguous).to_list()==['TRAV14/DV4*01']
    with pytest.raises(ValueError,match='unknown human V'):
        distance_matrix(['CASSLGQAYEQYF'],['CASSLGQAYEQYF'],['TRDV1'],['TRAV14'])
    a='CASSLGQAYEQYF';b='CASSLGRAYEQYF'
    assert np.array_equal(paired_distance_matrix([a],[a],[b],[b],['TRAV29'],['TRBV19'],
        ['TRAV29/DV5'],['TRBV19']),paired_distance_matrix([a],[a],[b],[b],['TRAV29/DV5'],['TRBV19'],
        ['TRAV29/DV5'],['TRBV19']))




def test_fractional_native_cutoff_is_stable():
    from vdjmatch.match.geometry import distance_cutoff
    assert distance_cutoff(.145)==29
    assert distance_cutoff(distance_cutoff(.145)/200)==29
    assert distance_cutoff(.1449)==28
    assert distance_cutoff(.0001)==0


def test_previously_accepted_alleles_keep_exact_aligned_loop_templates():
    from vdjmatch.match.geometry import resolve_v_alleles
    for species in ['human','mouse']:
        model=load_v_loops(species)
        resolved=resolve_v_alleles(list(model),model).to_list()
        assert len(resolved)==len(model) and None not in resolved
        for raw,canonical in zip(model,resolved):
            assert all(model[raw][c]==model[canonical][c] for c in ('locus','cdr1','cdr2','cdr25'))




def test_reference_loop_imputation_retains_known_templates_and_flags_missing():
    import polars as pl
    from vdjmatch.match.geometry import impute_reference_v_alleles, load_v_loops
    model = load_v_loops('human')
    calls = pl.Series('v', ['TRBV19', None, 'TRBV999', 'TRBV1', 'TRBV19'])
    before = calls.clone()
    alleles, missing = impute_reference_v_alleles(calls, model, locus='TRB')
    assert alleles.to_list() == ['TRBV19*01', 'TRBV1*01', 'TRBV1*01', 'TRBV1*01', 'TRBV19*01']
    assert impute_reference_v_alleles(['TRBV20-1'] * 8 + [None], model, locus='TRB')[0][-1] == alleles[1]
    assert missing.to_list() == [False, True, True, False, False]
    assert calls.equals(before)
    assert impute_reference_v_alleles([None], model, locus='TRB')[0].null_count() == 0


def test_rhesus_beta_distance_matches_external_landmark(comparator_table):
    result = distance_matrix(
        ['CAARITGEKLFF'], ['CASSLSRQSNRPQYF'],
        ['TRBV6-1*01'], ['TRBV14*01'], species='rhesus', matrix=comparator_table,
    )
    assert result.tolist() == [[166]]
