"""Unit tests for vdjmatch core: scope parsing, CIGAR, column aliasing, scoring, engine, cluster."""
import polars as pl
import pytest

from vdjmatch.match import scope, cigar, scoring, VdjdbIndex, search_params
from vdjmatch.io import columns
from vdjmatch import cluster, aggregate, db


# --- scope ---
def test_parse_scope():
    assert scope.parse_scope("1") == (1, 0, 0, 1)
    assert scope.parse_scope("2,1,2") == (2, 1, 1, 2)        # s, indel, total
    assert scope.parse_scope("2,1,1,3") == (2, 1, 1, 3)
    assert scope.parse_scope("3,0,0,3") == (3, 0, 0, 3)


def test_search_params_sets_pos_matrix():
    p = search_params("2,0,0,2", engine="seqtm")
    assert p.max_subs == 2 and p.max_total_edits == 2 and p.engine == "seqtm"


# --- cigar ---
def test_cigar_roundtrip():
    assert cigar.to_cigar("MMMMM") == "5="
    assert cigar.to_cigar("MMMSMM") == "3=1X2="
    assert cigar.to_cigar("MMIID") == "2=2I1D"
    assert cigar.to_cigar("") == ""
    assert cigar.match_line("MMSMI") == "|| | "          # | for match, space otherwise
    assert cigar.counts("MMSID") == {"matches": 2, "subs": 1, "ins": 1, "dels": 1}


# --- column aliasing ---
def test_normalize_query_aliases_and_locus():
    df = pl.DataFrame({"junction_aa": ["CASSF", "cassl", "CXZ*"], "v_gene": ["TRBV2", "TRBV5", "TRBV1"],
                       "j_gene": ["TRBJ2-1"] * 3})
    out = columns.normalize_query(df)
    assert out.columns == ["cdr3", "v", "j", "locus", "count", "pair_id"]
    assert out["locus"].to_list()[0] == "TRB"            # derived from v gene
    assert out["cdr3"].to_list() == ["CASSF", "CASSL"]   # upper-cased; non-AA 'CXZ*' dropped
    assert out["count"].to_list() == [1, 1]              # default count


def test_normalize_query_requires_cdr3():
    with pytest.raises(ValueError):
        columns.normalize_query(pl.DataFrame({"v_gene": ["TRBV2"]}))


# --- scoring ---
def test_load_vdjam_builds():
    m = scoring.load_vdjam()
    assert m.size() == 24


# --- engine end-to-end (tiny) ---
def _tiny_vdjdb():
    return pl.DataFrame({
        "gene": ["TRB", "TRB", "TRB"],
        "cdr3": ["CASSIRSSYEQYF", "CASSIRSSYEQYY", "CASSPGTGYEQFF"],
        "v": ["TRBV19", "TRBV19", "TRBV5"], "j": ["TRBJ2-7"] * 3,
        "epitope": ["GILGFVFTL", "GILGFVFTL", "NLVPMVATV"],
        "mhc_a": ["HLA-A*02:01"] * 3, "mhc_b": ["B2M"] * 3, "mhc_class": ["MHCI"] * 3,
        "antigen_gene": ["M1", "M1", "pp65"], "antigen_species": ["Flu", "Flu", "CMV"],
        "vdjdb_score": [2, 1, 2], "complex_id": [0, 0, 0], "species": ["HomoSapiens"] * 3,
    })


def test_engine_annotate_and_aggregate():
    idx = VdjdbIndex.build(_tiny_vdjdb(), species="HomoSapiens")
    assert idx.genes == ["TRB"]
    q = pl.DataFrame({"cdr3": ["CASSIRSSYEQYF"], "v": ["TRBV19"], "j": ["TRBJ2-7"],
                      "locus": ["TRB"], "count": [5]})
    hits = idx.annotate(q, search_params("1,0,0,1", matrix=scoring.load_vdjam()),
                        gene="TRB", align=True)
    # exact self + the 1-substitution neighbour, both GILGFVFTL
    assert set(hits["db_cdr3"]) == {"CASSIRSSYEQYF", "CASSIRSSYEQYY"}
    assert hits.filter(pl.col("n_subs") == 0)["epitope"].to_list()[0] == "GILGFVFTL"
    assert "cigar" in hits.columns
    call = aggregate.best_call(hits)
    assert call["epitope"].to_list()[0] == "GILGFVFTL"


# --- cluster ---
def test_overlap_within_drops_self():
    seqs = ["CASSF", "CASSL", "CWWWW"]
    pairs = cluster.overlap(seqs, scope="1,0,0,1")
    assert pairs.filter(pl.col("a_idx") == pl.col("b_idx")).height == 0   # no self-pairs
    # CASSF ~ CASSL (1 sub) should pair
    got = {(r["a_cdr3"], r["b_cdr3"]) for r in pairs.iter_rows(named=True)}
    assert ("CASSF", "CASSL") in got
    metrics = cluster.overlap_metrics(["CASSF", "CAVVF"], ["CASSL"])
    assert metrics == {"pairs": 1, "frac_a_matched": 0.5, "frac_b_matched": 1.0}


def test_overlap_no_matches_returns_empty_not_schema_error():
    # regression: zero hits used to build a_idx/b_idx as Null-typed columns (no data to infer
    # a dtype from), which then failed to join against the Int64-typed lookup frames.
    pairs = cluster.overlap(["CASSLAPGF"], ["CQRSTVWKY"], scope="1,0,0,1")
    assert pairs.height == 0
    assert pairs.columns == ["a_idx", "a_cdr3", "b_idx", "b_cdr3", "score", "n_subs"]


# --- paired alpha/beta E-value ---
def test_paired_evalue():
    from seqtree import Index
    from vdjmatch.match.paired import PairedVdjdbIndex
    from vdjmatch.match import search_params, load_vdjam
    vdjdb = pl.DataFrame({
        "species": ["HomoSapiens"] * 4,
        "complex_id": [1, 1, 2, 2],
        "gene": ["TRA", "TRB", "TRA", "TRB"],
        "cdr3": ["CAVRDSNYQLIW", "CASSIRSSYEQYF", "CAGHTGNQFYF", "CASSPGTGGYGYTF"],
        "epitope": ["GILGFVFTL", "GILGFVFTL", "NLVPMVATV", "NLVPMVATV"],
    })
    pidx = PairedVdjdbIndex.build(vdjdb, species="HomoSapiens")
    assert pidx.n_pairs == 2
    # controls of unrelated random clonotypes (low background)
    ctrl = Index.build(["CAAAAAAAAF", "CBBBBBBBBF".replace("B", "G"), "CWWWWWWWWF"], "aa")
    pairs = pl.DataFrame({"cdr3a": ["CAVRDSNYQLIW"], "cdr3b": ["CASSIRSSYEQYF"]})
    res = pidx.annotate_pairs(pairs, ctrl, ctrl, search_params("1,0,0,1", matrix=load_vdjam()))
    assert res["n_joint"][0] >= 1                 # the true complex matches both chains
    assert res["epitope"][0] == "GILGFVFTL"
    assert res["p_joint"][0] < 1.0                # enriched over background


# --- region-aware scoring (germline-retention weighting) ---
def test_region_weights_downweight_germline_flanks():
    from vdjmatch.match import regions
    ret = regions.load_retention()
    # CASSIRSSYEQYF (len 13), TRBV19 / TRBJ2-7: CASS prefix + (Y)EQYF suffix are germline-retained
    w = regions.position_weights(13, "TRBV19", "TRBJ2-7", "TRB", ret)
    assert len(w) == 13
    assert w[0] < 0.2 and w[1] < 0.2          # C, A of CASS -> germline -> low weight
    assert w[-1] < 0.2                         # terminal F (J anchor) -> germline -> low weight
    assert max(w[4:8]) > 0.7                   # NDN core -> high weight
    # unknown genes -> full weight everywhere (no germline credit)
    assert all(x == 1.0 for x in regions.position_weights(10, "NOPE", "NOPE", "TRB", ret))


def test_significance_weights_centre_heavy_and_pssm_builds():
    from seqtree import Index, SearchParams
    from vdjmatch.match import regions
    w = regions.significance_weights(12)
    assert len(w) == 12
    c = len(w) // 2
    assert w[c] > w[0] and w[c] > w[-1]        # central substitutions weighted above V/J borders
    # native seqtree PSSM path: build + search must run with the positional matrix attached
    pm = regions.significance_pssm(12)
    idx = Index.build(["CASSIRSSYEQYF", "CASSIRSAYEQYF"], "aa")
    p = SearchParams(max_subs=2, max_total_edits=2, max_penalty=10 ** 9, engine="seqtrie")
    p.pos_matrix = pm
    hits = idx.search_batch(["CASSIRSSYEQYF"], p, 0)[0]
    assert any(h.n_subs == 0 for h in hits)    # exact self is found


def test_api_annotator_list_and_frame_label_preserving():
    import vdjmatch
    ref = pl.DataFrame({
        "gene": ["TRB", "TRB", "TRA"], "cdr3": ["CASSIRSSYEQYF", "CASSLRSSYEQYF", "CAVRDSNYQLIW"],
        "v": ["TRBV19", "TRBV19", "TRAV1-2"], "j": ["TRBJ2-7", "TRBJ2-7", "TRAJ33"],
        "epitope": ["NLVPMVATV", "NLVPMVATV", "GILGFVFTL"], "mhc_a": ["HLA-A*02"] * 3,
        "mhc_class": ["MHCI"] * 3, "species": ["HomoSapiens"] * 3,
        "antigen_species": ["CMV", "CMV", "InfluenzaA"], "vdjdb_score": [1] * 3, "complex_id": [0] * 3,
    })
    ann = vdjmatch.Annotator.from_frame(ref)
    assert set(ann.loci) == {"TRA", "TRB"}
    # list -> long hits frame (a 1-substitution neighbour is found)
    h = ann.hits(["CASSIRPSYEQYF"])
    assert h.height >= 1 and h["epitope"][0] == "NLVPMVATV"
    # frame -> frame + annotation columns, all input columns/ids/labels preserved, per-row locus
    df = pl.DataFrame({"my_id": [1, 2], "junction_aa": ["CASSIRPSYEQYF", "CAVRDSNYQLIW"],
                       "locus": ["TRB", "TRA"]})
    out = ann.annotate(df, cdr3="junction_aa", locus="locus")
    assert {"my_id", "junction_aa", "locus", "vdjmatch_epitope"} <= set(out.columns)
    assert out.height == 2 and out.sort("my_id")["vdjmatch_epitope"].to_list() == ["NLVPMVATV", "GILGFVFTL"]


def test_first_hit_evalue_scope_and_significance():
    from seqtree import Index
    from vdjmatch.evalue import first_hit
    tgt = Index.build(["CASSIRSSYEQYF", "CASSLRSSYEQYF", "CASSPGTEAFF"], "aa")
    epi = ["NLVPMVATV", "NLVPMVATV", "GILGFVFTL"]
    ctrl = Index.build(["CAGGGGGGGGGGG", "CWWWWWWWWWWWF", "CYYYYYYYYYYYF"], "aa")  # far from queries
    th, cc = first_hit.scan(tgt, epi, ctrl, ["CASSIRPSYEQYF"], exclude_exact=True)
    r = first_hit.pvalue(th[0], cc[0], N=3, M=3, epitope="NLVPMVATV")
    assert r["radius"] == 1 and r["n_target"] >= 1          # nearest NLV hit is one substitution away
    assert r["p_enrichment"] < 1.0                          # significant: a close hit, ~no background
    th2, cc2 = first_hit.scan(tgt, epi, ctrl, ["KEKEKEKEKEKEK"], exclude_exact=True)
    assert first_hit.pvalue(th2[0], cc2[0], 3, 3)["p_enrichment"] == 1.0   # no hit -> not significant


def test_replicated_shortlist_needs_two_references():
    # benchmark gold standard = clonotype-epitope pairs confirmed in >=2 distinct references
    # (against the latest VDJdb release; see bench/shortlist_accuracy.py)
    df = pl.DataFrame({
        "gene": ["TRB", "TRB", "TRB", "TRA"],
        "cdr3": ["CASSLAPGATNEKLFF", "CASSLAPGATNEKLFF", "CASSPROIVATEYF", "CAVRDSNYQLIW"],
        "v": ["TRBV7-9", "TRBV7-9", "TRBV5-1", "TRAV1-2"],
        "j": ["TRBJ1-4", "TRBJ1-4", "TRBJ2-7", "TRAJ33"],
        "epitope": ["NLVPMVATV", "NLVPMVATV", "GILGFVFTL", "GILGFVFTL"],
        "mhc_class": ["MHCI"] * 4,
        "reference_id": ["PMID:1", "PMID:2", "PMID:3", "PMID:4"],
    })
    sl = db.replicated(df, min_refs=2)
    assert sl.height == 1                                  # only the 2-reference TRB pair survives
    assert sl["cdr3"][0] == "CASSLAPGATNEKLFF" and sl["n_refs"][0] == 2


def test_vgene_similarity_and_clusters():
    from vdjmatch.match import vgene
    assert vgene.vsim("TRBV5-1", "TRBV5-1*02") == 1.0          # same family -> identical
    assert vgene.vsim("TRBV5-1", "NOPE") == 0.0                # unknown -> 0
    # germline contacting-loop similarity tracks relatedness but not family number
    assert vgene.vsim("TRBV5-1", "TRBV5-8") > vgene.vsim("TRBV5-1", "TRBV19")
    cl = vgene.v_clusters("TRB", cut=0.8)
    assert len(set(cl.values())) < len(cl)                     # fuzzy V groups merge some genes


def test_region_aware_engine_path():
    idx = VdjdbIndex.build(_tiny_vdjdb(), species="HomoSapiens")
    q = pl.DataFrame({"cdr3": ["CASSIRSSYEQYF"], "v": ["TRBV19"], "j": ["TRBJ2-7"],
                      "locus": ["TRB"], "count": [1]})
    hits = idx.annotate(q, search_params("1,0,0,1", matrix=scoring.load_vdjam()),
                        gene="TRB", align=True, region_aware=True)
    assert "region_score" in hits.columns
    assert all(s >= 0 for s in hits["region_score"])


def test_normalize_unpivots_the_paired_full_export():
    """vdjdb_full.txt is one row per complex, so the chains sit in cdr3.alpha/cdr3.beta and there
    is no `gene` column. Normalizing it used to fill cdr3/v/j/gene with nulls, which crashed the
    matcher on `--asset full` (its own default) with an opaque seqtree TypeError."""
    from vdjmatch.db import schema
    raw = pl.DataFrame({
        "cdr3.alpha": ["CAVRD", "", "CAGHT"], "v.alpha": ["TRAV1", "", "TRAV2"],
        "j.alpha": ["TRAJ1", "", "TRAJ2"],
        "cdr3.beta": ["CASSL", "CASSQ", ""], "v.beta": ["TRBV1", "TRBV2", ""],
        "j.beta": ["TRBJ1", "TRBJ2", ""], "d.beta": ["", "", ""],
        "species": ["HomoSapiens"] * 3, "mhc.a": ["HLA-A*02:01"] * 3, "mhc.b": ["B2M"] * 3,
        "mhc.class": ["MHCI"] * 3, "antigen.epitope": ["GILGFVFTL"] * 3,
        "antigen.gene": ["MP"] * 3, "antigen.species": ["InfluenzaA"] * 3,
        "reference.id": ["PMID:1"] * 3, "vdjdb.score": ["1"] * 3,
    })
    out = schema.normalize(raw)
    assert out["cdr3"].null_count() == 0                       # was 3/3 null
    assert sorted(out["cdr3"].to_list()) == ["CAGHT", "CASSL", "CASSQ", "CAVRD"]
    assert out.filter(pl.col("gene") == "TRA").height == 2     # the empty alpha is dropped, not kept
    assert out.filter(pl.col("gene") == "TRB").height == 2
    # only the genuinely paired record shares a non-zero complex id; the two single-chain rows are 0
    paired = out.filter(pl.col("complex_id") != 0)
    assert paired.height == 2 and paired["complex_id"].n_unique() == 1
    assert sorted(paired["gene"].to_list()) == ["TRA", "TRB"]


def test_duplicate_junctions_share_search_but_keep_query_evidence():
    from vdjmatch.match.engine import _search_unique_junctions

    from vdjtools.cores import kernel_threads

    class Probe:
        def search_batch(self, queries, params, threads):
            assert queries == ["CASSF", "CAVF"]
            # The engine passes the resolved budget, not the number requested: an explicit
            # count is capped to this process's allocation. On a CI runner with fewer cores
            # than this workstation, 4 resolves below 4.
            assert threads == kernel_threads(4)
            return [["beta"], []]

    result = _search_unique_junctions(Probe(), ["CASSF", "CAVF", "CASSF"], None, 4)
    assert result == [["beta"], [], ["beta"]]
    assert result[0] is result[2]

    idx = VdjdbIndex.build(_tiny_vdjdb())
    q = pl.DataFrame({"query_id": ["a", "b"], "cdr3": ["CASSIRSSYEQYF"] * 2,
                      "v": ["TRBV19", "TRBV5"], "count": [2, 7]})
    p = search_params("1,0,0,1")
    combined = idx.annotate(q, p, gene="TRB", align=True, exclude_exact=True)
    separate = pl.concat([idx.annotate(q.slice(i, 1), p, gene="TRB", align=True,
                                      exclude_exact=True) for i in range(2)])
    columns = [c for c in combined.columns if c != "qi"]
    assert combined.select(columns).sort("query_id", "record_id").equals(
        separate.select(columns).sort("query_id", "record_id"))


def test_imgt_slashes_are_gene_identity_and_find_loop_models():
    from vdjmatch.match.regions import gene_family
    from vdjmatch.match.vgene import load_v_cdr12, vsim
    assert gene_family("TRAV23/DV6*01") == "TRAV23/DV6"
    assert gene_family("TRBV24/OR9-2*01") == "TRBV24/OR9-2"
    assert gene_family("TRAV23/DV6*01") in load_v_cdr12()
    assert vsim("TRAV23/DV6*01", "TRAV29/DV5*01") > 0
    ref = pl.DataFrame({"gene": ["TRB", "TRB"], "cdr3": ["CASSF"] * 2,
                        "v": ["TRBV24*01", "TRBV24/OR9-2*01"], "epitope": ["A", "B"]})
    idx = VdjdbIndex.build(ref)
    q = pl.DataFrame({"cdr3": ["CASSF"], "v": ["TRBV24*02"]})
    hits = idx.annotate(q, search_params("1,0,0,1"), gene="TRB", match_v=True)
    assert hits["epitope"].to_list() == ["A"]
