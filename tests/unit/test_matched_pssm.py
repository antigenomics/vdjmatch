"""One positional predicate for target and control, with original evidence preserved."""
import math
import json
from pathlib import Path
import polars as pl
import pytest
from seqtree import Index
from vdjmatch.match.unified import historical_pssm_extension
from test_historical_pssm_extension import _penalty


def test_matched_kernel_includes_original_edges_with_same_control_cdf():
    q='CASSLGQAYEQYF';old=q[:-2]+'AF';gapped=q[:6]+'A'+q[6:]
    queries=pl.DataFrame({'query_id':['q','dup'],'cdr3':[q,q],'v':['TRBV19']*2})
    refs=pl.DataFrame({'cdr3':[q,old,gapped],'v':['TRBV19']*3})
    control=Index.build([q,q,old,gapped])
    result=historical_pssm_extension(queries,refs,control,threads=1,matched_background=True)
    expected=0
    for r in [old,gapped]:
        penalty=_penalty(q,r)
        nc=sum(c!=q and _penalty(q,c)<=penalty for c in [q,old,gapped])
        expected+=math.exp(-penalty/400)/max(nc,.01)
    assert result['gapped_density'].to_list()==pytest.approx([expected,expected])
    assert result['gapped_edges_same_v'].to_list()==[2,2]
    original=historical_pssm_extension(queries,refs,control,threads=1)
    assert original['gapped_edges_same_v'].to_list()==[1,1]
    for threads in [4]:
        other=historical_pssm_extension(queries,refs,control,threads=threads,matched_background=True)
        assert result.equals(other)
    broader=historical_pssm_extension(queries,refs,control,matched_background=True,kernel_scale=800)
    assert broader['gapped_density'][0]>result['gapped_density'][0]
    for scale in [0,-1,float('inf'),float('nan'),True]:
        with pytest.raises(ValueError,match='kernel_scale'):
            historical_pssm_extension(queries,refs,control,matched_background=True,kernel_scale=scale)


