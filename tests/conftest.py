"""Keep the in-process unit-test table pool within the smallest API budget."""
import os

os.environ.setdefault("POLARS_MAX_THREADS", "1")


def native_per_input_geometry():
    """True when seqtree accepts per-query position weights.

    A real call, not a docstring search: the signature text is documentation,
    so sniffing it passes when the keyword is merely mentioned and fails when
    the binding is rebuilt with a different docstring, in both cases without
    touching the capability under test.
    """
    from seqtree import gapblock

    try:
        gapblock.gapblock_count_batch(["CASSF"], ["CASSF"], [[0]], query_position_weights=[[1.0] * 5])
    except TypeError:
        return False
    except Exception:
        # The capability exists; this toy call failing for any other reason is
        # not what this probe answers.
        return True
    return True


def maxima_table(query_ids, scores, labels, null_source):
    """Run one complete score block through the production maxima collector."""
    import numpy as np
    import polars as pl
    from vdjmatch.runner.scoring import _collect_neighborhood

    queries = pl.DataFrame({"query_id": query_ids})
    blocks = [(np.arange(queries.height), scores)]
    return _collect_neighborhood(queries, blocks, labels, null_source, maxima_only=True)[1]
