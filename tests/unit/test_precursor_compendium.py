"""Empty display states of the precursor notebook without downloads or scoring."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import polars as pl
import pytest


def test_precursor_cells_handle_empty_and_zero_mass_inputs():
    pytest.importorskip('marimo')
    pytest.importorskip('matplotlib').use('Agg')
    import matplotlib.pyplot as plt

    path = Path(__file__).resolve().parents[2] / 'docs/notebooks/precursor_compendium.py'
    spec = importlib.util.spec_from_file_location('precursor_demo', path)
    notebook = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(notebook)
    cells = list(notebook.app._cell_manager.cells())
    display = SimpleNamespace(md=lambda output: output)
    chain = SimpleNamespace(value='TRB')
    peptide = SimpleNamespace(value='NO_MATCH')
    _, matched = next(cell for cell in cells if 'ratio' in cell.defs).run(
        arm=SimpleNamespace(value=('human', 'arda', 'TRB')),
        est=pl.DataFrame({'species': ['human'], 'source': ['arda'], 'chain': ['TRB'],
                          'measured_per_1e6': [0.], 'union': [1e-6]}),
        estimator=SimpleNamespace(value='union'), pl=pl)
    assert matched['pred'].size == matched['meas'].size == matched['ratio'].size == 0
    assert matched['arm_df'].height == 1 and matched['comparisons'].is_empty()
    compare = next(cell for cell in cells if {'pred', 'ratio', 'mo'} <= cell.refs)
    text, _ = compare.run(mo=display, np=np, **{k: matched[k] for k in ('pred', 'ratio', 'meas')})
    assert 'No positive measured' in text
    comparison_plot = next(cell for cell in cells if {'pred', 'comparisons'} <= cell.refs)
    figure, _ = comparison_plot.run(estimator=SimpleNamespace(value='union'),
                                    **{k: matched[k] for k in ('pred', 'meas', 'comparisons', 'ch', 'md', 'sp')})
    assert any('No positive measured' in note.get_text() for note in figure.axes[0].texts)
    plt.close(figure)
    text, _ = compare.run(mo=display, np=np, pred=np.array([2., 3.]), meas=np.array([1., 2.]),
                          ratio=np.array([2., 1.5]))
    assert '1.75×' in text and 'Spearman ρ = **1.000**' in text

    census = next(cell for cell in cells if {'obs', 'u'} <= cell.refs)
    for n in (0, 2):
        text, _ = census.run(chain_pick=chain, epitope_census=peptide, mo=display, obs=0.,
                             u={'n_seqs': n, 'n_union': n, 'union': 0., 'naive_sum': 0., 'overlap': 0.})
        assert ('No eligible junctions' if n == 0 else 'Mass fraction unavailable') in text
    histogram = next(cell for cell in cells if 'fig2' in cell.defs)
    summary = next(cell for cell in cells if {'p_nz', 'mo', 'p'} <= cell.refs)
    for junctions, p in [([], np.array([])), (['CASAF'], np.array([0.]))]:
        _, values = histogram.run(chain_pick=chain, epitope=peptide, js=junctions, np=np,
                                  p_nz=np.array([]), plt=plt)
        assert any('No positive' in note.get_text() for note in values['ax2'].texts)
        plt.close(values['fig2'])
        text, _ = summary.run(mo=display, np=np, p=p, p_nz=np.array([]))
        assert ('No eligible junctions' if not junctions else 'No junctions have positive') in text
