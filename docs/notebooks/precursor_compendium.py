"""Does the recombination model predict a measured naive precursor frequency?

A marimo notebook. Run it with::

    marimo edit docs/notebooks/precursor_compendium.py

The measured and predicted comparison tables come from the Hugging Face mirror.
The interactive ball census and Pgen diagnostics run freshly on the selected reference
junctions, using one native thread. Install `vdjmatch[precursor,notebook]` first.
"""

import marimo
import os

os.environ["POLARS_MAX_THREADS"] = "1"

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        # Precursor frequency: prediction against measurement

        `F(e)` estimates the fraction of a naive repertoire that can see an epitope. Other
        laboratories have measured that quantity directly — tetramer and dextramer enrichment of
        unexposed donors, umbilical cord blood, naive mice — so this is a comparison against the
        estimand itself rather than against a proxy.

        Two tables, kept deliberately apart:

        | | provenance |
        |---|---|
        | `load_compendium()` | **experimental** — what a laboratory counted |
        | `load_estimates()` | **derived** — a mass under a generative recombination model |

        Both live at `isalgo/airr_benchmark` under `vdjmatch/precursor_freq/`.
        """
    )
    return


@app.cell
def _():
    import marimo as mo
    import numpy as np
    import polars as pl

    from vdjmatch.precursor import load_compendium, load_estimates

    comp = load_compendium()      # measured, naive, one row per published record
    est = load_estimates()        # predicted, one row per (species, model, chain, epitope)
    return comp, est, load_compendium, load_estimates, mo, np, pl


@app.cell(hide_code=True)
def _(comp, est, mo):
    mo.md(
        f"""
        ## What is in the tables

        **{comp.height} measured rows**, {comp["study"].n_unique()} studies, tracing to
        **{comp["lab"].n_unique()} originating laboratories** — one of the studies is a review,
        and its rows carry the laboratory that made them in `lab`, so the corpus is countable by
        laboratory rather than by paper.

        **{est.height} predictions**, over {est["epitope_seq"].n_unique()} epitopes, scored under
        both bundled model sets where the species allows it.
        """
    )
    return


@app.cell
def _(comp, pl):
    # The measured axis, by species and subset. `freq_per_1e6_naive` is the harmonized column:
    # cells per million of the *naive* compartment, not per total CD8.
    coverage = (
        comp.group_by(["species", "subset"])
        .agg(
            pl.col("lab").n_unique().alias("labs"),
            pl.col("epitope_seq").filter(pl.col("epitope_seq") != "").n_unique().alias("epitopes"),
            pl.len().alias("rows"),
            pl.col("freq_per_1e6_naive").median().round(2).alias("median_per_1e6"),
        )
        .sort(["species", "subset"])
    )
    coverage
    return (coverage,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        ## Agreement, per epitope

        Both axes in cells per million of the naive compartment, so the diagonal is the ideal. The
        estimator columns are repertoire *fractions*, hence the `1e6`.

        Pick the arm and the estimator:
        """
    )
    return


@app.cell
def _(est, mo):
    arm = mo.ui.dropdown(
        options={f"{s} / {m} / {c}": (s, m, c)
                 for s, m, c in est.select(["species", "source", "chain"]).unique().sort(
                     ["species", "source", "chain"]).iter_rows()},
        value="human / arda / TRB",
        label="arm",
    )
    estimator = mo.ui.dropdown(
        options=["observed_mass", "union", "retained", "occupancy"],
        value="occupancy", label="estimator",
    )
    mo.hstack([arm, estimator], justify="start", gap=2)
    return arm, estimator


@app.cell
def _(arm, est, estimator, pl):
    sp, md, ch = arm.value
    arm_df = est.filter(
        (pl.col("species") == sp) & (pl.col("source") == md) & (pl.col("chain") == ch)
        & pl.col(estimator.value).is_finite() & (pl.col(estimator.value) > 0)
    )
    comparisons = arm_df.filter(pl.col("measured_per_1e6").is_finite() & (pl.col("measured_per_1e6") > 0))

    pred = comparisons[estimator.value].to_numpy() * 1e6
    meas = comparisons["measured_per_1e6"].to_numpy()
    ratio = pred / meas
    return arm_df, ch, comparisons, md, meas, pred, ratio, sp


@app.cell
def _(meas, mo, np, pred, ratio):
    from scipy.stats import spearmanr

    if not ratio.size:
        _message = "No positive measured and predicted frequencies for this selection."
    else:
        _rho = spearmanr(pred, meas) if len(pred) > 1 and np.ptp(pred) and np.ptp(meas) else None
        _correlation = (
            f"Spearman ρ = **{_rho.statistic:.3f}** (p = {_rho.pvalue:.3g})"
            if _rho is not None else "Spearman correlation unavailable"
        )
        _message = f"""
            **n = {len(pred)} epitopes** &nbsp;·&nbsp; {_correlation}

            median predicted/measured = **{np.median(ratio):.3g}×** &nbsp;·&nbsp;
            spread (max/min) = **{ratio.max() / ratio.min():.0f}×**

            The median ratio describes the typical multiplicative offset. The range of ratios shows
            how much agreement varies between the displayed epitopes.
            """
    mo.md(_message)
    return


@app.cell
def _(ch, comparisons, estimator, md, meas, pred, sp):
    import matplotlib.pyplot as plt

    _fig, _ax = plt.subplots(figsize=(5.2, 5.0))
    if pred.size:
        _lo = min(pred.min(), meas.min()) * 0.4
        _hi = max(pred.max(), meas.max()) * 2.5
        _ax.plot([_lo, _hi], [_lo, _hi], ls="--", lw=1, color="#666666", label="y = x")
        _ax.scatter(pred, meas, s=34, color="#1b9e77" if ch == "TRA" else "#d95f02",
                    edgecolor="white", linewidth=0.5, zorder=3)
        for _x, _y, _epitope in zip(pred, meas, comparisons["epitope_seq"]):
            _ax.annotate(_epitope, (_x, _y), fontsize=6, alpha=0.75,
                         xytext=(3, 3), textcoords="offset points")
        _ax.set(xscale="log", yscale="log", xlim=(_lo, _hi), ylim=(_lo, _hi),
                xlabel=f"predicted {estimator.value}  (per 10⁶ naive)",
                ylabel="measured naive frequency  (per 10⁶ naive)",
                title=f"{sp} · {md} · {ch}")
        _ax.legend(frameon=False, loc="upper left", fontsize=8)
        _ax.grid(alpha=0.25, which="major")
    else:
        _ax.text(0.5, 0.5, "No positive measured and predicted frequencies", ha="center")
        _ax.set_axis_off()
    _fig.tight_layout()
    _fig
    return (plt,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        ## What else the `Pgen` distribution and the junction count give you

        The estimators above are one summary of a cognate set. The same two inputs — the `Pgen`
        spectrum and how many junctions were catalogued — answer several other questions, and they
        are not interchangeable.
        """
    )
    return


@app.cell
def _(arm_df, pl):
    # The share of the one-substitution ball's mass that the catalogued junctions already carry.
    # `union` is exact -- it never enumerates -- so this is available for every epitope at once.
    seen = (
        arm_df.select(
            "epitope_seq",
            pl.col("n_junctions").alias("catalogued"),
            pl.when(pl.col("union") > 0).then(pl.col("observed_mass") / pl.col("union"))
              .round(4).alias("seen_mass_frac"),
            (pl.col("union") * 1e6).round(3).alias("union_per_1e6"),
            (pl.col("observed_mass") * 1e6).round(3).alias("observed_per_1e6"),
        )
        .sort("seen_mass_frac")
    )
    seen
    return (seen,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        `union_mass(..., count_members=True)` returns the number of distinct members in the
        Hamming ball. Subtract the number of observed junctions to count the uncatalogued
        candidates in that ball.
        """
    )
    return


@app.cell
def _(chain_pick, epitope_census, mo):
    mo.hstack([epitope_census, chain_pick], justify="start", gap=2)
    return


@app.cell
def _(mo):
    epitope_census = mo.ui.text(value="GILGFVFTL", label="epitope for the ball census")
    return (epitope_census,)


@app.cell
def _(chain_pick, epitope_census, pl):
    from vdjmatch import db as _db
    from vdjmatch.precursor import (
        check_junctions as _check,
        load_model as _load_model,
        observed_mass as _observed_mass,
        union_mass as _union_mass,
    )

    _frame = _db.load(asset="slim", species="HomoSapiens", gene=chain_pick.value)
    _js, _ = _check(_frame.filter(pl.col("epitope") == epitope_census.value)["cdr3"]
                    .unique().to_list())
    _js = sorted(set(_js))
    _model = _load_model(chain_pick.value, source="arda", organism="human") if _js else None
    u = _union_mass(_model, _js, r=1, count_members=True, threads=1)
    obs = _observed_mass(_model, _js, threads=1)
    return _check, _db, _frame, _js, _load_model, _model, _observed_mass, _union_mass, obs, u


@app.cell(hide_code=True)
def _(chain_pick, epitope_census, mo, obs, u):
    _uncat = None if u["n_union"] is None else u["n_union"] - u["n_seqs"]
    _prefix = "No eligible junctions for this selection." if not u["n_seqs"] else ""
    _mass_fraction = (
        f"The catalogued junctions carry **{obs / u['union']:.1%}** of the neighbourhood's mass."
        if u["union"] > 0 else "Mass fraction unavailable because the ball has zero generation mass."
    )
    mo.md(
        f"""
        {_prefix}

        **`{epitope_census.value}` · {chain_pick.value}** — {u["n_seqs"]:,} catalogued junctions,
        {"" if _uncat is None else f"{u['n_union']:,} in the one-substitution ball, so "}
        **{"too many to enumerate" if _uncat is None else f"{_uncat:,} uncatalogued"}** candidate
        neighbours.

        - ball mass `union` = **{u["union"]:.3g}** &nbsp;·&nbsp; catalogued mass
          `observed_mass` = **{obs:.3g}**. {_mass_fraction}
        - naive per-sequence sum would have been {u["naive_sum"]:.3g}, so overlap between the balls
          double-counts **{u["overlap"]:.1%}** of it. Cognate TCRs are near-duplicates by
          construction, so their balls overlap and the *union* is the correct object — the sum is
          not.

        The census describes the finite ball. Extrapolation beyond the catalogued set uses a model
        of repeat reports across capture units. With generation probability `p`, `N` capture units
        and fitted capture scale `θ`, the inclusion probability is `π = 1 − exp(−Nθp)`. The
        Horvitz–Thompson mass weight `p/π` approaches `1/(Nθ)` at small `p`. The richness weight
        `1/π` grows without bound, making the extrapolated count sensitive to rare junctions.
        """
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        ## The spread inside one cognate set

        There is no "typical" member of a cognate set, which is why no estimator here uses a mean.
        Scoring one epitope's junctions directly shows the range: generation probabilities inside a
        single specificity group span a median 7.8 decades on TRA and 8.9 on TRB.
        """
    )
    return


@app.cell
def _(mo):
    epitope = mo.ui.text(value="NLVPMVATV", label="epitope (VDJdb)")
    chain_pick = mo.ui.dropdown(options=["TRB", "TRA"], value="TRB", label="chain")
    mo.hstack([epitope, chain_pick], justify="start", gap=2)
    return chain_pick, epitope


@app.cell
def _(chain_pick, epitope, np, pl):
    from vdjmatch import db
    from vdjmatch.precursor import check_junctions, load_model, pgen

    frame = db.load(asset="slim", species="HomoSapiens", gene=chain_pick.value)
    js = (frame.filter(pl.col("epitope") == epitope.value)["cdr3"].unique().to_list())
    js, dropped = check_junctions(js)
    model = load_model(chain_pick.value, source="arda", organism="human") if js else None
    p = np.asarray(pgen(model, sorted(set(js)), threads=1), dtype=float)
    p_nz = p[np.isfinite(p) & (p > 0)]
    return check_junctions, db, dropped, frame, js, load_model, model, p, p_nz, pgen


@app.cell
def _(chain_pick, epitope, js, np, p_nz, plt):
    fig2, ax2 = plt.subplots(figsize=(5.6, 3.4))
    _title = f"{epitope.value} · {chain_pick.value} · n = {len(js):,} junctions"
    if p_nz.size:
        _log_p = np.log10(p_nz)
        ax2.hist(_log_p, bins=40, color="#7570b3", edgecolor="white", linewidth=0.4)
        _title += f", {np.ptp(_log_p):.1f} decades"
    else:
        ax2.text(0.5, 0.5, "No positive Pgen values", ha="center", transform=ax2.transAxes)
    ax2.set(xlabel="log₁₀ Pgen", ylabel="junctions", title=_title)
    ax2.grid(alpha=0.25)
    fig2.tight_layout()
    fig2
    return ax2, fig2


@app.cell(hide_code=True)
def _(mo, np, p, p_nz):
    order = np.sort(p_nz)[::-1]
    if not p.size:
        _message = "No eligible junctions for this selection."
    elif not p_nz.size:
        _message = f"No junctions have positive Pgen. {int((p == 0).sum())} score exactly zero."
    else:
        _message = f"""
            **{len(p_nz):,} junctions score a non-zero `Pgen`**, spanning
            **{np.ptp(np.log10(p_nz)):.1f} decades** and {int((p == 0).sum())} score exactly zero.

            The highest-scoring tenth of the nonzero junctions contributes
            **{order[: max(1, len(order) // 10)].sum() / order.sum():.1%}** of the generation mass.
            In a size-biased model with `n` independent draws proportional to cognate junction
            frequencies `π`, the expected sum of the drawn frequencies is `n·(Σπ²)/F`, where
            `F = Σπ` is the total cognate frequency. The sum depends on sampling depth and the
            concentration of frequencies. A zero under the selected recombination model contributes
            zero generation mass.
            """
    mo.md(_message)
    return (order,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        r"""
        ## From a mass to a number of cells

        `F(e)` is the modeled repertoire fraction that recognises epitope `e`. For
        `n_eff` independent opportunities, the Poisson occupancy model has mean
        `n_eff × F(e)`. Its upper tail gives the probability of at least `k` precursors
        under that model.
        """
    )
    return


@app.cell
def _(mo):
    f_slider = mo.ui.slider(start=-7.0, stop=-3.0, step=0.1, value=-5.0,
                            label="log₁₀ F(e)", show_value=True)
    k_slider = mo.ui.slider(start=1, stop=20, step=1, value=1,
                            label="k (precursors needed)", show_value=True)
    mo.hstack([f_slider, k_slider], justify="start", gap=2)
    return f_slider, k_slider


@app.cell
def _(f_slider, k_slider, mo):
    from vdjmatch.precursor import N_T_CELLS, expected_cells, p_at_least

    f = 10 ** f_slider.value
    n_eff = 0.02 * N_T_CELLS          # naive CD8 is a fraction of the 1e11 total
    cells = expected_cells(f, n_cells=n_eff)
    prob = p_at_least(f, n_eff=n_eff, k=k_slider.value)
    mo.md(
        f"""
        The illustration uses `F = {f:.3g}` and a naive pool of `{n_eff:.2g}` cells.
        It sets the independent-opportunity count to the same value.

        - expected precursors: **{cells:,.0f}**
        - P(at least {k_slider.value}) = **{prob:.4g}**

        Move the frequency and precursor-count sliders to see how the expected count and
        occupancy change. An assay response also depends on factors outside this model.
        """
    )
    return N_T_CELLS, cells, expected_cells, f, n_eff, p_at_least, prob


if __name__ == "__main__":
    app.run()
