import marimo

__generated_with = "0.23.1"
app = marimo.App(width="full")


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Plot neutralization titer data
    """)
    return


@app.cell
def _():
    # read the data

    import math
    import os

    import marimo as mo

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.offsetbox import (
        AnchoredOffsetbox,
        HPacker,
        TextArea,
        VPacker,
    )
    from matplotlib.ticker import NullFormatter

    import neutcurve

    import pandas as pd

    plotsdir = "plots"
    os.makedirs(plotsdir, exist_ok=True)

    virus_order = [
        "unmutated",
        "Q1020R",
        "Q833R Q1020R",
        "V374F Q833R Q1020R",
        "Q522H Q833R Q1020R",
        "N166Y Q833R Q1020R",
        "D510G Q1020R",
        "Q1020R Q1056R",
        "I529T Q1020R",
        "I529T R629H Q1020R",
        "S137R V530L Q1020R",  
    ]

    variant_to_strain = {
        "unmutated": "HCoV-EMC",
        "Q1020R": ["KSA-CAMEL-378", "KOR/CNUH_SNU/038_06_2015"],
        "Q833R Q1020R": "Jeddah_C7149/KSA/2014-04-05",
        "V374F Q833R Q1020R": "Jeddah_C8965/KSA/2014",
        "Q522H Q833R Q1020R": "Jeddah_C9313/KSA/2014",
        "N166Y Q833R Q1020R": "Jeddah_C7554/KSA/2014",
        "D510G Q1020R": "KOR/Seoul/050-1-2015",
        "Q1020R Q1056R": "KOREA/Seoul/163-1-2015",
        "I529T Q1020R": "KOR/Seoul/169-2015",
        "I529T R629H Q1020R": "KOR/KNIH/042_05_2015",
        "S137R V530L Q1020R": "KOR/KNIH/002_05_2015",     
    }

    data = (
        pd.read_csv("fraction_infectivities.csv")
        .query("concentration > 0")
        .replace(
            {"condition": {"cDPP4": "camel DPP4", "hDPP4": "human DPP4"}}
        )
    )

    assert set(virus_order) == set(data["variant"])
    assert set(variant_to_strain) == set(virus_order)

    def strain_str(variant):
        strain = variant_to_strain[variant]
        if isinstance(strain, list):
            strain = ", ".join(strain)
        return strain

    condition_scale = {
        "anti-RBD serum": "serum dilution",
        "camel DPP4": "μg/ml",
        "human DPP4": "μg/ml",
    }
    assert set(condition_scale) == set(data["condition"]), (
        f"condition_scale keys {set(condition_scale)} != "
        f"conditions {set(data['condition'])}"
    )

    fits = neutcurve.CurveFits(
        data,
        virus_col="variant",
        serum_col="condition",
        fixslope=[0.5, 2],
    )
    return (
        AnchoredOffsetbox,
        HPacker,
        NullFormatter,
        TextArea,
        VPacker,
        condition_scale,
        fits,
        math,
        mo,
        os,
        plotsdir,
        plt,
        strain_str,
        virus_order,
    )


@app.cell
def _(
    AnchoredOffsetbox,
    TextArea,
    VPacker,
    fits,
    mo,
    os,
    plotsdir,
    strain_str,
    virus_order,
):
    # Plot neutralization curves

    _ncol = 5
    _mutants = [v for v in virus_order if v != "unmutated"]
    for _condition in fits.sera:
        _plots = {}
        for _i, _mutant in enumerate(_mutants):
            _irow, _icol = divmod(_i, _ncol)
            _plots[(_irow, _icol)] = (
                _mutant,
                [
                    {
                        "serum": _condition,
                        "virus": "unmutated",
                        "replicate": "average",
                        "label": f"unmutated ({strain_str('unmutated')})",
                        "color": "gray",
                        "marker": "o",
                    },
                    {
                        "serum": _condition,
                        "virus": _mutant,
                        "replicate": "average",
                        "label": "indicated variant",
                        "color": "orange",
                        "marker": "o",
                    },
                ],
            )
        _fig, _axes = fits.plotGrid(
            _plots,
            widthscale=0.95,
            heightscale=0.95,
        )
        for (_irow, _icol), (_mutant, _) in _plots.items():
            _ax = _axes[_irow, _icol]
            _ax.set_title("")
            _stack = VPacker(
                children=[
                    TextArea(_mutant, textprops=dict(size=11, ha="center")),
                    TextArea(
                        strain_str(_mutant),
                        textprops=dict(size=8, ha="center"),
                    ),
                ],
                align="center",
                pad=0,
                sep=1,
            )
            _ax.add_artist(
                AnchoredOffsetbox(
                    loc="lower center",
                    child=_stack,
                    frameon=False,
                    bbox_to_anchor=(0.5, 1.0),
                    bbox_transform=_ax.transAxes,
                    pad=0,
                    borderpad=0,
                )
            )
        _fig.tight_layout(rect=[0, 0, 1, 0.93])
        _fig.suptitle(_condition, size=18)
        mo.output.append(_fig)
        _plotfile = os.path.join(plotsdir, f"neuts_{_condition.replace(' ', '_')}.svg")
        mo.output.append(f"Saving above figure to {_plotfile}")
        _fig.savefig(_plotfile)
    return


@app.cell
def _(fits):
    # compute IC50s
    ic50s = (
        fits.fitParams()
        .query("replicate == 'average'")
        .rename(columns={"serum": "condition", "virus": "variant"})
        [["condition", "variant", "ic50"]]
    )
    return (ic50s,)


@app.cell
def _(
    AnchoredOffsetbox,
    HPacker,
    NullFormatter,
    TextArea,
    condition_scale,
    ic50s,
    math,
    mo,
    os,
    plotsdir,
    plt,
    strain_str,
    virus_order,
):
    # Summarize IC50s

    def _nice_log_ticks(lo, hi, max_n=3):
        cands = []
        for k in range(
            int(math.floor(math.log10(lo))) - 1,
            int(math.ceil(math.log10(hi))) + 2,
        ):
            for s in (1, 2, 3, 5, 7):
                v = s * 10 ** k
                if lo <= v <= hi:
                    cands.append(v)
        if len(cands) <= max_n:
            return cands
        idxs = sorted(
            {round(i * (len(cands) - 1) / (max_n - 1)) for i in range(max_n)}
        )
        return [cands[i] for i in idxs]

    _conditions = list(ic50s["condition"].unique())
    _y_positions = list(range(len(virus_order)))
    _variant_to_y = {v: i for i, v in enumerate(virus_order)}

    _fig, _axes = plt.subplots(
        1,
        len(_conditions),
        sharey=True,
        figsize=(2.16 * len(_conditions) + 5, 0.25 * len(virus_order) + 1),
    )
    if len(_conditions) == 1:
        _axes = [_axes]

    _pad_frac = 0.1
    for _ax, _condition in zip(_axes, _conditions):
        _sub = ic50s[ic50s["condition"] == _condition]
        _ys = [_variant_to_y[v] for v in _sub["variant"]]
        _xs = _sub["ic50"].to_numpy()
        _ax.plot(_xs, _ys, "o", color="black")
        _ax.set_xscale("log")
        _log_lo, _log_hi = math.log10(_xs.min()), math.log10(_xs.max())
        _pad = (_log_hi - _log_lo) * _pad_frac
        _xmin, _xmax = 10 ** (_log_lo - _pad), 10 ** (_log_hi + _pad)
        _ax.set_xlim(_xmin, _xmax)
        _ticks = _nice_log_ticks(_xmin, _xmax, max_n=3)
        _ax.set_xticks(_ticks)
        _ax.set_xticklabels([f"{v:g}" for v in _ticks])
        _ax.xaxis.set_minor_formatter(NullFormatter())
        _ax.tick_params(axis="x", which="major", labelsize=8)
        _ax.set_title(_condition)
        _ax.set_xlabel(condition_scale[_condition])
        _ax.grid(True, axis="x", which="both", alpha=0.3)

    _axes[0].set_yticks(_y_positions)
    _axes[0].set_yticklabels([""] * len(virus_order))
    _axes[0].tick_params(axis="y", which="both", left=True, labelleft=False)
    for _y_pos, _variant in zip(_y_positions, virus_order):
        _stack = HPacker(
            children=[
                TextArea(_variant, textprops=dict(size=10)),
                TextArea(
                    f"({strain_str(_variant)})",
                    textprops=dict(size=7),
                ),
            ],
            align="baseline",
            pad=0,
            sep=3,
        )
        _axes[0].add_artist(
            AnchoredOffsetbox(
                loc="center right",
                child=_stack,
                frameon=False,
                bbox_to_anchor=(-0.01, _y_pos),
                bbox_transform=_axes[0].get_yaxis_transform(),
                pad=0,
                borderpad=0,
            )
        )
    _axes[0].invert_yaxis()

    _fig.tight_layout()
    mo.output.append(_fig)
    _plotfile = os.path.join(plotsdir, "ic50s.svg")
    mo.output.append(f"Saving above figure to {_plotfile}")
    _fig.savefig(_plotfile)
    return


@app.cell
def _(NullFormatter, fits, ic50s, math, mo, os, plotsdir, plt):
    # Now make plots of log fold change in IC50s

    fold_changes_to_plot = {
        # Jeddah outbreak
        "KSA-CAMEL-378 + Q833R": ["Q1020R", "Q833R Q1020R"],
        "Jeddah_C7149/KSA/2014-04-05 + V374F": ["Q833R Q1020R", "V374F Q833R Q1020R"],
        "Jeddah_C7149/KSA/2014-04-05 + Q522H": ["Q833R Q1020R", "Q522H Q833R Q1020R"],
        "Jeddah_C7149/KSA/2014-04-05 + N166Y": ["Q833R Q1020R", "N166Y Q833R Q1020R"],
        # Korea outbreak
        "KOR/CNUH_SNU/038_06_2015 + Q1056R": ["Q1020R", "Q1020R Q1056R"],
        "KOR/CNUH_SNU/038_06_2015 + I529T": ["Q1020R", "I529T Q1020R"],
        "KOR/Seoul/169-2015 + R629H": ["I529T Q1020R", "I529T R629H Q1020R"],
        "KOR/CNUH_SNU/038_06_2015 + D510G": ["Q1020R", "D510G Q1020R"],
        "KOR/CNUH_SNU/038_06_2015 + S137R/V530L": ["Q1020R", "S137R V530L Q1020R"],
    }

    def _nice_log_ticks(lo, hi, max_n=5):
        cands = []
        for k in range(
            int(math.floor(math.log10(lo))) - 1,
            int(math.ceil(math.log10(hi))) + 2,
        ):
            for s in (1, 2, 3, 5, 7):
                v = s * 10 ** k
                if lo <= v <= hi:
                    cands.append(v)
        if len(cands) <= max_n:
            return cands
        idxs = sorted(
            {round(i * (len(cands) - 1) / (max_n - 1)) for i in range(max_n)}
        )
        return [cands[i] for i in idxs]

    _conditions = list(fits.sera)
    _palette = {
        "anti-RBD serum": "#E69F00",
        "camel DPP4": "#56B4E9",
        "human DPP4": "#009E73",
    }
    assert set(_palette) == set(_conditions), (
        f"palette keys {set(_palette)} != conditions {set(_conditions)}"
    )

    _labels = list(fold_changes_to_plot)
    _n_cond = len(_conditions)
    _bar_h = 0.8 / _n_cond

    _fig, _ax = plt.subplots(
        figsize=(6, (0.45 * len(_labels) + 1.5) * 0.85)
    )
    for _spine in _ax.spines.values():
        _spine.set_color("gray")
    _ax.tick_params(color="gray", which="both")
    _all_fc = []
    for _i, _label in enumerate(_labels):
        _bg, _cmp = fold_changes_to_plot[_label]
        for _j, _condition in enumerate(_conditions):
            _bg_ic50 = ic50s.loc[
                (ic50s["condition"] == _condition)
                & (ic50s["variant"] == _bg),
                "ic50",
            ].iloc[0]
            _cmp_ic50 = ic50s.loc[
                (ic50s["condition"] == _condition)
                & (ic50s["variant"] == _cmp),
                "ic50",
            ].iloc[0]
            _fc = _cmp_ic50 / _bg_ic50
            _y_pos = _i + (_j - (_n_cond - 1) / 2) * _bar_h
            _ax.barh(
                _y_pos,
                _fc - 1,
                height=_bar_h * 0.9,
                left=1,
                color=_palette[_condition],
                label=_condition if _i == 0 else None,
            )
            _all_fc.append(_fc)

    _ax.set_xscale("log")
    _ax.set_xlabel("fold change in neutralization IC50")
    _ax.axvline(1, color="black", linewidth=0.8)
    _ax.set_yticks(range(len(_labels)))
    _ax.set_yticklabels(_labels)
    _ax.invert_yaxis()

    _log_lo = math.log10(min(min(_all_fc), 1.0))
    _log_hi = math.log10(max(max(_all_fc), 1.0))
    _pad = max((_log_hi - _log_lo) * 0.1, 0.05)
    _xmin, _xmax = 10 ** (_log_lo - _pad), 10 ** (_log_hi + _pad)
    _ax.set_xlim(_xmin, _xmax)
    _ticks = _nice_log_ticks(_xmin, _xmax, max_n=5)
    _ax.set_xticks(_ticks)
    _ax.set_xticklabels([f"{v:g}" for v in _ticks])
    _ax.xaxis.set_minor_formatter(NullFormatter())

    _ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.2, 1.02),
        ncol=len(_conditions),
        frameon=False,
        handlelength=1.0,
        handletextpad=0.5,
        columnspacing=1.5,
    )
    _fig.tight_layout()
    mo.output.append(_fig)
    _plotfile = os.path.join(plotsdir, "mutation_effects.svg")
    mo.output.append(f"Saving above figure to {_plotfile}")
    _fig.savefig(_plotfile)
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
