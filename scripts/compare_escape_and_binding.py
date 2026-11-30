"""Compare mutation effects on escape and binding via interactive scatter plots."""

import sys

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

import itertools

import altair as alt
import pandas as pd

_ = alt.data_transformers.disable_max_rows()

phenotypes = snakemake.params.phenotypes
initial_cell_entry_slider = snakemake.params.initial_cell_entry_slider
rbd_proximal_cutoff = snakemake.params.rbd_proximal_cutoff
input_csv = snakemake.input.csv
receptor_distances_csv = snakemake.input.receptor_distances_csv
scatter_all_html = snakemake.output.scatter_all_html
scatter_binding_vs_escape = snakemake.output.scatter_binding_vs_escape

# Load and prepare data
df = pd.read_csv(input_csv)
df = df[df["wildtype"] != df["mutant"]].copy()
df["mutation"] = df["wildtype"] + df["site"].astype(str) + df["mutant"]

# Validate phenotype columns exist
missing = set(phenotypes) - set(df.columns)
if missing:
    raise ValueError(f"Columns not found in CSV: {missing}")

# ------------ Scatter chart of all vs all ---------------------------------------------

# Selections for cross-facet hover and legend filtering
mutation_selection = alt.selection_point(
    on="mouseover", empty=False, fields=["mutation"], name="mutation_hover"
)
region_selection = alt.selection_point(
    fields=["region"], bind="legend", name="region_click"
)

# Slider for minimum cell entry
entry_col = "entry in camel DPP4 cells"
entry_min = float(df[entry_col].min())
slider = alt.param(
    bind=alt.binding_range(min=entry_min, max=0, step=0.1, name="minimum entry in camel DPP4 cells: "),
    name="min_entry",
    value=initial_cell_entry_slider,
)

# Tooltip fields
tooltip_fields = [
    alt.Tooltip("mutation:N"),
    alt.Tooltip("region:N"),
] + [
    alt.Tooltip(f"{phenotypes[col]}:Q", format=".2f") for col in phenotypes
] + [
    alt.Tooltip(f"{entry_col}:Q", format=".2f"),
]

# Rename phenotype columns to display names
rename_map = {col: display for col, display in phenotypes.items() if col != display}
if rename_map:
    df = df.rename(columns=rename_map)

# Drop columns not used in chart to save space
display_names = list(phenotypes.values())
keep_cols = ["mutation", "region", entry_col] + display_names
df = df[keep_cols]

# Base chart with shared data, params, filter, and encodings
chart_base = (
    alt.Chart(df)
    .mark_circle()
    .encode(
        color=alt.condition(
            mutation_selection,
            alt.value("black"),
            alt.Color("region:N"),
        ),
        opacity=alt.when(mutation_selection, region_selection)
        .then(alt.value(1.0))
        .when(region_selection)
        .then(alt.value(0.4))
        .otherwise(alt.value(0.02)),
        strokeWidth=alt.condition(
            mutation_selection,
            alt.value(2),
            alt.value(0),
        ),
        stroke=alt.condition(
            mutation_selection,
            alt.value("black"),
            alt.value(None),
        ),
        size=alt.condition(
            mutation_selection,
            alt.value(100),
            alt.value(30),
        ),
        tooltip=tooltip_fields,
    )
    .add_params(mutation_selection, region_selection, slider)
    .transform_filter(f"datum['{entry_col}'] >= min_entry")
)

# Correlation text base: same data, params, and filters as scatter but rendered as text
corr_text_base = (
    alt.Chart(df)
    .add_params(mutation_selection, region_selection, slider)
    .transform_filter(f"datum['{entry_col}'] >= min_entry")
    .transform_filter(region_selection)
)

# Build pairwise scatter charts with correlation text overlay
charts = []
for x_name, y_name in itertools.combinations(display_names, 2):
    scatter = chart_base.encode(
        x=alt.X(f"{x_name}:Q", scale=alt.Scale(nice=False, padding=10)),
        y=alt.Y(f"{y_name}:Q", scale=alt.Scale(nice=False, padding=10)),
    )
    corr_text = (
        corr_text_base
        .transform_regression(x_name, y_name, params=True)
        .transform_calculate(
            r=alt.expr.if_(
                alt.datum["coef"][1] >= 0,
                alt.expr.sqrt(alt.datum["rSquared"]),
                -alt.expr.sqrt(alt.datum["rSquared"]),
            ),
            label='"r = " + format(datum.r, ".2f")',
        )
        .mark_text(
            align="left",
            color="dimgray",
            fontWeight=500,
            fontSize=12,
            opacity=1,
        )
        .encode(x=alt.value(5), y=alt.value(12), text=alt.Text("label:N"))
    )
    charts.append(alt.layer(scatter, corr_text).properties(width=170, height=170))

cols = 3
rows = [
    alt.hconcat(*charts[i : i + cols])
    for i in range(0, len(charts), cols)
]
combined = alt.vconcat(*rows).resolve_scale(color="shared").configure_axis(grid=False)
combined.save(scatter_all_html)

print(f"Saved all-to-all scatter chart to {scatter_all_html}")

# ------------ Scatter chart of binding vs escape ---------------------------------------

escape_col = "anti-RBD sera escape"
binding_col = "camel DPP4 binding"

binding_vs_escape_df = (
    df[["mutation", "region", entry_col, escape_col, binding_col]]
    .assign(
        site=lambda x: x["mutation"].str[1: -1].astype(int),
        has_null=lambda x: x.isnull().any(axis=1),
    )
    .query("not has_null")
    .merge(pd.read_csv(receptor_distances_csv), how="left", on="site", validate="many_to_one")
    .drop(columns=["has_null", "site"])
)

distance_slider = alt.param(
    bind=alt.binding_range(
        min=0,
        max=25,
        step=0.5,
        name="max distance to DPP4 defined as proximal: ",
    ),
    name="max_distance",
    value=rbd_proximal_cutoff,
)

binding_vs_escape_base = (
    alt.Chart(binding_vs_escape_df)
    .add_params(slider, distance_slider, mutation_selection)
    .transform_filter(alt.datum[entry_col] >= slider)
)

binding_vs_escape_scatter = (
    binding_vs_escape_base
    .encode(
        alt.X(escape_col, scale=alt.Scale(nice=False, padding=10)),
        alt.Y(binding_col, scale=alt.Scale(nice=False, padding=10)),
        strokeWidth=alt.condition(
            mutation_selection,
            alt.value(2),
            alt.value(0.75),
        ),
        size=alt.condition(
            mutation_selection,
            alt.value(120),
            alt.value(60),
        ),
        opacity=alt.condition(
            mutation_selection,
            alt.value(1),
            alt.value(0.3),
        ),
        tooltip=[
            "mutation",
            "region",
            *[alt.Tooltip(c, format=".2f") for c in [entry_col, escape_col, binding_col]],
            alt.Tooltip("distance", format=".2f", title="angstroms to DPP4"),
        ],
    )
    .mark_circle(filled=True, stroke="black", fill="gray")
)

binding_vs_escape_text = (
    binding_vs_escape_base
    .transform_regression(escape_col, binding_col, params=True, groupby=["facet_region"])
    .transform_calculate(
        r=alt.expr.if_(
            alt.datum["coef"][1] >= 0,
            alt.expr.sqrt(alt.datum["rSquared"]),
            -alt.expr.sqrt(alt.datum["rSquared"]),
        ),
        label='"r = " + format(datum.r, ".2f")',
    )
    .mark_text(
        align="left",
        color="black",
        fontWeight=500,
        fontSize=15,
        opacity=1,
    )
    .encode(x=alt.value(136), y=alt.value(10), text=alt.Text("label:N"))
)

binding_vs_escape_chart = (
    (binding_vs_escape_scatter + binding_vs_escape_text)
    .transform_calculate(
        facet_region=alt.expr.if_(
            alt.datum["region"] != "RBD",
            "non-RBD",
            alt.expr.if_(
                alt.datum["distance"] <= distance_slider,
                "RBD (DPP4 proximal)",
                "RBD (DPP4 distal)",
            ),
        ),
    )
    .properties(width=200, height=200)
    .facet(alt.Row("facet_region:N", header=alt.Header(title=None)))
    .configure_axis(grid=False, titleFontSize=16, titleFontWeight="normal", labelFontSize=12)
    .configure_header(labelFontSize=16, labelFontWeight="bold")
)

print(f"Saving to {scatter_binding_vs_escape}")
binding_vs_escape_chart.save(scatter_binding_vs_escape)
