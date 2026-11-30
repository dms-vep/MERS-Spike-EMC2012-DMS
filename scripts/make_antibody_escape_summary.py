"""Make ``results/summaries/antibody_escape_summary.csv``.

Per-mutation table of mAb (4C2, LCA60) escape together with camel-DPP4 cell entry and
receptor binding, used by the notebooks in ``manual_analyses/``.

This is deliberately NOT a ``summaries_config.yml`` entry: the pipeline's ``summary``
notebook applies one ``min_times_seen`` / ``min_frac_models`` / alphabet to every column,
but this table needs mAb escape to be unfiltered (all mutations, incl. ``*`` and ``-``).

The table is an outer merge of:

  * mAb escape (``escape_mean`` from ``results/antibody_escape/averages``), unfiltered.
  * entry, binding, ``sequential_site`` and ``region`` taken from
    ``results/summaries/summary_of_phenotypes.csv`` (which applies the usual
    ``times_seen`` / std / fraction-of-selections filters and the 20-amino-acid
    alphabet, and includes wildtype rows with entry = binding = 0).

Consequently ``sequential_site`` and ``region`` are empty for mutations that have mAb
escape but no row in ``summary_of_phenotypes.csv`` (e.g. ``*``, ``-``, or mutations
failing the entry and binding filters).

Run after ``summary_of_phenotypes`` has been made. Reads only existing result CSVs and
does not rerun any upstream pipeline step.
"""

import pandas as pd

KEYS = ["site", "wildtype", "mutant"]
ANTIBODIES = ["4C2", "LCA60"]
PHENOTYPE_COLS = [
    "entry in 293T_camel_DPP4 cells",
    "receptor binding",
    "sequential_site",
    "region",
]

ANTIBODY_CSV = "results/antibody_escape/averages/{antibody}_mut_effect.csv"
PHENOTYPES_CSV = "results/summaries/summary_of_phenotypes.csv"
OUTPUT_CSV = "results/summaries/antibody_escape_summary.csv"

escape = None
for antibody in ANTIBODIES:
    df = (
        pd.read_csv(ANTIBODY_CSV.format(antibody=antibody))[KEYS + ["escape_mean"]]
        .rename(columns={"escape_mean": antibody})
        .dropna(subset=[antibody])
    )
    escape = df if escape is None else escape.merge(df, on=KEYS, how="outer")

phenotypes = pd.read_csv(PHENOTYPES_CSV)[KEYS + PHENOTYPE_COLS]

df = (
    escape.merge(phenotypes, on=KEYS, how="outer", validate="one_to_one")
    .sort_values(["site", "mutant"])
    .reset_index(drop=True)[KEYS + ANTIBODIES + PHENOTYPE_COLS]
)

df.to_csv(OUTPUT_CSV, index=False)
print(f"Wrote {len(df)} rows to {OUTPUT_CSV}")
