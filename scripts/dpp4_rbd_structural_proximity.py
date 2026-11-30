import math
import sys
import tempfile
import urllib

import polyclonal.pdb_utils


sys.stdout = sys.stderr = open(snakemake.log[0], "w")

pdb_id = snakemake.params.pdb_id

# chain A is DPP4, chain B is MERS RBD
with tempfile.NamedTemporaryFile() as f:
    urllib.request.urlretrieve(
        f"https://files.rcsb.org/download/{pdb_id}.pdb",
        f.name,
    )
    coords_df = polyclonal.pdb_utils.extract_atom_locations(f.name, ["A", "B"], target_atom="CA")
    
# get closest distance for each residue in chain B (RBD) to residue in chain A (DPP4)
dist_df = (
    coords_df
    .query("chain == 'B'")
    [["site", "x", "y", "z"]]
    .merge(
        (
            coords_df
            .query("chain == 'A'")
            [["site", "x", "y", "z"]]
            .rename(columns={c: f"DPP4_{c}" for c in ["site", "x", "y", "z"]})
        ),
        how="cross",
    )
    .assign(
        distance=lambda x: x.apply(
            lambda r: math.sqrt(sum((r[c] - r[f"DPP4_{c}"])**2 for c in ["x", "y", "z"])),
            axis=1,
        )
    )
    .groupby("site", as_index=False)
    .aggregate({"distance": "min"})
)

dist_df.to_csv(snakemake.output.csv, index=False, float_format="%.2f")
