# Using NicheCast

## Install and run an example

Run these commands in a fresh environment from the repository root. Python 3.10 or newer is required.

```sh
python -m pip install .
python -m nichecast demo demo_anchor
python -m nichecast demo demo_wide --panel wide
```

Each run uses a fixed random seed and creates four CSV files in a new directory. The synthetic counts illustrate file formats and workflow behavior. They have no biological interpretation. Use a fresh output path for each run. The commands refuse to overwrite files.

## Prepare the inputs

Process each section individually. Define fields covering comparable tissue areas. Each field needs a unique label in its section. Keep a table linking labels to coordinates for mapping predictions. The study used native instrument fields or 256 µm squares. A field ID joins cells into a group. Its text has no spatial meaning for the predictor.

1. Choose a panel and obtain its gene list with `nichecast panel --panel anchor --output genes.csv`. The default panel is `anchor`. For `wide`, pass `--panel wide` to every command.
2. Verify that the assay measures every input gene for the selected panel. Use exact case-sensitive gene symbols with no duplicates. Exclude sections with unavailable input channels. Missing channels invalidate the fit.
3. Draw up to 32 cells uniformly without replacement in each field. Record the random seed and retain cells with no detected input RNA. Sampling by cell type or RNA content changes the population represented by a field.
4. Create `cells.csv` with a header and one row per sampled cell. Include a `field` column and one column per required input gene in any order. Supply nonnegative integer molecule counts without normalization or logarithms. The predictor ignores extra columns. Exclude identifiers, metadata and measured targets from the input file.
5. For shared selection, create `sizes.csv` with two columns named `field` and `remaining_cells`. Provide a positive count of unsampled cells for each field. For instance, if a field contains 180 eligible cells and 32 were sampled, the remaining count is 148. Every field in the prediction table must occur exactly once.

The commands expect UTF-8 CSV files. Use the demo files as complete templates. Inspect the first few predictions from the demo with the Python example below.

## Python API

```python
import pandas as pd
from nichecast import panel_genes, predict, rank_fields

panel = "anchor"
genes, markers = panel_genes(panel)
cells = pd.read_csv("demo_anchor/cells.csv", dtype={"field": str}, keep_default_na=False)
sizes = pd.read_csv("demo_anchor/sizes.csv", dtype={"field": str}, keep_default_na=False)
counts = cells[list(genes)]
predictions = predict(counts, genes, cells["field"], panel=panel)
print(predictions.head())

ranked = rank_fields(
    predictions,
    sizes.set_index("field")["remaining_cells"],
    panel=panel,
    markers=["EPCAM", "MS4A1"],
    fraction=0.25,
    section="example",
)
print(ranked.loc[ranked["selected"]])
```

The first argument to `predict` accepts a numeric matrix, a pandas DataFrame or a sliceable sparse matrix such as SciPy CSR. Rows follow the order of the field IDs. Gene symbols must follow the column order. The output has one row per field and one fraction per target. The values describe detection across cells in the region. A measurement in a new region may differ from these estimates.

## Field ranking

Use `rank_fields` on one section and one panel at a time. Each field's predicted fraction for a marker is multiplied by its remaining cell count. Dividing these expected counts by the corresponding sum over fields gives each field's predicted share of all positives for the marker. The priority score averages shares over the specified markers. The default includes every predicted marker in the panel. Set `markers` to restrict the list before inspecting results.

The output is sorted by decreasing priority. The `selected` column marks the top fraction of fields, rounded up to a whole number of visits. With a budget of 0.25 and nine fields, three fields are selected. Rounded priorities use twelve decimal places. Ties use a deterministic hash of the section label, panel and field ID. Keep all labels stable for repeatable selections.

When each visit allows the same number of cells to be examined, set `remaining_cells` to that number for all fields with sufficient cells. For whole-field imaging, use the actual remaining counts. A highly populated region may have a high priority even when its positive fraction is modest.

## Verify an installation

With the package installed, run the test suite from the repository root.

```sh
python -m unittest discover -s tests -v
```

If the shell cannot find `nichecast`, use `python -m nichecast` in the same environment. Use `python -m nichecast rank --help` for all selection arguments.
