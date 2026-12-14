# NicheCast

NicheCast predicts where a transcript omitted from a spatial RNA panel is likely to be detected. Give it raw RNA counts from 1–32 sampled cells per imaging field. It returns the estimated fraction of cells positive for each target in each field. With field sizes, it also ranks regions for a shared imaging budget across several markers.

## Quick start

Download the repository and open a terminal in its root directory. Use Python 3.10 or later in a virtual environment.

```sh
python -m pip install .
nichecast demo example
```

This creates a new directory containing synthetic counts, remaining cell counts, predictions and a ranked list. The command selects two of eight fields. The bundled model runs locally on a CPU with NumPy and pandas. Inference uses no network services or external checkpoints.

## Run on a section

```sh
nichecast panel --panel anchor
nichecast predict example/cells.csv --panel anchor --output fractions.csv
nichecast rank fractions.csv example/sizes.csv --markers EPCAM MS4A1 --fraction 0.25
```

The `panel` command prints the complete list of required inputs and targets. Include every required gene, even genes with zero counts across all sampled cells. Missing channels must stay distinct from measured zero counts. The two fixed panels support these targets.

| Panel | Required genes | Predicted markers |
| --- | ---: | --- |
| `anchor` | 116 | CD3D, MS4A1, EPCAM, PECAM1 |
| `wide` | 100 | TNFRSF13B, CSF3, KRT20, PDCD1, KLRB1, CD19, ANGPT2, GZMA, CCL19, CD163, CXCL2, CD79A, IFIT1, PDGFRA, DST, ITGB5 |

For spatial mapping, join the predictions to the field coordinates by `field`. A predicted value of 0.12 means the model estimates that 12% of the cells in that field have detectable RNA for that target. Detection depends on assay sensitivity and tissue quality. The study evaluated field ranking and recovery using masked spatial measurements. This software is intended for research.

## Learn more

- [User guide](docs/guide.md) covers CSV files, sampling, Python functions, marker selection, interpretation and testing.
- [Model card](docs/model.md) describes the fit, reference data, validation and limitations.
