# NicheCast model card

## Scope

The package contains fixed inference coefficients for two panels of human RNA markers. Each field receives one estimate per target, representing the fraction of cells with at least one detectable molecule. The output supports regional mapping and prioritization for further imaging. The model provides no cell identities, spatial coordinates or single-cell expression reconstructions.

## Fit and reference data

NicheCast learned 16 molecular axes for within-cell associations and 16 for field context across 86 shared genes. Detection indicators, relative abundance, depth and projected features are averaged across the sampled cells. A panel-specific readout uses the frequency of rare channels to combine two fitted sets of coefficients. A smooth transform bounds the fractions between zero and one. Both panels use the same molecular axes.

Reference measurements covered 1,184,538 cells in 4,037 fields. The four tissue sources are listed below. Each source retains its own data terms.

| Reference | Cells | Fields | Source |
| --- | ---: | ---: | --- |
| Healthy gingiva | 197,706 | 858 | D. Williams, [Xenium files](https://doi.org/10.7910/DVN/F2ICVP), Harvard Dataverse, 2025 |
| Breast cancer | 692,184 | 2,208 | 10x Genomics, Xenium Prime Breast Cancer FFPE, Xenium 3.0.0 |
| Prostate cancer | 184,853 | 654 | 10x Genomics, [Xenium Prime FFPE human prostate](https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-prostate) |
| Melanoma | 109,795 | 317 | 10x Genomics, [Xenium Prime FFPE human skin](https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-skin) |

Only gingiva and breast data supplied CD3D outcomes. Every reference tissue supplied labels for the other markers. The package contains aggregate fitted parameters, gene symbols and feature indices. The demo generates synthetic data locally.

## Evaluation and limitations

Evaluation used measured targets hidden from the predictor. In a transfer check on the six spatial matrices in [GSE328422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE328422), the installed package reproduced 25,631 field–marker predictions to an absolute tolerance of 1e-10 and every selection across 2,698 field–panel pairs. These checks establish software equivalence. The benchmark evaluated marker recovery in existing measurements. The yield of a new imaging experiment depends on the actual assay and cost structure.

Gene coverage, sampling quality and protocol differences affect performance. Verify coverage before processing a section. A mathematically valid prediction for a sparse field may be imprecise. A panel with many undetected input genes may fall outside the reference distribution. Evaluate absolute detection fractions locally before treating them as calibrated probabilities. The software targets research applications.
