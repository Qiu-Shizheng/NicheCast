"""Single-list field selection for a specified set of markers."""

from decimal import Decimal, ROUND_CEILING
from hashlib import sha256

import numpy as np
import pandas as pd

from .model import panel_genes


def rank_fields(predictions, remaining_cells, *, panel="anchor", markers=None,
                fraction=0.25, section="section"):
    """Rank fields and select a fraction of them for one section and one panel.

    predictions is the output of predict. remaining_cells is a mapping or Series
    from field ID to the number of cells available for follow-up. markers is an
    optional sequence of target genes. Each marker has equal total influence.
    The section label controls deterministic tie breaking.
    """
    _, targets = panel_genes(panel)
    if markers is None:
        markers = targets
    elif isinstance(markers, str):
        markers = [markers]
    markers = list(markers)
    if not markers or len(set(markers)) != len(markers) or not set(markers) <= set(targets):
        raise ValueError("Choose distinct markers predicted by this panel")
    if not isinstance(predictions, pd.DataFrame) or predictions.empty:
        raise ValueError("Supply a nonempty prediction DataFrame")
    if (not predictions.columns.is_unique
            or not {"field", *markers} <= set(predictions.columns)):
        raise ValueError("Expected a field column and a column per selected marker")
    fields = pd.Index(predictions["field"])
    if not fields.is_unique or fields.hasnans:
        raise ValueError("Prediction field IDs must be unique and nonmissing")
    if not isinstance(remaining_cells, (pd.Series, dict)):
        raise ValueError("remaining_cells must be a field-indexed Series or dictionary")
    size = pd.Series(remaining_cells)
    if not size.index.is_unique or len(fields) != len(size) or not fields.isin(size.index).all():
        raise ValueError("Provide one cell count for each predicted field ID")
    size = size.reindex(fields).to_numpy(dtype=float)
    if (not np.isfinite(size).all() or (size < 1).any() or (size > 2**53).any()
            or not np.array_equal(size, np.rint(size))):
        raise ValueError("Remaining cell counts must be positive integers up to 2^53")
    if isinstance(fraction, bool) or not 0 < float(fraction) <= 1:
        raise ValueError("fraction must be greater than zero and at most one")

    probabilities = predictions[sorted(markers)].to_numpy(dtype=float)
    if not np.isfinite(probabilities).all() or (probabilities < 0).any() or (probabilities > 1).any():
        raise ValueError("Predictions should be finite fractions in [0, 1]")
    expected = probabilities * size[:, None]
    totals = expected.sum(axis=0)
    if (totals == 0).any():
        raise ValueError("Each selected marker needs a positive predicted total")
    priority = (expected / totals).mean(axis=1).round(12)
    ties = [
        sha256(f"tie|{section}|shared-{panel}|{field}".encode("utf-8")).hexdigest()
        for field in fields
    ]
    order = np.lexsort((ties, -priority))
    budget = int((Decimal(str(fraction)) * len(fields)).to_integral_value(rounding=ROUND_CEILING))
    rank = np.arange(1, len(fields) + 1)
    return pd.DataFrame({
        "field": fields.take(order),
        "remaining_cells": size[order].astype(np.int64),
        "priority": priority[order],
        "rank": rank,
        "selected": rank <= budget,
    })
