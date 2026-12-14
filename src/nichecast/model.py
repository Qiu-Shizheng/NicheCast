"""Inference with fixed molecular axes and matched field readouts."""

from functools import lru_cache
from importlib.resources import files

import numpy as np
import pandas as pd


PANELS = ("anchor", "wide")


@lru_cache(maxsize=3)
def _load(name):
    if name not in (*PANELS, "encoder"):
        raise ValueError("Unknown set of coefficients")
    path = files("nichecast").joinpath("weights").joinpath(name + ".npz")
    with path.open("rb") as stream, np.load(stream, allow_pickle=False) as arrays:
        data = dict(arrays)
    for value in data.values():
        value.setflags(write=False)
    return data


def panel_genes(panel="anchor"):
    """Return two tuples, the required input genes and the predicted markers."""
    if panel not in PANELS:
        raise ValueError("panel must be 'anchor' or 'wide'")
    weights = _load(panel)
    return tuple(weights["genes"].tolist()), tuple(weights["targets"].tolist())


def _keys(values, n):
    keys = np.asarray(values, dtype=object)
    if keys.shape != (n,) or not n or pd.isna(keys).any():
        raise ValueError("Provide one nonmissing field ID per cell")
    kind = pd.api.types.infer_dtype(keys, skipna=False)
    if kind not in {"string", "integer"}:
        raise ValueError("Use field IDs that are all strings or all integers")
    if kind == "string" and any(not k.strip() for k in keys):
        raise ValueError("Field IDs cannot be blank")
    codes, fields = pd.factorize(keys, sort=True)
    sizes = np.bincount(codes)
    if sizes.max() > 32:
        raise ValueError("Sample at most 32 cells per field before prediction")
    return codes, fields, sizes


def _features(x, encoder, indices):
    """Build features for cells in a block. Float32 count transforms match fitting."""
    detected = (x > 0).astype(np.float32)
    depth = x.sum(axis=1, keepdims=True)
    raw = np.ascontiguousarray(x[:, indices])
    normalized = np.sqrt(raw / (8 + raw.sum(axis=1, keepdims=True)))
    z = (normalized - encoder["mean"]) / encoder["scale"]
    cell = z @ encoder["cell"]
    context = z @ encoder["context"]

    def signed(a):
        return np.maximum(np.column_stack([a, -a]) - 0.5, 0).astype(np.float32)

    return np.column_stack([
        detected,
        np.log1p(np.maximum(x - 1, 0)),
        np.sqrt(x / (depth + 8)),
        signed(cell),
        signed(context),
        np.tanh(cell / 2) * np.tanh(context / 2),
        np.log1p(depth),
        np.log1p(detected.sum(axis=1, keepdims=True)),
        depth == 0,
        np.ones(len(x)),
    ])


def _readout(features, sizes, weights):
    # Mix the two fitted readouts according to rare-channel detection.
    rare, floor = weights["rare"], weights["floor"]
    obs = features[:, rare].mean(axis=1)
    se = np.sqrt(floor * (1 - floor) / (sizes * len(rare)))
    gate = np.clip((obs - floor - 1.645 * se) / ((1 - floor) * 0.02), 0, 1)[:, None]
    scores = (1 - gate) * (features @ weights["native"]) + gate * (
        features @ weights["additive"]
    )
    # Apply the fitted smooth boundary transform at both ends of the unit interval.
    scale = 0.005
    low, high = scores < scale, scores > 1 - scale
    scores[low] = scale / (2 - scores[low] / scale)
    scores[high] = 1 - scale / (2 - (1 - scores[high]) / scale)
    return scores


def predict(counts, genes, fields, panel="anchor"):
    """Predict field-level detection fractions for one section.

    counts is a cell-by-gene numeric matrix of raw integer molecule counts.
    genes gives the column names. fields gives one field identifier per row.
    Sample 1 to 32 cells per field. Extra columns, including targets, are ignored.
    The returned DataFrame contains one row per field and one column per target.
    """
    visible, targets = panel_genes(panel)
    names = pd.Index(genes)
    if not names.is_unique or names.hasnans:
        raise ValueError("Provide unique, nonmissing gene symbols")
    take = names.get_indexer(visible)
    if (take < 0).any():
        missing = [g for g, i in zip(visible, take) if i < 0]
        raise ValueError("Missing required input genes: " + ", ".join(missing))

    if isinstance(counts, pd.DataFrame):
        if not counts.columns.equals(names):
            raise ValueError("genes must match DataFrame columns in order")
        counts = counts.to_numpy()
    elif not hasattr(counts, "shape"):
        counts = np.asarray(counts)
    if len(counts.shape) != 2 or counts.shape[1] != len(names):
        raise ValueError("Provide a cell-by-gene matrix with one column per gene")
    codes, ids, sizes = _keys(fields, counts.shape[0])
    weights, encoder = _load(panel), _load("encoder")
    shared = pd.Index(visible).get_indexer(encoder["genes"])
    if (shared < 0).any():
        raise RuntimeError("The encoder and panel gene lists are inconsistent")
    pooled = np.zeros((len(ids), weights["native"].shape[0]), dtype=np.float64)
    for start in range(0, counts.shape[0], 4096):
        rows = slice(start, start + 4096)
        x = counts[rows, :][:, take]
        if hasattr(x, "toarray"):
            x = x.toarray()
        x = np.asarray(x)
        if (x.dtype.kind not in "iuf" or not np.isfinite(x).all()
                or (x < 0).any() or (x > 2**24).any()
                or not np.array_equal(x, np.rint(x))):
            raise ValueError("Use raw nonnegative integer counts up to 2^24")
        features = _features(x.astype(np.float32), encoder, shared)
        np.add.at(pooled, codes[rows], features)
    scores = _readout(pooled / sizes[:, None], sizes, weights)
    result = pd.DataFrame(scores, columns=targets)
    result.insert(0, "field", ids.tolist())
    return result
