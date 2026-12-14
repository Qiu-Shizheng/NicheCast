"""CSV interface for NicheCast."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from .model import PANELS, panel_genes, predict
from .selection import rank_fields


def _read(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        if not header or "" in header or len(header) != len(set(header)):
            raise ValueError("Expected nonempty, unique CSV column names")
        if not set(columns) <= set(header):
            missing = sorted(set(columns) - set(header))
            raise ValueError("Required CSV columns missing: " + ", ".join(missing))
        for i, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"CSV row {i} does not match the header")
    df = pd.read_csv(path, dtype={"field": str}, keep_default_na=False, usecols=list(columns))
    if df.empty or df.field.str.strip().eq("").any():
        raise ValueError("Provide at least one row and nonempty field IDs")
    return df


def _predict(data, panel):
    genes, _ = panel_genes(panel)
    return predict(data[list(genes)].to_numpy(), genes, data.field, panel)


def _save(table, output):
    if output is None:
        table.to_csv(sys.stdout, index=False)
    else:
        with output.open("x", encoding="utf-8", newline="") as stream:
            table.to_csv(stream, index=False)


def _demo(panel, folder):
    genes, _ = panel_genes(panel)
    rng = np.random.default_rng(42)
    ids = [f"F{i:02d}" for i in range(1, 9)]
    cells = pd.DataFrame(rng.poisson(0.08, (32 * len(ids), len(genes))), columns=genes)
    cells.insert(0, "field", np.repeat(ids, 32))
    sizes = pd.Series([80, 120, 55, 101, 90, 45, 105, 76], index=ids, name="remaining_cells")
    predictions = _predict(cells, panel)
    ranking = rank_fields(predictions, sizes, panel=panel)
    folder.mkdir(parents=True, exist_ok=False)
    _save(cells, folder / "cells.csv")
    _save(sizes.rename_axis("field").reset_index(), folder / "sizes.csv")
    _save(predictions, folder / "predictions.csv")
    _save(ranking, folder / "ranking.csv")
    _save(ranking, None)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="nichecast", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    show = commands.add_parser("panel", help="List required genes and outputs")
    demo = commands.add_parser("demo", help="Run the workflow on synthetic counts")
    score = commands.add_parser("predict", help="Predict fractions for each field")
    rank = commands.add_parser("rank", help="Select imaging fields for a panel")
    for command in (show, demo, score, rank):
        command.add_argument("--panel", choices=PANELS, default="anchor")
    for command in (show, score, rank):
        command.add_argument("--output", type=Path, help="New CSV file, default stdout")
    demo.add_argument("directory", type=Path, help="New directory for four CSV tables")
    score.add_argument("cells", type=Path, help="One row per sampled cell")
    rank.add_argument("predictions", type=Path, help="Predicted fractions by field")
    rank.add_argument("sizes", type=Path, help="Fields and remaining cell counts")
    rank.add_argument("--fraction", type=float, default=0.25, help="Field budget in (0, 1]")
    rank.add_argument("--markers", nargs="+", help="Target gene symbols, default all")
    rank.add_argument("--section", default="section", help="Tie-breaking label")
    args = parser.parse_args(argv)
    inputs, targets = panel_genes(args.panel)
    try:
        if args.command == "demo":
            return _demo(args.panel, args.directory)
        if args.command == "panel":
            result = pd.DataFrame({
                "symbol": inputs + targets,
                "role": ["input"] * len(inputs) + ["target"] * len(targets),
            })
        elif args.command == "predict":
            result = _predict(_read(args.cells, ["field", *inputs]), args.panel)
        else:
            predictions = _read(args.predictions, ["field", *targets])
            sizes = _read(args.sizes, ["field", "remaining_cells"]).set_index("field")
            result = rank_fields(
                predictions, sizes.remaining_cells, panel=args.panel,
                markers=args.markers, fraction=args.fraction, section=args.section,
            )
        _save(result, args.output)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
