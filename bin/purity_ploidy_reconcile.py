#!/usr/bin/env python3
"""
Reconcile the tumour purity and ploidy estimates produced by the three copy number
callers in the pipeline, and flag the samples where they disagree. PyClone-VI takes
tumour_content as a fixed scaler in its likelihood. A purity error shifts every cellular prevalence estimate
in the same direction at once, which is indistinguishable from a genuine shifted subclone.

Inputs (all optional except ASCAT; a missing file becomes NaN and is noted)
    --ascat-purityploidy   ASCAT  *.purityploidy.txt
    --ascat-metrics        ASCAT  *.metrics.txt            (goodness of fit)
    --savana-fitted        SAVANA *_fitted_purity_ploidy.tsv
    --savana-ranked        SAVANA *_ranked_solutions.tsv   (used only if --savana-fitted absent)
    --savana-no-fit        SAVANA No_fit_found_PARAMS.tsv  (presence alone is the signal)
    --wakhan-ranks         Wakhan solutions_ranks.tsv

Output
    A one-row TSV per sample. Concatenate across samples for a cohort-level view.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd

# Candidate header names, lowercased and stripped of non-alphanumerics before matching.
PURITY_CANDIDATES = [
    "aberrantcellfraction",
    "purity",
    "fittedpurity",
    "tumourpurity",
    "tumorpurity",
    "cellularity",
    "tumourcontent",
    "tumorcontent",
]
PLOIDY_CANDIDATES = [
    "ploidy",
    "fittedploidy",
    "tumourploidy",
    "tumorploidy",
]
RANK_CANDIDATES = [
    "rank",
    "solutionrank",
    "ranking",
]
GOODNESS_CANDIDATES = [
    "goodnessoffit",
    "goodness",
    "fit",
]

OUTPUT_COLUMNS = [
    "sample_id",
    "ascat_purity",
    "ascat_ploidy",
    "ascat_goodness_of_fit",
    "savana_purity",
    "savana_ploidy",
    "wakhan_purity",
    "wakhan_ploidy",
    "n_estimates",
    "purity_min",
    "purity_max",
    "purity_spread",
    "ploidy_min",
    "ploidy_max",
    "ploidy_spread",
    "purity_flag",
    "ploidy_flag",
    "savana_no_fit",
    "notes",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--sample-id", required=True, help="Value for the sample_id column"
    )
    parser.add_argument(
        "--ascat-purityploidy", required=True, help="ASCAT purityploidy.txt"
    )
    parser.add_argument("--ascat-metrics", help="ASCAT metrics.txt")
    parser.add_argument("--savana-fitted", help="SAVANA *_fitted_purity_ploidy.tsv")
    parser.add_argument("--savana-ranked", help="SAVANA *_ranked_solutions.tsv")
    parser.add_argument("--savana-no-fit", help="SAVANA No_fit_found_PARAMS.tsv")
    parser.add_argument("--wakhan-ranks", help="Wakhan solutions_ranks.tsv")
    parser.add_argument(
        "--max-purity-spread",
        type=float,
        default=0.10,
        help="Flag the sample when max-min purity exceeds this (default: 0.10)",
    )
    parser.add_argument(
        "--max-ploidy-spread",
        type=float,
        default=0.50,
        help="Flag the sample when max-min ploidy exceeds this (default: 0.50)",
    )
    parser.add_argument("--output", required=True, help="One-row TSV to write")
    return parser.parse_args()


# Header sniffing
def normalise(name):
    """Lowercase a column name and drop everything that is not a letter or digit."""
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def find_column(frame, candidates, label, path):
    """Return the first column of `frame` whose normalised name is in `candidates`.

    Exact normalised matches are preferred over substring matches so that, for example,
    'ploidy' is chosen ahead of 'ploidy_confidence' when both are present.
    """
    normalised = {column: normalise(column) for column in frame.columns}

    for candidate in candidates:
        for column, name in normalised.items():
            if name == candidate:
                return column

    for candidate in candidates:
        for column, name in normalised.items():
            if candidate in name:
                return column

    sys.exit(
        f"ERROR: no {label} column found in {path}\n"
        f"       columns seen: {', '.join(str(c) for c in frame.columns)}\n"
        f"       add the right name to the {label.upper()}_CANDIDATES list in this script"
    )


def read_table(path):
    """Read a delimited text file, sniffing tab vs comma vs whitespace."""
    try:
        frame = pd.read_csv(path, sep=None, engine="python")
    except Exception as error:  # noqa: BLE001 - surface the parse failure verbatim
        sys.exit(f"ERROR: could not parse {path}: {error}")

    if frame.empty:
        sys.exit(f"ERROR: {path} has no data rows")
    return frame


def best_row(frame, path):
    """Return the best-ranked row: smallest rank if a rank column exists, else the first."""
    normalised = {normalise(column) for column in frame.columns}
    if normalised & set(RANK_CANDIDATES):
        rank_column = find_column(frame, RANK_CANDIDATES, "rank", path)
        ranks = pd.to_numeric(frame[rank_column], errors="coerce")
        if ranks.notna().any():
            return frame.loc[ranks.idxmin()]
    return frame.iloc[0]


# Per-caller readers
def read_ascat(path, notes):
    """ASCAT writes AberrantCellFraction and Ploidy, and 0 for both when it finds no fit."""
    frame = read_table(path)
    if "AberrantCellFraction" not in frame.columns or "Ploidy" not in frame.columns:
        sys.exit(
            f"ERROR: {path} is missing AberrantCellFraction and/or Ploidy\n"
            f"       columns seen: {', '.join(str(c) for c in frame.columns)}"
        )

    purity = float(frame["AberrantCellFraction"].iloc[0])
    ploidy = float(frame["Ploidy"].iloc[0])

    if not 0 < purity <= 1:
        notes.append(
            f"ASCAT purity {purity} is outside (0, 1], so ASCAT found no solution"
        )
        purity = np.nan
    if not ploidy > 0:
        notes.append(f"ASCAT ploidy {ploidy} is not positive")
        ploidy = np.nan
    return purity, ploidy


def read_ascat_goodness(path, notes):
    """Pull the goodness-of-fit value out of the ASCAT metrics file, if it carries one."""
    if path is None:
        return np.nan

    frame = read_table(path)
    normalised = {normalise(column) for column in frame.columns}
    if not normalised & {normalise(c) for c in GOODNESS_CANDIDATES}:
        notes.append("ASCAT metrics file has no goodness-of-fit column")
        return np.nan

    column = find_column(frame, GOODNESS_CANDIDATES, "goodness", path)
    return float(pd.to_numeric(frame[column], errors="coerce").iloc[0])


def read_sniffed(path, label, notes):
    """Read purity and ploidy from a file whose column names are not known in advance."""
    if path is None:
        return np.nan, np.nan

    frame = read_table(path)
    row = best_row(frame, path)

    purity_column = find_column(frame, PURITY_CANDIDATES, "purity", path)
    ploidy_column = find_column(frame, PLOIDY_CANDIDATES, "ploidy", path)

    purity = pd.to_numeric(row[purity_column], errors="coerce")
    ploidy = pd.to_numeric(row[ploidy_column], errors="coerce")

    # Some callers report purity as a percentage rather than a fraction.
    if pd.notna(purity) and purity > 1.0:
        notes.append(
            f"{label} purity {purity} looked like a percentage, so it was divided by 100"
        )
        purity = purity / 100.0

    notes.append(
        f"{label}: read purity from '{purity_column}' and ploidy from '{ploidy_column}'"
    )
    return float(purity) if pd.notna(purity) else np.nan, float(ploidy) if pd.notna(
        ploidy
    ) else np.nan


# Main
def spread(values):
    """Return (min, max, max-min) over the non-missing values, or NaNs when fewer than two."""
    present = [value for value in values if pd.notna(value)]
    if len(present) < 2:
        return np.nan, np.nan, np.nan
    return min(present), max(present), max(present) - min(present)


def main():
    args = parse_args()
    notes = []

    ascat_purity, ascat_ploidy = read_ascat(args.ascat_purityploidy, notes)
    ascat_goodness = read_ascat_goodness(args.ascat_metrics, notes)

    savana_source = args.savana_fitted or args.savana_ranked
    if args.savana_fitted and args.savana_ranked:
        notes.append("both SAVANA files given, so the fitted solution was used")
    savana_purity, savana_ploidy = read_sniffed(savana_source, "SAVANA", notes)

    wakhan_purity, wakhan_ploidy = read_sniffed(args.wakhan_ranks, "Wakhan", notes)

    savana_no_fit = args.savana_no_fit is not None
    if savana_no_fit:
        notes.append("SAVANA reported no acceptable purity/ploidy fit")

    purities = [ascat_purity, savana_purity, wakhan_purity]
    ploidies = [ascat_ploidy, savana_ploidy, wakhan_ploidy]

    purity_min, purity_max, purity_spread = spread(purities)
    ploidy_min, ploidy_max, ploidy_spread = spread(ploidies)
    n_estimates = int(sum(pd.notna(value) for value in purities))

    if n_estimates < 2:
        notes.append("fewer than two purity estimates, so no spread could be computed")

    purity_flag = bool(
        pd.notna(purity_spread) and purity_spread > args.max_purity_spread
    )
    ploidy_flag = bool(
        pd.notna(ploidy_spread) and ploidy_spread > args.max_ploidy_spread
    )

    row = {
        "sample_id": args.sample_id,
        "ascat_purity": ascat_purity,
        "ascat_ploidy": ascat_ploidy,
        "ascat_goodness_of_fit": ascat_goodness,
        "savana_purity": savana_purity,
        "savana_ploidy": savana_ploidy,
        "wakhan_purity": wakhan_purity,
        "wakhan_ploidy": wakhan_ploidy,
        "n_estimates": n_estimates,
        "purity_min": purity_min,
        "purity_max": purity_max,
        "purity_spread": purity_spread,
        "ploidy_min": ploidy_min,
        "ploidy_max": ploidy_max,
        "ploidy_spread": ploidy_spread,
        "purity_flag": purity_flag,
        "ploidy_flag": ploidy_flag,
        "savana_no_fit": savana_no_fit,
        "notes": "; ".join(notes),
    }

    pd.DataFrame([row], columns=OUTPUT_COLUMNS).to_csv(
        args.output, sep="\t", index=False
    )

    print(f"{args.sample_id}: {n_estimates} purity estimate(s)", file=sys.stderr)
    for caller, purity, ploidy in [
        ("ASCAT ", ascat_purity, ascat_ploidy),
        ("SAVANA", savana_purity, savana_ploidy),
        ("Wakhan", wakhan_purity, wakhan_ploidy),
    ]:
        shown_purity = "NA" if pd.isna(purity) else f"{purity:.3f}"
        shown_ploidy = "NA" if pd.isna(ploidy) else f"{ploidy:.3f}"
        print(
            f"    {caller}  purity {shown_purity:>6}  ploidy {shown_ploidy:>6}",
            file=sys.stderr,
        )

    if purity_flag:
        print(
            f"WARNING: purity spread {purity_spread:.3f} exceeds {args.max_purity_spread}, "
            f"so every PyClone-VI cellular prevalence for {args.sample_id} is uncertain "
            f"by at least that much",
            file=sys.stderr,
        )
    if ploidy_flag:
        print(
            f"WARNING: ploidy spread {ploidy_spread:.3f} exceeds {args.max_ploidy_spread}, "
            f"so the callers may have landed on different whole-genome-doubling solutions",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
