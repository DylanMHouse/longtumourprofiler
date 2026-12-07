#!/usr/bin/env python3
"""
Stratify the consensus VCF's variant allele fractions by the CONS_SRC provenance tag and
test whether the three tiers agree at matched depth.

Why this exists
---------------
ont_somatic_consensus.sh stamps every record as SHARED, CLAIRS or DEEPSOMATIC, and the
record carried forward is the representation produced by whichever caller supplied it.
FORMAT/AD is therefore computed by two different callers with two different read-filtering
conventions, depending on which tier a variant landed in. PyClone-VI reads FORMAT/AD and
has no way to know that a VAF offset between tiers is technical rather than biological:
a private tier that sits systematically low in VAF becomes a low-cellular-prevalence
cluster, i.e. a subclone that does not exist.

VAF also depends on depth through the sampling distribution and through each caller's
detection limit, so a raw comparison between tiers confounds provenance with coverage.
The depth-matched table is the one to read: it compares tiers within depth bins.

A null result here is worth having. If the tiers superimpose, the consensus merge is not
distorting the clonal input and the question can be closed permanently.

Inputs
    --vcf     The consensus VCF (*.final.vcf.gz) written by ont_somatic_consensus.sh.

Outputs
    <prefix>.vaf_by_source.sites.tsv          one row per retained variant
    <prefix>.vaf_by_source.summary.tsv        per CONS_SRC x CONS_CLASS summary
    <prefix>.vaf_by_source.depth_matched.tsv  per depth bin, each private tier vs SHARED
    <prefix>.vaf_by_source.png                VAF densities and VAF-vs-depth

Read counts come from FORMAT/AD when it holds exactly two values (ref, alt), which is the
same rule pyclonevi_prepare.py applies. Records where AD is unusable fall back to
FORMAT/CAF with FORMAT/DP and are marked in the counts_source column, so the summary also
tells you how many variants pyclonevi_prepare.py would silently drop.
"""

import argparse
import sys

import numpy as np
import pandas as pd
from cyvcf2 import VCF
from scipy.stats import mannwhitneyu

AUTOSOMES = {str(number) for number in range(1, 23)}
TIERS = ["SHARED", "CLAIRS", "DEEPSOMATIC"]
TIER_COLOURS = {"SHARED": "#4C72B0", "CLAIRS": "#DD8452", "DEEPSOMATIC": "#55A868"}

SITE_COLUMNS = [
    "sample_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "cons_src",
    "cons_class",
    "ref_counts",
    "alt_counts",
    "depth",
    "vaf",
    "qual",
    "counts_source",
]

SUMMARY_COLUMNS = [
    "cons_src",
    "cons_class",
    "n",
    "n_ad_counts",
    "n_fallback_counts",
    "median_depth",
    "median_vaf",
    "vaf_q25",
    "vaf_q75",
    "mean_vaf",
    "frac_vaf_below_0.1",
]

DEPTH_MATCHED_COLUMNS = [
    "cons_class",
    "depth_bin",
    "tier",
    "n_tier",
    "n_shared",
    "median_vaf_tier",
    "median_vaf_shared",
    "median_difference",
    "mannwhitney_u",
    "p_value",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--vcf", required=True, help="Consensus VCF (*.final.vcf.gz)")
    parser.add_argument(
        "--sample-id", required=True, help="Value for the sample_id column"
    )
    parser.add_argument(
        "--output-prefix", required=True, help="Prefix for the four output files"
    )
    parser.add_argument(
        "--include-indels",
        action="store_true",
        help="Keep indels as well as SNVs (they are summarised separately either way)",
    )
    parser.add_argument(
        "--all-contigs",
        action="store_true",
        help="Keep every contig. By default only autosomes are kept, matching pyclonevi_prepare.py",
    )
    parser.add_argument(
        "--depth-bins",
        default="0,15,25,40,60,100,1000000",
        help="Comma-separated depth bin edges for the matched comparison",
    )
    parser.add_argument(
        "--min-bin-size",
        type=int,
        default=20,
        help="Skip a depth bin unless both tiers have at least this many variants (default: 20)",
    )
    parser.add_argument("--no-plot", action="store_true", help="Skip the PNG")
    return parser.parse_args()


# --------------------------------------------------------------------------------------
# Reading the VCF
# --------------------------------------------------------------------------------------


def read_counts(variant):
    """Return (ref, alt, source) for the single sample in the consensus VCF.

    AD is preferred and is only trusted when it holds exactly two values, because
    `bcftools norm -m-any` splits a multi-allelic record into one row per ALT while
    leaving the full (ref, alt1, alt2) AD on each row, which makes the per-row ALT
    count ambiguous. The CAF/DP fallback recovers those records for this diagnostic;
    pyclonevi_prepare.py drops them.
    """
    allelic_depths = variant.format("AD")
    if allelic_depths is not None and allelic_depths.shape[1] == 2:
        ref_counts, alt_counts = allelic_depths[0]
        if ref_counts >= 0 and alt_counts >= 0:
            return int(ref_counts), int(alt_counts), "AD"

    fractions = variant.format("CAF")
    depths = variant.format("DP")
    if fractions is None or depths is None:
        return -1, -1, "none"

    fraction = float(fractions[0][0])
    depth = float(depths[0][0])
    if (
        not np.isfinite(fraction)
        or not np.isfinite(depth)
        or depth <= 0
        or fraction < 0
    ):
        return -1, -1, "none"

    alt_counts = int(round(fraction * depth))
    return int(depth) - alt_counts, alt_counts, "CAF*DP"


def read_vcf(path, sample_id, keep_indels, all_contigs):
    """Read the consensus VCF into one row per retained variant."""
    records = []
    counts = {
        "total": 0,
        "no CONS_SRC tag": 0,
        "not PASS": 0,
        "more than one ALT allele": 0,
        "not an SNV": 0,
        "not on an autosome": 0,
        "no usable counts": 0,
        "zero depth": 0,
    }

    for variant in VCF(path):
        counts["total"] += 1

        source = variant.INFO.get("CONS_SRC")
        if source is None:
            counts["no CONS_SRC tag"] += 1
            continue
        if variant.FILTER is not None:
            counts["not PASS"] += 1
            continue
        if len(variant.ALT) != 1:
            counts["more than one ALT allele"] += 1
            continue

        variant_class = variant.INFO.get("CONS_CLASS") or (
            "SNV" if variant.is_snp else "INDEL"
        )
        if not keep_indels and not variant.is_snp:
            counts["not an SNV"] += 1
            continue

        chrom = variant.CHROM.removeprefix("chr")
        if not all_contigs and chrom not in AUTOSOMES:
            counts["not on an autosome"] += 1
            continue

        ref_counts, alt_counts, counts_source = read_counts(variant)
        if counts_source == "none":
            counts["no usable counts"] += 1
            continue

        depth = ref_counts + alt_counts
        if depth <= 0:
            counts["zero depth"] += 1
            continue

        records.append(
            {
                "sample_id": sample_id,
                "chrom": variant.CHROM,
                "pos": variant.POS,
                "ref": variant.REF,
                "alt": variant.ALT[0],
                "cons_src": source,
                "cons_class": variant_class,
                "ref_counts": ref_counts,
                "alt_counts": alt_counts,
                "depth": depth,
                "vaf": alt_counts / depth,
                "qual": variant.QUAL if variant.QUAL is not None else np.nan,
                "counts_source": counts_source,
            }
        )

    return pd.DataFrame(records, columns=SITE_COLUMNS), counts


# --------------------------------------------------------------------------------------
# Summaries
# --------------------------------------------------------------------------------------


def summarise(sites):
    """Per tier and variant class: counts, depth and VAF quantiles."""
    rows = []
    for (source, variant_class), group in sites.groupby(
        ["cons_src", "cons_class"], sort=False
    ):
        rows.append(
            {
                "cons_src": source,
                "cons_class": variant_class,
                "n": len(group),
                "n_ad_counts": int((group["counts_source"] == "AD").sum()),
                "n_fallback_counts": int((group["counts_source"] == "CAF*DP").sum()),
                "median_depth": group["depth"].median(),
                "median_vaf": group["vaf"].median(),
                "vaf_q25": group["vaf"].quantile(0.25),
                "vaf_q75": group["vaf"].quantile(0.75),
                "mean_vaf": group["vaf"].mean(),
                "frac_vaf_below_0.1": float((group["vaf"] < 0.10).mean()),
            }
        )
    return pd.DataFrame(rows, columns=SUMMARY_COLUMNS).sort_values(
        ["cons_class", "cons_src"]
    )


def depth_matched(sites, edges, min_bin_size):
    """Compare each private tier against SHARED within depth bins.

    Within a bin the depth distributions are similar, so a difference in VAF is not
    explained by coverage. The p-values are not corrected for the number of bins; read
    them as a direction-and-magnitude check, with median_difference as the effect size.
    """
    if "SHARED" not in set(sites["cons_src"]):
        return pd.DataFrame(columns=DEPTH_MATCHED_COLUMNS)

    binned = sites.assign(depth_bin=pd.cut(sites["depth"], bins=edges, right=False))
    rows = []

    for (variant_class, depth_bin), group in binned.groupby(
        ["cons_class", "depth_bin"], observed=True
    ):
        shared = group.loc[group["cons_src"] == "SHARED", "vaf"]
        if len(shared) < min_bin_size:
            continue

        for tier in ["CLAIRS", "DEEPSOMATIC"]:
            private = group.loc[group["cons_src"] == tier, "vaf"]
            if len(private) < min_bin_size:
                continue

            statistic, p_value = mannwhitneyu(private, shared, alternative="two-sided")
            rows.append(
                {
                    "cons_class": variant_class,
                    "depth_bin": str(depth_bin),
                    "tier": tier,
                    "n_tier": len(private),
                    "n_shared": len(shared),
                    "median_vaf_tier": private.median(),
                    "median_vaf_shared": shared.median(),
                    "median_difference": private.median() - shared.median(),
                    "mannwhitney_u": statistic,
                    "p_value": p_value,
                }
            )

    return pd.DataFrame(rows, columns=DEPTH_MATCHED_COLUMNS)


# --------------------------------------------------------------------------------------
# Plot
# --------------------------------------------------------------------------------------


def make_plot(sites, path, sample_id):
    """Two panels: VAF distribution per tier, and VAF against depth per tier."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    present = [tier for tier in TIERS if tier in set(sites["cons_src"])]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    bins = np.linspace(0, 1, 51)
    for tier in present:
        values = sites.loc[sites["cons_src"] == tier, "vaf"]
        axes[0].hist(
            values,
            bins=bins,
            density=True,
            histtype="step",
            linewidth=1.8,
            color=TIER_COLOURS.get(tier),
            label=f"{tier} (n={len(values)})",
        )
    axes[0].set_xlabel("variant allele fraction")
    axes[0].set_ylabel("density")
    axes[0].set_title("VAF by consensus provenance")
    axes[0].legend(frameon=False, fontsize=9)

    for tier in present:
        group = sites.loc[sites["cons_src"] == tier]
        axes[1].scatter(
            group["depth"],
            group["vaf"],
            s=6,
            alpha=0.35,
            linewidths=0,
            color=TIER_COLOURS.get(tier),
            label=tier,
        )
    axes[1].set_xscale("log")
    axes[1].set_xlabel("depth (ref + alt reads, log scale)")
    axes[1].set_ylabel("variant allele fraction")
    axes[1].set_title("VAF against depth")
    axes[1].legend(frameon=False, fontsize=9, markerscale=2)

    for axis in axes:
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.tick_params(direction="out")

    fig.suptitle(sample_id, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------


def main():
    args = parse_args()

    try:
        edges = [float(edge) for edge in args.depth_bins.split(",")]
    except ValueError:
        sys.exit(
            f"ERROR: --depth-bins must be comma-separated numbers, got {args.depth_bins!r}"
        )
    if len(edges) < 2 or any(b <= a for a, b in zip(edges, edges[1:])):
        sys.exit("ERROR: --depth-bins must be at least two strictly increasing numbers")

    sites, dropped = read_vcf(
        args.vcf, args.sample_id, args.include_indels, args.all_contigs
    )

    print(
        f"{args.sample_id}: kept {len(sites)} of {dropped['total']} VCF records",
        file=sys.stderr,
    )
    for reason, count in dropped.items():
        if reason != "total" and count:
            print(f"    dropped {count:>7}  {reason}", file=sys.stderr)

    if sites.empty:
        # A wrong input file should still fail; a tumour with no usable variants should not.
        if dropped["total"] and dropped["no CONS_SRC tag"] == dropped["total"]:
            sys.exit(
                "ERROR: no record carries a CONS_SRC tag, so this VCF was not written by "
                "ont_somatic_consensus.sh"
            )
        print(
            f"WARNING: no variants left to summarise for {args.sample_id}, so the tables "
            "hold only their headers and no plot is written",
            file=sys.stderr,
        )

    sites.to_csv(f"{args.output_prefix}.vaf_by_source.sites.tsv", sep="\t", index=False)

    summary = summarise(sites)
    summary.to_csv(
        f"{args.output_prefix}.vaf_by_source.summary.tsv", sep="\t", index=False
    )

    matched = depth_matched(sites, edges, args.min_bin_size)
    matched.to_csv(
        f"{args.output_prefix}.vaf_by_source.depth_matched.tsv", sep="\t", index=False
    )

    if sites.empty:
        return

    if not args.no_plot:
        make_plot(sites, f"{args.output_prefix}.vaf_by_source.png", args.sample_id)

    print("\nper-tier summary", file=sys.stderr)
    print(
        summary.to_string(index=False, float_format=lambda value: f"{value:.4g}"),
        file=sys.stderr,
    )

    fallback = int((sites["counts_source"] == "CAF*DP").sum())
    if fallback:
        print(
            f"\nNOTE: {fallback} variant(s) had no usable two-value FORMAT/AD and used the "
            f"CAF*DP fallback here. pyclonevi_prepare.py drops these.",
            file=sys.stderr,
        )

    if matched.empty:
        print(
            "\nNOTE: no depth bin had enough variants in both a private tier and SHARED, "
            "so the depth-matched comparison is empty. Lower --min-bin-size or widen --depth-bins.",
            file=sys.stderr,
        )
    else:
        largest = matched.reindex(
            matched["median_difference"].abs().sort_values(ascending=False).index
        )
        print("\nlargest depth-matched VAF differences against SHARED", file=sys.stderr)
        print(
            largest.head(5).to_string(
                index=False, float_format=lambda value: f"{value:.4g}"
            ),
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
