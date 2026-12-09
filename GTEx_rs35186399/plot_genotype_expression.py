"""Bar plots of a gene's expression by variant genotype, one panel per tissue.

Examples:
  python plot_genotype_expression.py                    # CFD x rs35186399, (A) visceral, (B) subcutaneous adipose
  python plot_genotype_expression.py --tissues whole_blood spleen
  python plot_genotype_expression.py --gene APOE --variant rs429358 --tissues liver

For each tissue, pulls per-donor genotypes and normalized expression from the
GTEx Portal eQTL calculator (association/dyneqtl) and plots mean +/- SEM per
genotype group with donor points. Panels follow the order of --tissues. The
GTEx NES and nominal p-value are printed in each panel. Also writes a CSV of
the per-group and eQTL statistics.
"""
import csv
import string

import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import requests

import gtex
from gtex import INK, INK_2, SERIES, SURFACE


def group_stats(res, ref, alt):
    geno = np.array(res["genotypes"])
    expr = np.array(res["data"])
    out = []
    for g, name, alleles in [(0, "Wild type", f"{ref}/{ref}"),
                             (1, "Heterozygous", f"{ref}/{alt}"),
                             (2, "Homozygous alt", f"{alt}/{alt}")]:
        vals = expr[geno == g]
        n = len(vals)
        mean = vals.mean() if n else np.nan
        sem = vals.std(ddof=1) / np.sqrt(n) if n > 1 else 0.0
        out.append(dict(name=name, genotype=alleles, n=n, mean=mean, sem=sem, vals=vals))
    return out


def draw_panel(ax, groups, res, title, letter, rng):
    xy = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    for x, g in enumerate(groups):
        if g["n"] == 0:
            ax.text(x, 0.05, "n = 0\nno carriers", transform=xy, ha="center",
                    va="bottom", color=INK_2, fontsize=10)
            continue
        ax.bar(x, g["mean"], width=0.55, color=SERIES, alpha=0.85, zorder=2)
        ax.errorbar(x, g["mean"], yerr=g["sem"], color=INK, capsize=6, lw=1.5, zorder=4)
        ax.scatter(x + rng.uniform(-0.18, 0.18, g["n"]), g["vals"], s=8, color=INK_2,
                   alpha=0.35 if g["n"] > 50 else 0.7, lw=0, zorder=3)
        ax.text(x, 0.02, f"n = {g['n']}", transform=xy, ha="center", va="bottom",
                color=INK_2, fontsize=10)
    ax.axhline(0, color=INK_2, lw=0.8, zorder=1)
    ax.set_xlim(-0.5, 2.5)
    ax.set_xticks(range(3), [f"{g['name']}\n{g['genotype']}" for g in groups])
    ax.set_title(title, color=INK, fontsize=12)
    ax.text(0.99, 0.98, f"GTEx eQTL: NES = {res['nes']:.3f}, p = {res['pValue']:.2g}",
            transform=ax.transAxes, ha="right", va="top", color=INK_2, fontsize=10)
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, ha="right", va="bottom",
            color=INK, fontsize=14, fontweight="bold")
    gtex.style_axes(ax, "y")


def main():
    args = gtex.parse(gtex.parser(__doc__.splitlines()[0], default_tissues=("visceral", "subcutaneous")))
    gene = gtex.resolve_gene(args.gene)
    var = gtex.resolve_variant(args.variant)
    tissues = gtex.resolve_tissues(args.tissues, eqtl_only=True)
    symbol, vlabel = gene["geneSymbol"], gtex.variant_label(var)

    results = []
    for t in tissues:
        try:
            res = gtex.get("association/dyneqtl", gencodeId=gene["gencodeId"],
                           variantId=var["variantId"],
                           tissueSiteDetailId=t["tissueSiteDetailId"],
                           datasetId=gtex.DATASET)
        except requests.HTTPError as e:
            print(f"  skipped {t['tissueSiteDetail']}: GTEx returned HTTP "
                  f"{e.response.status_code}")
            continue
        results.append((t, res, group_stats(res, var["ref"], var["alt"])))
    if not results:
        gtex.fail("GTEx returned no data for any selected tissue")

    ncols = min(len(results), 3)
    nrows = -(-len(results) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.5 * ncols, 4.8 * nrows),
                             sharey=True, facecolor=SURFACE, squeeze=False)
    rng = np.random.default_rng(0)
    letters = string.ascii_uppercase
    for i, (t, res, groups) in enumerate(results):
        draw_panel(axes.flat[i], groups, res, t["tissueSiteDetail"],
                   letters[i] if i < 26 else "", rng)
    for ax in axes.flat[len(results):]:
        ax.set_visible(False)
    for row in axes:
        row[0].set_ylabel(f"Normalized {symbol} expression (mean ± SEM)",
                          color=INK, fontsize=12)
    fig.suptitle(f"{symbol} expression by {vlabel} genotype in GTEx v8",
                 color=INK, fontsize=14)
    fig.tight_layout()

    stem = f"{symbol.lower()}_{vlabel}_genotype_{gtex.tissue_tag(args.tissues)}"
    out_png, out_csv = gtex.output_path(stem + ".png"), gtex.output_path(stem + ".csv")
    fig.savefig(out_png, dpi=200)

    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tissue", "tissue_id", "genotype", "n", "mean_normalized_expr",
                    "sem", "gtex_nes", "gtex_nominal_p"])
        for t, res, groups in results:
            for g in groups:
                w.writerow([t["tissueSiteDetail"], t["tissueSiteDetailId"], g["genotype"],
                            g["n"], g["mean"], g["sem"], res["nes"], res["pValue"]])

    print(f"saved {out_png}\nsaved {out_csv}")
    for t, res, groups in results:
        counts = ", ".join(f"{g['genotype']} n={g['n']}" for g in groups)
        print(f"  {t['tissueSiteDetail']}: {counts}; NES={res['nes']:.3f}, "
              f"p={res['pValue']:.2g}")


if __name__ == "__main__":
    main()
