"""Bar plot of a gene's median expression (TPM) across GTEx v8 tissues.

Examples:
  python plot_tissue_expression.py                      # CFD, all 54 tissues
  python plot_tissue_expression.py --gene APOE
  python plot_tissue_expression.py --tissues adipose brain liver

Pulls per-sample TPM from the GTEx Portal API (expression/geneExpression),
plots the median per tissue with interquartile-range (25th-75th percentile)
error bars on a log scale, sorted high to low, and writes the stats to a CSV.
"""
import csv

import matplotlib.pyplot as plt
import numpy as np

import gtex
from gtex import INK, INK_2, SERIES, SURFACE


def main():
    args = gtex.parse(gtex.parser(__doc__.splitlines()[0], variant=False))
    gene = gtex.resolve_gene(args.gene)
    symbol = gene["geneSymbol"]
    wanted = {t["tissueSiteDetailId"] for t in gtex.resolve_tissues(args.tissues)}
    names = {t["tissueSiteDetailId"]: t["tissueSiteDetail"] for t in gtex.all_tissues()}

    data = gtex.get("expression/geneExpression", gencodeId=gene["gencodeId"],
                    datasetId=gtex.DATASET)["data"]
    rows = []
    for t in data:
        tid = t["tissueSiteDetailId"]
        if tid not in wanted:
            continue
        v = np.asarray(t["data"], dtype=float)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        rows.append(dict(tissue=names.get(tid, tid), tissue_id=tid, n_samples=len(v),
                         median_tpm=med, q1_tpm=q1, q3_tpm=q3))
    if not rows:
        gtex.fail(f"no expression data for {symbol} in the selected tissues")
    rows.sort(key=lambda r: r["median_tpm"], reverse=True)

    tag = gtex.tissue_tag(args.tissues)
    stem = f"{symbol.lower()}_expression_by_tissue" + ("" if tag == "all_tissues" else f"_{tag}")
    out_csv, out_png = gtex.output_path(stem + ".csv"), gtex.output_path(stem + ".png")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    med = np.array([r["median_tpm"] for r in rows])
    lo = med - np.array([r["q1_tpm"] for r in rows])
    hi = np.array([r["q3_tpm"] for r in rows]) - med
    y = np.arange(len(rows))

    fig, ax = plt.subplots(figsize=(10.5, max(3.5, 0.3 * len(rows) + 1.0)),
                           facecolor=SURFACE)
    ax.barh(y, med, height=0.72, color=SERIES, zorder=2)
    ax.errorbar(med, y, xerr=[lo, hi], fmt="none", ecolor=INK, capsize=2.5,
                lw=1, zorder=3)
    ax.set_xscale("log")
    ax.set_yticks(y, [f"{r['tissue']} (n={r['n_samples']})" for r in rows],
                  fontsize=11, color=INK)
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xlabel(f"{symbol} expression (TPM, log scale) — median across donors, "
                  "error bars = IQR", color=INK, fontsize=12)
    fig.suptitle(f"{symbol} expression across {len(rows)} GTEx v8 tissues",
                 color=INK, fontsize=15, x=0.01, ha="left")
    gtex.style_axes(ax, "x")
    ax.tick_params(axis="y", length=0)

    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    print(f"saved {out_png}\nsaved {out_csv}")
    for r in rows[:5]:
        print(f"  {r['tissue']}: median {r['median_tpm']:.1f} TPM, n={r['n_samples']}")


if __name__ == "__main__":
    main()
