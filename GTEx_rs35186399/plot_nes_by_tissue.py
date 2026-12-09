"""Forest plot of a variant's eQTL effect (NES) on a gene across GTEx v8 tissues.

Examples:
  python plot_nes_by_tissue.py                          # CFD x rs35186399, all 49 eQTL tissues
  python plot_nes_by_tissue.py --tissues adipose        # eQTL summary for adipose only
  python plot_nes_by_tissue.py --gene APOE --variant rs429358

For each selected tissue with eQTL data, queries the GTEx Portal eQTL
calculator (association/dyneqtl) for NES and nominal p-value. Tissues where
the variant has no carriers or GTEx returns no estimate are skipped and listed.

Error bars are approximate 95% CIs back-calculated from NES and p
(SE = |NES| / z, z = Phi^-1(1 - p/2)); GTEx does not return the SE directly.
"""
import csv
from statistics import NormalDist

import matplotlib.pyplot as plt
import numpy as np
import requests

import gtex
from gtex import INK, INK_2, SERIES, SURFACE


def approx_se(nes, p):
    z = -NormalDist().inv_cdf(max(p, 1e-300) / 2)
    return abs(nes) / z if z > 0 else float("nan")


def main():
    args = gtex.parse(gtex.parser(__doc__.splitlines()[0]))
    gene = gtex.resolve_gene(args.gene)
    var = gtex.resolve_variant(args.variant)
    tissues = gtex.resolve_tissues(args.tissues, eqtl_only=True)
    symbol, vlabel = gene["geneSymbol"], gtex.variant_label(var)

    rows, skipped = [], []
    for t in tissues:
        label = t["tissueSiteDetail"]
        try:
            res = gtex.get("association/dyneqtl", gencodeId=gene["gencodeId"],
                           variantId=var["variantId"],
                           tissueSiteDetailId=t["tissueSiteDetailId"],
                           datasetId=gtex.DATASET)
        except requests.HTTPError as e:
            skipped.append((label, f"HTTP {e.response.status_code}"))
            continue
        nes, p = res.get("nes"), res.get("pValue")
        carriers = res["hetCount"] + res["homoAltCount"]
        if nes is None or p is None or carriers == 0:
            skipped.append((label, "no carriers / no estimate"))
            continue
        se = approx_se(nes, p)
        rows.append(dict(tissue=label, tissue_id=t["tissueSiteDetailId"],
                         n=res["homoRefCount"] + carriers, carriers=carriers,
                         nes=nes, p=p, se=se,
                         ci_low=nes - 1.96 * se, ci_high=nes + 1.96 * se))
    if not rows:
        gtex.fail("no tissue had an eQTL estimate for this gene and variant")
    rows.sort(key=lambda r: r["nes"])

    tag = gtex.tissue_tag(args.tissues)
    stem = f"{symbol.lower()}_{vlabel}_nes_by_tissue" + ("" if tag == "all_tissues" else f"_{tag}")
    out_csv, out_png = gtex.output_path(stem + ".csv"), gtex.output_path(stem + ".png")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    nes = np.array([r["nes"] for r in rows])
    se = np.nan_to_num(np.array([r["se"] for r in rows]))
    sig = np.array([r["p"] < 0.05 for r in rows])
    y = np.arange(len(rows))
    bonferroni = 0.05 / len(rows)

    fig, ax = plt.subplots(figsize=(10.5, max(3.5, 0.32 * len(rows) + 2.5)),
                           facecolor=SURFACE)
    ax.axvline(0, color=INK_2, lw=0.9, zorder=1)
    ax.errorbar(nes, y, xerr=1.96 * se, fmt="none", ecolor=INK_2, lw=1,
                capsize=2, zorder=2)
    # Filled = nominal p < 0.05, hollow = not significant (shape, not color)
    ax.scatter(nes[sig], y[sig], s=55, color=SERIES, edgecolor=SURFACE, lw=1,
               zorder=3, label="p < 0.05 (nominal)")
    ax.scatter(nes[~sig], y[~sig], s=55, facecolor=SURFACE, edgecolor=SERIES,
               lw=1.5, zorder=3, label="p ≥ 0.05")

    def carrier_text(c):
        return f"{c} carrier{'s' if c != 1 else ''}"
    ax.set_yticks(y, [f"{r['tissue']} (n={r['n']}, {carrier_text(r['carriers'])})"
                      for r in rows], fontsize=11, color=INK)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel(f"GTEx NES per {var['alt']} allele (approx. 95% CI)",
                  color=INK, fontsize=12)
    fig.suptitle(f"{vlabel} effect on {symbol} expression across {len(rows)} "
                 "GTEx v8 tissues", color=INK, fontsize=15, x=0.01, ha="left")
    gtex.style_axes(ax, "x")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper left", frameon=False, fontsize=11, labelcolor=INK)

    note = ("CIs back-calculated from NES and nominal p (GTEx does not report SE). "
            f"p-values uncorrected; Bonferroni threshold for {len(rows)} tests "
            f"= {bonferroni:.2g}.")
    if skipped:
        note += f" {len(skipped)} tissue(s) skipped (no carriers or no estimate)."
    fig.text(0.01, 0.005, note, fontsize=9, color=INK_2, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(out_png, dpi=200)

    print(f"saved {out_png}\nsaved {out_csv}")
    print(f"  {sig.sum()} of {len(rows)} tissues nominal p < 0.05; "
          f"{sum(r['p'] < bonferroni for r in rows)} pass Bonferroni ({bonferroni:.2g})")
    for label, why in skipped:
        print(f"  skipped {label}: {why}")


if __name__ == "__main__":
    main()
