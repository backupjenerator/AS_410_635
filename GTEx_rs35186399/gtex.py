"""Shared helpers: GTEx Portal API access, input resolution, plot styling."""
import argparse
import re
import sys
from pathlib import Path

import requests

API = "https://gtexportal.org/api/v2"
DATASET = "gtex_v8"
GENCODE_VERSION = "v26"
GENOME_BUILD = "GRCh38/hg38"
OUTPUT_DIR = Path(__file__).parent / "outputs"

DEFAULT_GENE = "CFD"
DEFAULT_VARIANT = "rs35186399"

# Plot palette
SERIES = "#2a78d6"
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e6e5e0"
SURFACE = "#fcfcfb"

_tissue_cache = None


def get(path, **params):
    r = requests.get(f"{API}/{path}", params=params, timeout=60)
    r.raise_for_status()
    return r.json()


def fail(msg):
    sys.exit(f"error: {msg}")


# ---------------------------------------------------------------- inputs

def resolve_gene(gene):
    """Gene symbol (CFD) or Ensembl ID (ENSG00000197766[.7]) -> GTEx gene record."""
    data = get("reference/gene", geneId=gene, gencodeVersion=GENCODE_VERSION,
               genomeBuild=GENOME_BUILD)["data"]
    if not data:
        fail(f"gene '{gene}' not found in GENCODE {GENCODE_VERSION}")
    if len(data) > 1:
        ids = ", ".join(f"{g['geneSymbol']} ({g['gencodeId']})" for g in data)
        fail(f"gene '{gene}' is ambiguous: {ids}. Use the Ensembl ID.")
    return data[0]


def resolve_variant(variant):
    """rsID (rs35186399) or GTEx variant ID (chr19_860766_G_A_b38) -> GTEx variant record."""
    key = "variantId" if variant.lower().startswith("chr") else "snpId"
    data = get("dataset/variant", datasetId=DATASET, **{key: variant})["data"]
    if not data:
        fail(f"variant '{variant}' not found in GTEx v8 (GTEx only genotypes "
             "variants with MAF >= 1% in its donors)")
    return data[0]


def variant_label(var):
    return var.get("snpId") or var["variantId"]


def all_tissues():
    global _tissue_cache
    if _tissue_cache is None:
        _tissue_cache = get("dataset/tissueSiteDetail", datasetId=DATASET)["data"]
    return _tissue_cache


def _norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def resolve_tissues(terms, eqtl_only=False):
    """Match tissue search terms to GTEx tissues.

    Each term is matched case-insensitively, ignoring spaces and punctuation,
    against the tissue ID (Adipose_Subcutaneous) and name (Adipose -
    Subcutaneous). An exact match wins; otherwise every tissue containing the
    term matches, so "adipose" selects both adipose tissues and "brain" all 13
    brain regions. "all" selects every tissue.
    """
    tissues = [t for t in all_tissues() if t["hasEGenes"] or not eqtl_only]
    picked = []
    for term in terms:
        q = _norm(term)
        if q == "all":
            matches = tissues
        else:
            exact = [t for t in tissues if q in (_norm(t["tissueSiteDetailId"]),
                                                  _norm(t["tissueSiteDetail"]))]
            matches = exact or [t for t in tissues
                                if q in _norm(t["tissueSiteDetailId"])
                                or q in _norm(t["tissueSiteDetail"])]
        if not matches and eqtl_only and resolve_tissues([term]):
            fail(f"'{term}' matches only tissues without GTEx eQTL data "
                 "(too few donors). Run with --list-tissues to see the options.")
        if not matches:
            kind = "eQTL tissue" if eqtl_only else "tissue"
            fail(f"no GTEx {kind} matches '{term}'. Run with --list-tissues "
                 "to see the options.")
        picked += [t for t in matches if t not in picked]
    return picked


def tissue_tag(terms):
    """Short filename tag for a set of tissue terms."""
    if any(_norm(t) == "all" for t in terms):
        return "all_tissues"
    tag = "-".join(re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_") for t in terms)
    return tag[:60]


def print_tissues():
    print(f"{'GTEx tissue ID':45} {'eQTL data':10} name")
    for t in all_tissues():
        print(f"{t['tissueSiteDetailId']:45} {'yes' if t['hasEGenes'] else 'no':10} "
              f"{t['tissueSiteDetail']}")


# ---------------------------------------------------------------- CLI

def parser(description, variant=True, default_tissues=("all",)):
    p = argparse.ArgumentParser(
        description=description,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Tissues are matched loosely: 'adipose' selects both adipose "
               "tissues, 'brain' all brain regions, 'whole_blood' or "
               "'\"whole blood\"' just whole blood. Use --list-tissues to see all.")
    p.add_argument("--gene", default=DEFAULT_GENE,
                   help=f"gene symbol or Ensembl ID (default: {DEFAULT_GENE})")
    if variant:
        p.add_argument("--variant", default=DEFAULT_VARIANT,
                       help="rsID or GTEx variant ID, e.g. chr19_860766_G_A_b38 "
                            f"(default: {DEFAULT_VARIANT})")
    p.add_argument("--tissues", nargs="+", default=list(default_tissues),
                   metavar="TISSUE",
                   help=f"tissues to include (default: {' '.join(default_tissues)})")
    p.add_argument("--list-tissues", action="store_true",
                   help="list GTEx tissue IDs and exit")
    return p


def parse(p):
    args = p.parse_args()
    if args.list_tissues:
        print_tissues()
        sys.exit(0)
    return args


# ---------------------------------------------------------------- plotting

def style_axes(ax, grid_axis):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_2)
    ax.tick_params(colors=INK_2, labelsize=11)
    ax.grid(axis=grid_axis, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)


def output_path(name):
    OUTPUT_DIR.mkdir(exist_ok=True)
    return OUTPUT_DIR / name
