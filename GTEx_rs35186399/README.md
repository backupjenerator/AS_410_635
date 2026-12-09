# GTEx eQTL plots (gene × variant × tissue)

Scripts that pull data from the [GTEx Portal API](https://gtexportal.org/api/v2)
(GTEx v8) and plot a gene's expression across tissues and by variant genotype.
Defaults reproduce the paper's analysis of **CFD** (complement factor D,
`ENSG00000197766`) and **rs35186399**, but any gene, variant and tissue set can
be given. No local data files are needed; everything is fetched at run time, so
you need an internet connection.

## Setup

Requires Python 3.10+.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Common options

Every script accepts:

| Option | Meaning | Default |
|---|---|---|
| `--gene` | gene symbol (`CFD`) or Ensembl ID (`ENSG00000197766`) | `CFD` |
| `--variant` | rsID (`rs35186399`) or GTEx variant ID (`chr19_860766_G_A_b38`); not used by the tissue-expression plot | `rs35186399` |
| `--tissues` | one or more tissue search terms, or `all` | varies per script |
| `--list-tissues` | print all GTEx tissue IDs, names and whether they have eQTL data, then exit | |

**Tissue matching** ignores case, spaces and punctuation, and matches against
both the GTEx ID (`Adipose_Subcutaneous`) and name (`Adipose - Subcutaneous`).
An exact match wins; otherwise every tissue containing the term is selected:

- `adipose` → both adipose tissues
- `brain` → all 13 brain regions
- `whole_blood` or `"whole blood"` → whole blood
- `visceral subcutaneous` → those two, in that order

GTEx v8 has 54 tissues; 49 have eQTL data. The genotype and NES scripts only
accept those 49 (the other five have too few donors).

All outputs go to `outputs/` (created automatically).

## Scripts

### `plot_tissue_expression.py` — expression across tissues (Figure 1)

```bash
python plot_tissue_expression.py                           # CFD, all 54 tissues
python plot_tissue_expression.py --gene APOE --tissues liver brain adipose
```

Median expression (TPM) across donors per tissue, interquartile-range error
bars, sorted high to low on a log scale.

Outputs: `<gene>_expression_by_tissue[_<tissues>].png` and `.csv` (n samples,
median, Q1, Q3 per tissue). The tissue suffix is omitted for all tissues.

### `plot_genotype_expression.py` — expression by genotype (Figure 2)

```bash
python plot_genotype_expression.py                         # CFD × rs35186399, (A) visceral, (B) subcutaneous adipose
python plot_genotype_expression.py --tissues whole_blood spleen
python plot_genotype_expression.py --gene APOE --variant rs429358 --tissues liver
```

One panel per tissue, in the order given, laid out up to three per row. Bars
are mean ± SEM of normalized expression for each genotype (ref/ref, ref/alt,
alt/alt), with per-donor points. Each panel prints the GTEx eQTL NES and
nominal p-value, which come from GTEx's covariate-adjusted model and are not
calculated from the bars.

Outputs: `<gene>_<variant>_genotype_<tissues>.png` and `.csv` (n, mean, SEM
per genotype group, plus GTEx NES and p per tissue).

### `plot_nes_by_tissue.py` — eQTL effect size per tissue (Supplementary Figure S1)

```bash
python plot_nes_by_tissue.py                               # CFD × rs35186399, all 49 eQTL tissues
python plot_nes_by_tissue.py --tissues adipose             # summary for adipose only
```

Forest plot of the GTEx NES per alt allele in each tissue, sorted by NES.
Filled points have nominal p < 0.05. Error bars are approximate 95% CIs
back-calculated from NES and p, because GTEx does not return the standard
error. The script prints how many tissues pass nominal and Bonferroni
thresholds, and skips (and lists) tissues where the variant has no carriers.

Outputs: `<gene>_<variant>_nes_by_tissue[_<tissues>].png` and `.csv` (n donors,
carriers, NES, p, SE, CI per tissue). This CSV replaces the old
`eqtl_summary.py` table.

### `gtex.py`

Shared code: API calls, gene/variant/tissue lookup, command-line options and
plot styling. Not run directly.

## Notes on units

- **TPM** (transcripts per million), used in the cross-tissue plot, is
  comparable across tissues.
- **Normalized expression** (genotype plots) is inverse-normal transformed
  within each tissue and centered near 0. Compare genotypes within a tissue,
  not values across tissues.
- **NES** is the change in normalized expression per copy of the alt allele,
  from GTEx's covariate-adjusted eQTL model.
- p-values are nominal. GTEx only includes variants with MAF ≥ 1% in its
  donors, and rare variants have few carriers, so treat genotype-group
  differences with caution.
