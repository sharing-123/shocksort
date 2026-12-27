<p align="center"><a href="https://sharing-123.github.io/shocksort/"><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/banner.webp" width="100%" alt="shocksort in platinum letters under two glass vessels, one feeding grape beads and one ice blue beads into an eleven-sided prism"></a></p>

<p align="center">
  <a href="https://sharing-123.github.io/shocksort/"><img src="https://img.shields.io/badge/Live-3D_page-c391ff?style=for-the-badge&labelColor=0d0716" alt="Live 3D page"></a>
  <a href="https://colab.research.google.com/github/sharing-123/shocksort/blob/main/shocksort.ipynb"><img src="https://img.shields.io/badge/Open_in-Colab-c391ff?style=for-the-badge&labelColor=0d0716&logo=googlecolab&logoColor=c391ff" alt="Open the notebook in Colab"></a>
  <a href="https://github.com/sharing-123/shocksort/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/sharing-123/shocksort/ci.yml?style=for-the-badge&label=Tests&labelColor=0d0716&color=0f6b9e" alt="Tests"></a>
  <a href="https://osf.io/ywhc2"><img src="https://img.shields.io/badge/OSF-registered-0f6b9e?style=for-the-badge&labelColor=0d0716" alt="Registered on OSF"></a>
  <a href="https://doi.org/10.5281/zenodo.25680825"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25680825-0f6b9e?style=for-the-badge&labelColor=0d0716" alt="DOI 10.5281/zenodo.25680825"></a>
  <a href="https://github.com/sharing-123/shocksort/blob/main/LICENSE"><img src="https://img.shields.io/badge/License-MIT-6a1bb8?style=for-the-badge&labelColor=0d0716" alt="MIT licence"></a>
</p>

shocksort scores published blood signatures of sepsis exactly as they were published, or refuses, and this repository holds what happened when we tested them against patients whose illness was not an infection.

<picture>
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/stats-light.svg">
  <img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/stats-dark.svg" width="100%" alt="AUC 0.98 for septic against cardiogenic shock in a small open cohort, 0.78 pooled over three locked cohorts, 0.62 for the median of 5,000 random scores, 0.69 pooled after white cells are removed">
</picture>

<p align="center"><a href="https://sharing-123.github.io/shocksort/"><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/journey.webp" width="100%" alt="One unbroken zoom from two blood vessels into a white cell, its RNA and the results"></a></p>
<p align="center"><sub>One zoom without a cut. Each scene grows out of the centre of the last, and every bead, rod and column from the genes onward is a number in <a href="https://github.com/sharing-123/shocksort/blob/main/docs/evidence.json">evidence.json</a>.</sub></p>

```bash
pip install shocksort
```

```python
import pandas as pd
import shocksort

expr = pd.read_csv("examples/synthetic.csv", index_col=0)  # genes in rows, samples in columns, log2 values
shocksort.check(expr)["scorable"]                          # True, all eleven genes are there
shocksort.score(expr)                                      # one number per sample, higher is more like sepsis
```

This is a research tool and not a diagnosis. A score ranks samples within one dataset. It has no cut-off and cannot be compared between datasets.

## Why it exists

Septic shock and cardiogenic shock can look the same when a patient arrives. The first calls for fluid and antibiotics. The second may get worse with that fluid. Several gene scores claim to recognise sepsis from blood, and most were tested against healthy people or a mixture of inflamed ones. We wanted to know how they fare against a failing heart.

Public code for these scores also drifts. Our own pilot used a wrong weight at first, old arrays call the same gene by a former name, and a missing gene often passes in silence. shocksort keeps the published genes and formulas fixed, translates former symbols, and stops when too few genes were measured.

<table>
<tr>
<td width="50%"><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/sorting.webp" width="100%" alt="Thirty-two beads sorted into two glass columns"><br><sub>Septic against cardiogenic shock within 16 hours of admission. 21 and 11 patients, AUC 0.98. We had seen these data before the protocol was written.</sub></td>
<td width="50%"><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/test.webp" width="100%" alt="Four glass tubes with confidence intervals above a red plate"><br><sub>The locked test. Three cohorts, 759 patients with sepsis and 172 without infection, pooled AUC 0.78 (95% CI 0.69 to 0.85). We had asked for 0.80.</sub></td>
</tr>
<tr>
<td><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/random.webp" width="100%" alt="A histogram of ice blue columns with a grape blade to its right"><br><sub>5,000 scores built from random genes of the same expression and variance. Their median was 0.62, so an AUC a little above 0.6 is no achievement.</sub></td>
<td><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/cells.webp" width="100%" alt="Beads that sink as small particles drift away"><br><sub>With the balance of neutrophils and lymphocytes removed, the pooled AUC fell to 0.69 (95% CI 0.57 to 0.79).</sub></td>
</tr>
<tr>
<td><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/boundary.webp" width="100%" alt="Three glass columns of beads whose heights overlap"><br><sub>Vasoplegia after heart surgery, measured in neutrophils. Twenty patients, AUC 0.76 (95% CI 0.49 to 0.91), which includes chance.</sub></td>
<td><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/rna.webp" width="100%" alt="A strand of RNA with eleven large beads named after genes"><br><sub>The eleven genes of the Sepsis MetaScore. Grape genes rise in sepsis and ice blue ones fall.</sub></td>
</tr>
</table>

## What the numbers say

<picture>
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/forest-light.svg">
  <img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/forest-dark.svg" width="100%" alt="Forest plot of the AUC in open and locked cohorts">
</picture>

| AUC | GSE134347<br>non-infectious ICU | GSE65682<br>non-infectious ICU | GSE236713<br>cardiac arrest | Pooled, 95% CI |
|---|---|---|---|---|
| Eleven genes, `metascore` | 0.82 | 0.77 | 0.77 | 0.78 (0.69 to 0.85) |
| PLAC8 and PLA2G7 | 0.84 | 0.79 | 0.91 | 0.85 (0.61 to 0.95) |
| Four genes | 0.84 | 0.77 | 0.90 | 0.84 (0.61 to 0.95) |
| Eleven genes, white cells removed | 0.73 | 0.65 | 0.70 | 0.69 (0.57 to 0.79) |

The score knows something about infection that random genes and cell counts do not explain. It is still a moderate test. Set to catch 90% of sepsis, it cleared 31% to 46% of the patients who had none, and against cardiac arrest its AUC slid from 0.77 on day 1 to 0.63 on day 5. The two-gene score did better on day 1 after cardiac arrest and varied more between cohorts.

Protocol, code and gene directions were hashed and sent to [OSF](https://osf.io/ywhc2) before the locked matrices were downloaded for this study. Two caveats belong next to that sentence. A [2017 benchmark](https://doi.org/10.1097/CCM.0000000000002021) had already scored part of GSE65682 and all of GSE74224, which we noticed only afterwards. The first locked run crashed while saving its file and was repeated, with identical checksums. The [amendments](https://github.com/sharing-123/shocksort/blob/main/study/frozen/AMANDEMEN.md) record both, in Indonesian.

## How the tool behaves

```mermaid
%%{init: {"theme": "base", "themeVariables": {"primaryColor": "#1a1029", "primaryTextColor": "#eceaf3", "primaryBorderColor": "#c391ff", "lineColor": "#8a7bb0"}}}%%
flowchart LR
    A[log2 matrix<br>genes by samples] --> B[Former symbols<br>translated]
    B --> C{Enough genes?}
    C -- no --> D[LowCoverage<br>names what is missing]
    C -- yes --> E[Published formula]
    E --> F[One score per sample]
```

| Signature | Genes | Needs | Source |
|---|---|---|---|
| `metascore` | 6 up, 5 down | 9 of 11 | [Sweeney 2015](https://doi.org/10.1126/scitranslmed.aaa5993) |
| `plac8_pla2g7` | PLAC8, PLA2G7 | both | [Balk 2024](https://doi.org/10.3390/jcm13051194) |
| `four_gene` | PLAC8, LAMP1, PLA2G7, CEACAM4 | all four | [McHugh 2015](https://doi.org/10.1371/journal.pmed.1001916) |

`shocksort.auc(scores, is_sepsis)` returns an AUC with a DeLong interval. Values above 50 raise `NotLog2`, because raw intensities would give a number that looks fine and means nothing. Each signature lists the datasets it was discovered in, so you can avoid calling a test in one of them external. The last two reproduce published gene arithmetic on research platforms and are not the commercial SeptiCyte assays.

The command line does the same.

```bash
shocksort genes
shocksort check matrix.csv
shocksort score matrix.csv --signature plac8_pla2g7 --json
```

## Limits

Only 11 patients had cardiogenic shock, and no other public cohort of pure cardiogenic shock was found, so the most striking number here is also the weakest. Cardiac arrest is not cardiogenic shock. The locked cohorts enrolled sepsis of any severity. The comparators in GSE134347 carry a label and no diagnosis. White cells were estimated from genes and not counted.

## Reproduce it

```bash
git clone https://github.com/sharing-123/shocksort
cd shocksort
pip install -e ".[test]"
pytest
python study/reproduce.py      # downloads several hundred megabytes from GEO
```

The script is a second implementation. It rebuilds twelve AUCs of three signatures from the original files and compares them with the locked run. The code that ran the study is kept byte for byte in [study/frozen](https://github.com/sharing-123/shocksort/tree/main/study/frozen), with comments in Indonesian. The [notebook](https://colab.research.google.com/github/sharing-123/shocksort/blob/main/shocksort.ipynb) already shows its outputs and needs no setup.

<table>
<tr>
<td width="66%">

Please cite the [software](https://github.com/sharing-123/shocksort/blob/main/CITATION.cff) together with the article behind the signature you use. Version 0.1.0 is archived at [10.5281/zenodo.25680825](https://doi.org/10.5281/zenodo.25680825). GitHub offers the entry under *Cite this repository*.

Expression data come from the [Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/) and belong to the authors of each study. The page uses [three.js](https://threejs.org/), Marcellus, Figtree and Gentilis, whose licences are in [docs/vendor](https://github.com/sharing-123/shocksort/tree/main/docs/vendor). The code is under the [MIT licence](https://github.com/sharing-123/shocksort/blob/main/LICENSE).

</td>
<td width="34%"><img src="https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/phone.webp" width="100%" alt="The same zoom on a phone"></td>
</tr>
</table>
