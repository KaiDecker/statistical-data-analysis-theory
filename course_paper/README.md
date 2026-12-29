# Course Paper and Reproduction Guide

[Repository overview](../README.md) · [Read the PDF](paper.pdf) · [LaTeX source](paper.tex)

The paper analyzes laptop configurations and launch prices in mainland China. The sample contains 93 SKU-level quotes from 40 IT Home reports published from 2022 to 2026. Factor, cluster, and discriminant analyses use 70 complete observations. The within-report fixed-effects model uses 73 observations.

## Files

| File | Purpose |
| --- | --- |
| [`paper.pdf`](paper.pdf) | Compiled paper with Chinese and English abstracts |
| [`paper.tex`](paper.tex), [`cover.tex`](cover.tex), [`style.tex`](style.tex) | LaTeX entry point, title page, and formatting |
| [`launch_sku_data.csv`](launch_sku_data.csv) | SKU configurations, quoted prices, and source links |
| [`make_data.py`](make_data.py) | Rebuilds the dataset from hand-entered source records |
| [`analyze.py`](analyze.py) | Runs the statistical analyses and regenerates figures and tables |
| [`assets/`](assets/), [`figures/`](figures/), [`tables/`](tables/) | Cover artwork, six figures, and twelve table inputs used by LaTeX |
| [`requirements.txt`](requirements.txt) | Python dependencies |

## Reproduce the paper

Install Python 3.10 or later and TeX Live with XeLaTeX, CTeX, and the packages loaded by `style.tex`. The original layout uses Times New Roman, SimSun, and KaiTi. The figures use Times New Roman and SimSun. The cover requires `NotoEmoji-Regular.ttf`, available from TeX Live with `tlmgr install noto-emoji`. Font substitutions can change figure and page layout.

Run these commands from the repository root in PowerShell.

```powershell
Set-Location course_paper
python -m pip install -r requirements.txt
python make_data.py
python analyze.py
xelatex -interaction=nonstopmode -halt-on-error paper.tex
xelatex -interaction=nonstopmode -halt-on-error paper.tex
```

- `make_data.py` rebuilds `launch_sku_data.csv`.
- `analyze.py` reads the CSV and regenerates six figures, eleven LaTeX tables, diagnostic CSVs, and `results.json`. [`tables/cpu.tex`](tables/cpu.tex) is a hand-checked lookup table maintained separately.
- Two XeLaTeX passes build `paper.pdf` and resolve the table of contents and cross-references. To rebuild the PDF alone, run the last two commands using the included figures and tables.

The analysis fixes random seeds and uses 100 K-means initializations in the random-start comparison, 200 resamples for cluster stability, and 1,999 resamples for the wild cluster bootstrap. Git ignores diagnostic CSVs, `results.json`, and LaTeX intermediate files.

## Dataset fields

| Fields | Meaning |
| --- | --- |
| `sku_id`, `model_sku` | SKU identifier and product variant |
| `year`, `brand` | Report year and manufacturer brand |
| `article_id`, `source_url` | Source report identifier and link |
| `price_cny`, `remark` | Public launch quote in yuan and notes on the quote or its interpretation |
| `cpu_model`, `cpu_grade` | Processor model and product tier (5, 7, or 9) |
| `ram_gb`, `ssd_gb` | Memory and solid-state storage in GB |
| `screen_in`, `refresh_hz` | Screen size in inches and refresh rate in Hz |
| `discrete_gpu`, `panel`, `is_oled` | Discrete graphics indicator, display panel type, and OLED indicator |
| `battery_wh`, `weight_kg` | Battery capacity in Wh and device weight in kg |

Blank cells indicate undisclosed values. The dataset is a non-probability sample of verifiable launch quotes. The analysis describes associations within the observed sample.
