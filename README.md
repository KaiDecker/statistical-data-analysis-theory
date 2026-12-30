# Theory and Methods of Statistical Data Analysis

Student-prepared materials for **Theory and Methods of Statistical Data Analysis** at Beijing Forestry University. The repository contains a Chinese-language course paper with an English abstract, the data and code behind its results, and chapter-by-chapter review materials in Chinese.

## Read the materials

| Collection | Coverage | Files |
| --- | --- | --- |
| [Course paper and reproduction guide](course_paper/README.md) | Laptop configurations and launch pricing in mainland China, based on 93 SKU price quotes from 40 launch reports published between 2022 and 2026 | [PDF](course_paper/paper.pdf) · [LaTeX source](course_paper/paper.tex) · [Dataset](course_paper/launch_sku_data.csv) |
| [Review materials](review_materials/README.md) | Textbook Chapters 1–6 and 9, plus a supplement on structural equation modeling | [Chapter index and reading guide](review_materials/README.md) |

The paper uses exploratory factor analysis to summarize configurations, Ward and K-means clustering to identify configuration groups, Fisher discriminant analysis to evaluate classification, and hedonic regression to estimate the association between specifications and quoted launch prices.

## Review topics

| Chapter | Topic |
| --- | --- |
| 1–2 | Multivariate normal distributions and tests for mean vectors and covariance matrices |
| 3–4 | Cluster analysis and discriminant analysis |
| 5–6 | Principal component analysis and factor analysis |
| 9 | Modeling qualitative data |
| Supplement | Structural equation modeling and its applications |

## Repository layout

```text
.
├── course_paper/       # Paper, data, analysis scripts, and LaTeX inputs
├── review_materials/  # Chapter Markdown files and their illustrations
├── LICENSE
└── README.md
```

## Reproduce the paper

From `course_paper/`, install the Python dependencies, run `make_data.py` and `analyze.py`, and compile `paper.tex` twice with XeLaTeX. The guide lists the exact commands, required fonts, and files created by each step. [Reproduction guide](course_paper/README.md#reproduce-the-paper)

## License

Original repository documentation and analysis code are available under **Creative Commons Attribution 4.0 International (CC BY 4.0)** to the extent the maintainer holds the rights to license them. Credit the repository when reusing covered material and indicate any changes. The jointly authored course paper, textbook and lecture excerpts, reproduced illustrations, university marks, and third-party source material retain their respective rights. [License text](LICENSE)
