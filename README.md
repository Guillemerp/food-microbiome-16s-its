# Dual 16S & ITS Microbiome Analysis of SO₂-Free Wine Bioprotection

[![Render & Deploy Quarto Report (GitHub Pages)](https://github.com/Guillemerp/food-microbiome-16s-its/actions/workflows/publish-report.yml/badge.svg)](https://github.com/Guillemerp/food-microbiome-16s-its/actions/workflows/publish-report.yml)
[![Interactive Report](https://img.shields.io/badge/Live%20Quarto%20Report-GitHub%20Pages-0F766E?logo=quarto&logoColor=white)](https://guillemerp.github.io/food-microbiome-16s-its/)
[![R 4.4](https://img.shields.io/badge/R-DADA2%20%7C%20vegan%20%7C%20tidyverse-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> **End-to-end dual amplicon (`16S rRNA` bacteria + `ITS` yeasts/fungi) microbiome workflow in R & Quarto evaluating biomimetic, sulfite-free wine bioprotection — directly consuming the curated `v2.0` taxonomic and functional database exported by [`taxfunc-db-curator`](https://github.com/Guillemerp/taxfunc-db-curator).**

👉 **[Open the Live Interactive Quarto Report (EN/ES)](https://guillemerp.github.io/food-microbiome-16s-its/)** *(interactive Plotly charts, PERMANOVA tables, differential abundance, trans-kingdom heatmap & searchable functional guild database — zero installation required).*

<details>
<summary><strong>🇪🇸 Resumen Ejecutivo (Español)</strong></summary>

Este proyecto demuestra un flujo bioinformático completo para el análisis de **comunidades microbianas agroalimentarias** combinando secuenciación **16S rRNA (bacterias)** e **ITS (levaduras y hongos)** en un ensayo de **fermentación de vino con bioprotección sin sulfitos ($\text{SO}_2$)** (*Metschnikowia pulcherrima* + *Lachancea thermotolerans* frente a fermentación espontánea control) a lo largo de 3 etapas (*Mosto Día 0 → Alcohólica Día 5 → Post-Maloláctica Día 18*, *n* = 24 muestras).

- **Procesamiento dual en R (`DADA2`):** [scripts/01_dada2_16s_its_pipeline.R](scripts/01_dada2_16s_its_pipeline.R) implementa explícitamente la diferencia metodológica clave entre **16S** (longitud uniforme → `truncLen` fijo) e **ITS** (polimorfismo de longitud fúngica → `minLen` sin truncado fijo), asignando taxonomía contra los archivos FASTA `v2.0` curados por mi herramienta [`taxfunc-db-curator`](https://github.com/Guillemerp/taxfunc-db-curator).
- **Bioestadística composicional y ecología microbiana:** diversidad alfa (Shannon / InvSimpson, Kruskal-Wallis y Wilcoxon), diversidad beta composicional (**CLR / distancia de Aitchison + Bray-Curtis + PERMANOVA `adonis2` + `betadisper`**), abundancia diferencial con corrección FDR (BH) y **correlación trans-reino 16S × ITS** (Spearman).
- **Puente funcional y reporte profesional:** traduce automáticamente las especies a gremios funcionales enológicos/agrícolas importando `taxon_functional_annotations_v2.0.tsv` de `taxfunc-db-curator`, y publica el **informe científico interactivo en Quarto mediante GitHub Actions → GitHub Pages**.

</details>

---

## Ecosystem Architecture (Connected to `taxfunc-db-curator`)

```mermaid
flowchart LR
    A["Companion Repo (Python)\ntaxfunc-db-curator v2.0"] -->|dada2_16s_v2.0.fasta\ndada2_its_v2.0.fasta| B["1. DADA2 Dual Pipeline (R)\n16S (fixed truncLen)\nITS (variable length, minLen=50)"]
    A -->|taxon_functional_annotations_v2.0.tsv| D["3. Functional Guild Mapping\nFermentation · Bioprotection\nSpoilage · Pathogens · KEGG"]
    B --> C["2. Microbial Ecology (R / vegan)\nAlpha Diversity · CLR/Aitchison PCA\nPERMANOVA · Differential Abundance\n16S x ITS Trans-Kingdom Network"]
    C --> D
    D --> E["4. GitHub Actions CI/CD\nQuarto Render -> GitHub Pages\nInteractive EN/ES Scientific Report"]
```

---

## Visual Highlights

### 1. Dual 16S (Bacteria) & ITS (Yeasts/Fungi) Community Succession
Non-sulfite bioprotection (*M. pulcherrima* + *L. thermotolerans*) suppresses grape spoilage flora (*Botrytis*, *Hanseniaspora*, *Gluconobacter*) early, minimizes late *Brettanomyces bruxellensis* and *Acetobacter aceti* bloom, and supports clean malolactic dominance by *Oenococcus oeni* and *Lactiplantibacillus plantarum*.

![Dual 16S and ITS Wine Community Dynamics](figures/fig1_community_composition_16s_its.png)

### 2. Compositional Beta Diversity (CLR / Aitchison PCA)
Both bacterial (16S) and fungal (ITS) communities separate sharply by fermentation stage and bioprotection treatment (confirmed by `vegan::adonis2` PERMANOVA on Aitchison & Bray-Curtis distances in the live Quarto report).

![Compositional Beta Diversity CLR PCA](figures/fig2_beta_diversity_clr_permanova.png)

### 3. Curated Functional Guilds (`taxfunc-db-curator v2.0`) & Trans-Kingdom Co-Occurrence (16S × ITS)
Mapping species abundances onto the curated v2.0 functional table quantifies a drastic drop in Post-MLF spoilage guild share alongside strong negative trans-kingdom Spearman correlations between bioprotective/MLF taxa and wine spoilage agents.

![Functional Guilds and Trans-Kingdom 16S x ITS Heatmap](figures/fig3_functional_guilds_and_spoilage.png)

---

## Repository Structure

```text
food-microbiome-16s-its/
├── .github/workflows/publish-report.yml  # Auto-renders R + Quarto and deploys to GitHub Pages
├── _quarto.yml                           # Quarto website configuration
├── index.qmd                             # Full interactive R + Quarto report (EN/ES)
├── data/
│   ├── reference_from_curator/           # Curated v2.0 FASTAs & functional TSV from taxfunc-db-curator
│   ├── demo_fastq/{16s,its}/             # Lightweight 16S (fixed 250 bp) & ITS (variable-length) demo FASTQ.gz
│   └── processed/                        # 24-sample ASV tables, taxonomy, enological metadata & DADA2 QC log
├── figures/                              # High-res static preview PNGs embedded in this README
├── scripts/
│   ├── 01_dada2_16s_its_pipeline.R       # Production-ready dual 16S + ITS DADA2 pipeline in R
│   └── generate_wine_benchmark_data.py   # Reproducible benchmark & demo FASTQ generator (SEED=2026)
├── LICENSE
└── README.md
```

---

## Reproducibility & Local Execution

```bash
# 1. (Optional) Run the dual 16S + ITS DADA2 amplicon pipeline on demo or raw Illumina FASTQs
Rscript scripts/01_dada2_16s_its_pipeline.R

# 2. Render the interactive scientific report locally with Quarto
quarto render index.qmd
```

> **Data provenance transparency:** To ensure fast, deterministic CI/CD rendering without multi-gigabyte SRA downloads, the 24-sample benchmark tables and demo FASTQs are reproducibly generated (`SEED = 2026`) from the **real NCBI RefSeq 16S and ITS sequences curated in [`taxfunc-db-curator`](https://github.com/Guillemerp/taxfunc-db-curator)** following published non-sulfite wine bioprotection dynamics. `scripts/01_dada2_16s_its_pipeline.R` accepts any raw Illumina 16S/ITS FASTQ directory out of the box.
