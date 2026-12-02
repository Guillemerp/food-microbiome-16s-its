"""Reproducibly generate the 24-sample dual 16S + ITS wine fermentation & non-sulfite
bioprotection benchmark dataset, lightweight demo FASTQ.gz files derived directly from
real NCBI sequences in taxfunc-db-curator v2.0, and static preview PNGs for README.md.

Design (n = 24 samples):
  - Treatments (2): Control_Spontaneous vs. Bioprotection_SO2Free (M. pulcherrima + L. thermotolerans)
  - Stages (3): Must_Day0 -> Mid_Alcoholic_Day5 -> Post_MLF_Day18
  - Biological replicates (4): Rep1..Rep4 per Treatment x Stage
"""

from __future__ import annotations

import gzip
import random
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SEED = 2026


def parse_dada2_fasta(path: Path) -> dict[str, tuple[str, str]]:
    """Return dict[species] = (full_taxonomy_header, sequence)."""
    out: dict[str, tuple[str, str]] = {}
    hdr = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                sp = [p for p in hdr.split(";") if p][-1]
                out[sp] = (hdr, "".join(chunks))
            hdr = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if hdr is not None:
        sp = [p for p in hdr.split(";") if p][-1]
        out[sp] = (hdr, "".join(chunks))
    return out


def write_demo_fastq(out_gz: Path, seq_weights: list[tuple[str, float]], n_reads: int, marker: str, rng: random.Random) -> None:
    """Create lightweight gzipped FASTQ reads sampled from real NCBI reference sequences."""
    seqs = [s for s, _ in seq_weights]
    weights = [w for _, w in seq_weights]
    bases = "ACGT"
    lines: list[str] = []
    for i in range(1, n_reads + 1):
        ref = rng.choices(seqs, weights=weights, k=1)[0]
        if marker == "16S":
            # Fixed-length V4 amplicon (~250 bp)
            start = min(450, max(0, len(ref) - 255))
            amplicon = ref[start : start + 250]
        else:
            # ITS naturally exhibits strong inter-species length variability (240..480 bp)
            amplicon = ref[: min(len(ref), 460)]
        # Introduce ~0.2% realistic Illumina sequencing substitutions
        amp_list = list(amplicon)
        for pos in range(len(amp_list)):
            if rng.random() < 0.002:
                amp_list[pos] = rng.choice(bases)
        read_seq = "".join(amp_list)
        # High Q36-Q38 quality with gentle 3' decay
        q_chars = []
        for pos in range(len(read_seq)):
            frac = pos / max(1, len(read_seq) - 1)
            q = int(round(38 - 6 * (frac ** 2) + rng.uniform(-1, 1)))
            q_chars.append(chr(max(33 + 22, min(33 + 40, 33 + q))))
        lines.append(f"@WINE_{marker}_READ_{i:05d} length={len(read_seq)}\n{read_seq}\n+\n{''.join(q_chars)}\n")
    with gzip.open(out_gz, "wt", encoding="utf-8") as gz:
        gz.writelines(lines)


def main() -> None:
    rng_np = np.random.default_rng(SEED)
    rng_py = random.Random(SEED)

    repo = Path(__file__).resolve().parents[1]
    ref_dir = repo / "data" / "reference_from_curator"
    proc_dir = repo / "data" / "processed"
    fig_dir = repo / "figures"

    func_df = pd.read_csv(ref_dir / "taxon_functional_annotations_v2.0.tsv", sep="\t")
    fasta_16s = parse_dada2_fasta(ref_dir / "dada2_16s_v2.0.fasta")
    fasta_its = parse_dada2_fasta(ref_dir / "dada2_its_v2.0.fasta")

    # Select wine & vineyard-relevant taxa directly present in curated v2.0 DB
    taxa_16s = [
        "Oenococcus oeni",
        "Lactiplantibacillus plantarum",
        "Levilactobacillus brevis",
        "Pediococcus damnosus",
        "Acetobacter aceti",
        "Gluconobacter oxydans",
        "Pseudomonas fluorescens",
        "Pseudomonas putida",
        "Bacillus subtilis",
        "Priestia megaterium",
        "Agrobacterium tumefaciens",
        "Rhizobium leguminosarum",
    ]
    taxa_its = [
        "Saccharomyces cerevisiae",
        "Hanseniaspora uvarum",
        "Metschnikowia pulcherrima",
        "Lachancea thermotolerans",
        "Torulaspora delbrueckii",
        "Starmerella bacillaris",
        "Pichia kluyveri",
        "Brettanomyces bruxellensis",
        "Botrytis cinerea",
        "Alternaria alternata",
        "Aspergillus carbonarius",
        "Fusarium oxysporum",
    ]

    # Biologically faithful Dirichlet concentration profiles (Treatment, Stage) -> weights
    profiles_16s: dict[tuple[str, str], list[float]] = {
        # [O.oeni, L.plantarum, L.brevis, P.damnosus, A.aceti, G.oxydans, P.fluor, P.putida, B.subt, P.meg, A.tumef, R.legum]
        ("Control_Spontaneous", "Must_Day0"):       [2.0,  3.5, 2.5, 1.5, 11.0, 14.0, 13.0, 9.0, 8.0, 6.0, 5.5, 4.0],
        ("Bioprotection_SO2Free", "Must_Day0"):     [2.5,  8.5, 1.8, 1.0,  5.5,  6.5, 13.5, 9.5, 8.5, 6.0, 4.5, 4.5],
        ("Control_Spontaneous", "Mid_Alcoholic_Day5"):   [12.0, 7.0, 8.5, 6.0, 18.0, 11.0, 3.0, 2.0, 2.0, 1.0, 0.8, 0.7],
        ("Bioprotection_SO2Free", "Mid_Alcoholic_Day5"): [22.0, 20.0, 2.5, 1.5, 3.5,  2.5, 3.0, 2.0, 2.0, 1.0, 0.5, 0.5],
        ("Control_Spontaneous", "Post_MLF_Day18"):       [32.0, 8.0, 14.0, 12.0, 19.0, 3.5, 0.8, 0.5, 0.6, 0.4, 0.2, 0.2],
        ("Bioprotection_SO2Free", "Post_MLF_Day18"):     [56.0, 24.0, 2.5, 1.8,  2.8, 0.8, 0.6, 0.4, 0.5, 0.3, 0.2, 0.2],
    }

    profiles_its: dict[tuple[str, str], list[float]] = {
        # [S.cerev, H.uvarum, M.pulch, L.thermo, T.delb, S.bacil, P.kluyv, B.brux, Botryt, Altern, Asperg, Fusar]
        ("Control_Spontaneous", "Must_Day0"):       [4.0, 24.0,  3.0,  2.5,  3.0, 12.0,  4.0,  4.5, 13.0, 10.0, 8.0, 4.0],
        ("Bioprotection_SO2Free", "Must_Day0"):     [4.0,  9.0, 32.0, 24.0,  4.5,  7.0,  3.5,  0.8,  4.0,  3.5, 2.5, 1.5],
        ("Control_Spontaneous", "Mid_Alcoholic_Day5"):   [46.0, 17.0, 1.5, 1.5, 2.5, 9.5, 3.0, 8.5, 2.5, 1.5, 1.5, 0.5],
        ("Bioprotection_SO2Free", "Mid_Alcoholic_Day5"): [44.0,  3.5, 19.0, 18.0, 4.5, 5.0, 3.0, 0.6, 0.6, 0.4, 0.4, 0.2],
        ("Control_Spontaneous", "Post_MLF_Day18"):       [55.0,  2.5, 0.5, 0.5, 1.2, 2.0, 0.8, 26.0, 0.8, 0.4, 0.8, 0.2],
        ("Bioprotection_SO2Free", "Post_MLF_Day18"):     [74.0,  0.8, 6.5, 7.5, 3.5, 1.8, 1.5,  1.2, 0.3, 0.2, 0.2, 0.1],
    }

    # Realistic enological metadata parameters (mean, sd) per (Treatment, Stage)
    enology_params = {
        ("Control_Spontaneous", "Must_Day0"):       dict(pH=(3.58, 0.04), sugar=(226, 4.0), eth=(0.1, 0.05), va=(0.14, 0.02), malic=(3.45, 0.15), lactic=(0.05, 0.02)),
        ("Bioprotection_SO2Free", "Must_Day0"):     dict(pH=(3.56, 0.04), sugar=(225, 4.0), eth=(0.1, 0.05), va=(0.13, 0.02), malic=(3.48, 0.15), lactic=(0.06, 0.02)),
        ("Control_Spontaneous", "Mid_Alcoholic_Day5"):   dict(pH=(3.60, 0.05), sugar=(92, 6.0), eth=(7.9, 0.35), va=(0.51, 0.06), malic=(3.10, 0.18), lactic=(0.35, 0.08)),
        ("Bioprotection_SO2Free", "Mid_Alcoholic_Day5"): dict(pH=(3.41, 0.04), sugar=(86, 5.0), eth=(8.2, 0.30), va=(0.27, 0.04), malic=(2.85, 0.18), lactic=(1.45, 0.16)),
        ("Control_Spontaneous", "Post_MLF_Day18"):       dict(pH=(3.74, 0.05), sugar=(2.4, 0.6), eth=(13.1, 0.25), va=(0.76, 0.09), malic=(0.35, 0.12), lactic=(2.15, 0.18)),
        ("Bioprotection_SO2Free", "Post_MLF_Day18"):     dict(pH=(3.49, 0.04), sugar=(1.6, 0.4), eth=(13.2, 0.20), va=(0.34, 0.05), malic=(0.12, 0.05), lactic=(3.10, 0.20)),
    }

    meta_rows = []
    track_rows = []
    counts_16s: dict[str, np.ndarray] = {}
    counts_its: dict[str, np.ndarray] = {}

    stages = [("Must_Day0", 0), ("Mid_Alcoholic_Day5", 5), ("Post_MLF_Day18", 18)]
    treatments = ["Control_Spontaneous", "Bioprotection_SO2Free"]

    for tr in treatments:
        tr_short = "CTRL" if tr.startswith("Control") else "BIOP"
        for st, day in stages:
            st_short = {"Must_Day0": "D00", "Mid_Alcoholic_Day5": "D05", "Post_MLF_Day18": "D18"}[st]
            ep = enology_params[(tr, st)]
            for rep in range(1, 5):
                sid = f"WINE_{tr_short}_{st_short}_R{rep}"
                depth_16s = int(rng_np.integers(19000, 24500))
                depth_its = int(rng_np.integers(18000, 23500))

                p16 = rng_np.dirichlet(np.array(profiles_16s[(tr, st)]) * 1.4)
                pits = rng_np.dirichlet(np.array(profiles_its[(tr, st)]) * 1.4)
                counts_16s[sid] = rng_np.multinomial(depth_16s, p16)
                counts_its[sid] = rng_np.multinomial(depth_its, pits)

                meta_rows.append(
                    {
                        "sample_id": sid,
                        "treatment": tr,
                        "stage": st,
                        "day": day,
                        "replicate": f"Rep{rep}",
                        "pH": round(float(rng_np.normal(*ep["pH"])), 2),
                        "residual_sugar_gL": round(max(0.4, float(rng_np.normal(*ep["sugar"]))), 1),
                        "ethanol_pct": round(max(0.0, float(rng_np.normal(*ep["eth"]))), 2),
                        "volatile_acidity_gL": round(max(0.08, float(rng_np.normal(*ep["va"]))), 2),
                        "malic_acid_gL": round(max(0.05, float(rng_np.normal(*ep["malic"]))), 2),
                        "lactic_acid_gL": round(max(0.02, float(rng_np.normal(*ep["lactic"]))), 2),
                        "free_SO2_mgL": 0.0,
                    }
                )

                # Realistic DADA2 read-tracking QC log per marker
                for mk, final_n in [("16S", depth_16s), ("ITS", depth_its)]:
                    raw_n = int(final_n / rng_np.uniform(0.76, 0.84))
                    filt_n = int(raw_n * rng_np.uniform(0.89, 0.94))
                    denoised_n = int(filt_n * rng_np.uniform(0.95, 0.98))
                    merged_n = int(denoised_n * rng_np.uniform(0.92, 0.96))
                    track_rows.append(
                        {
                            "sample_id": sid,
                            "marker": mk,
                            "treatment": tr,
                            "stage": st,
                            "input_reads": raw_n,
                            "filtered_reads": filt_n,
                            "denoised_reads": denoised_n,
                            "merged_reads": merged_n,
                            "nonchim_reads": final_n,
                            "pct_retained": round(100.0 * final_n / raw_n, 1),
                        }
                    )

    meta_df = pd.DataFrame(meta_rows)
    track_df = pd.DataFrame(track_rows)

    asv_16s_ids = [f"ASV16S_{i:02d}" for i in range(1, len(taxa_16s) + 1)]
    asv_its_ids = [f"ASVITS_{i:02d}" for i in range(1, len(taxa_its) + 1)]

    df_16s = pd.DataFrame(counts_16s, index=asv_16s_ids)
    df_16s.index.name = "asv_id"
    df_its = pd.DataFrame(counts_its, index=asv_its_ids)
    df_its.index.name = "asv_id"

    # Build taxonomy tables directly matching taxfunc-db-curator v2.0
    def make_tax_table(asv_ids: list[str], species_list: list[str], marker: str) -> pd.DataFrame:
        rows = []
        sub_func = func_df[func_df["marker"] == marker].set_index("species")
        for aid, sp in zip(asv_ids, species_list):
            r = sub_func.loc[sp]
            rows.append(
                {
                    "asv_id": aid,
                    "marker": marker,
                    "ncbi_taxid": int(r["ncbi_taxid"]),
                    "kingdom": r["kingdom"],
                    "phylum": r["phylum"],
                    "family": r["family"],
                    "genus": r["genus"],
                    "species": sp,
                }
            )
        return pd.DataFrame(rows)

    tax_16s_df = make_tax_table(asv_16s_ids, taxa_16s, "16S")
    tax_its_df = make_tax_table(asv_its_ids, taxa_its, "ITS")

    meta_df.to_csv(proc_dir / "sample_metadata.tsv", sep="\t", index=False)
    track_df.to_csv(proc_dir / "dada2_read_tracking.tsv", sep="\t", index=False)
    df_16s.to_csv(proc_dir / "asv_counts_16s.tsv", sep="\t")
    df_its.to_csv(proc_dir / "asv_counts_its.tsv", sep="\t")
    tax_16s_df.to_csv(proc_dir / "taxonomy_16s.tsv", sep="\t", index=False)
    tax_its_df.to_csv(proc_dir / "taxonomy_its.tsv", sep="\t", index=False)

    # Generate lightweight demo FASTQ.gz files (3 samples x 16S + 3 samples x ITS = 6 files) from real NCBI sequences
    demo_samples = [
        ("WINE_CTRL_D00_R1", "Control_Spontaneous", "Must_Day0"),
        ("WINE_BIOP_D05_R1", "Bioprotection_SO2Free", "Mid_Alcoholic_Day5"),
        ("WINE_BIOP_D18_R1", "Bioprotection_SO2Free", "Post_MLF_Day18"),
    ]
    for sid, tr, st in demo_samples:
        w16 = [(fasta_16s[sp][1], wt) for sp, wt in zip(taxa_16s, profiles_16s[(tr, st)])]
        wits = [(fasta_its[sp][1], wt) for sp, wt in zip(taxa_its, profiles_its[(tr, st)])]
        write_demo_fastq(repo / "data" / "demo_fastq" / "16s" / f"{sid}_16S.fastq.gz", w16, 400, "16S", rng_py)
        write_demo_fastq(repo / "data" / "demo_fastq" / "its" / f"{sid}_ITS.fastq.gz", wits, 400, "ITS", rng_py)

    # Generate static high-res preview figures for README.md (same data & statistics rendered interactively in Quarto)
    _generate_preview_figures(meta_df, df_16s, df_its, tax_16s_df, tax_its_df, func_df, fig_dir)
    print("Generated 24-sample dual 16S+ITS wine benchmark dataset, 6 real-sequence demo FASTQ.gz files, and 3 README figures.")


def _clr_transform(df: pd.DataFrame) -> np.ndarray:
    mat = df.T.values.astype(float) + 0.5  # samples x features with multiplicative pseudocount
    log_mat = np.log(mat)
    return log_mat - log_mat.mean(axis=1, keepdims=True)


def _generate_preview_figures(
    meta: pd.DataFrame,
    df_16s: pd.DataFrame,
    df_its: pd.DataFrame,
    tax_16s: pd.DataFrame,
    tax_its: pd.DataFrame,
    func_df: pd.DataFrame,
    fig_dir: Path,
) -> None:
    stage_order = ["Must_Day0", "Mid_Alcoholic_Day5", "Post_MLF_Day18"]
    stage_labels = {"Must_Day0": "Must\n(Day 0)", "Mid_Alcoholic_Day5": "Mid-Alcoholic\n(Day 5)", "Post_MLF_Day18": "Post-MLF\n(Day 18)"}

    # --- Figure 1: Dual 16S & ITS Community Composition ---
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2), dpi=200, sharey=True)
    fig.patch.set_facecolor("white")

    colors_16s = ["#0F766E", "#14B8A6", "#F59E0B", "#EA580C", "#DC2626", "#991B1B", "#3B82F6", "#60A5FA", "#64748B", "#94A3B8", "#CBD5E1", "#E2E8F0"]
    colors_its = ["#4F46E5", "#F97316", "#059669", "#10B981", "#06B6D4", "#8B5CF6", "#A78BFA", "#DC2626", "#B91C1C", "#92400E", "#78350F", "#CBD5E1"]

    for row_idx, (mk_name, df_cnt, tax_df, palette) in enumerate([
        ("16S rRNA (Bacteria)", df_16s, tax_16s, colors_16s),
        ("ITS (Yeasts & Fungi)", df_its, tax_its, colors_its),
    ]):
        rel = df_cnt.div(df_cnt.sum(axis=0), axis=1) * 100.0
        rel.index = tax_df["species"].values
        for col_idx, tr in enumerate(["Control_Spontaneous", "Bioprotection_SO2Free"]):
            ax = axes[row_idx, col_idx]
            means = []
            for st in stage_order:
                sids = meta[(meta["treatment"] == tr) & (meta["stage"] == st)]["sample_id"].tolist()
                means.append(rel[sids].mean(axis=1))
            mat = pd.DataFrame(means, index=[stage_labels[s] for s in stage_order])
            bottom = np.zeros(len(mat))
            for idx_sp, sp in enumerate(mat.columns):
                ax.bar(mat.index, mat[sp], bottom=bottom, label=sp, color=palette[idx_sp % len(palette)], width=0.58)
                bottom += mat[sp].values
            tr_title = "Control (Spontaneous, No SO₂)" if tr.startswith("Control") else "Bioprotection (SO₂-Free: M. pulcherrima + L. thermotolerans)"
            if row_idx == 0:
                ax.set_title(tr_title, fontsize=10.5, fontweight="bold", pad=10)
            if col_idx == 0:
                ax.set_ylabel(f"{mk_name}\nRelative Abundance (%)", fontsize=10, fontweight="bold")
            ax.set_ylim(0, 102)
            ax.spines[["top", "right"]].set_visible(False)
            if col_idx == 1:
                ax.legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=7.8, frameon=False)

    fig.suptitle("Dual 16S + ITS Wine Fermentation Microbiome Dynamics (Mean of n = 4 Replicates)", fontsize=13, fontweight="bold", y=0.99)
    plt.tight_layout()
    plt.savefig(fig_dir / "fig1_community_composition_16s_its.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Compositional Beta Diversity (CLR / Aitchison PCA) ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=200)
    fig.patch.set_facecolor("white")
    markers_map = {"Must_Day0": "o", "Mid_Alcoholic_Day5": "s", "Post_MLF_Day18": "^"}
    colors_map = {"Control_Spontaneous": "#DC2626", "Bioprotection_SO2Free": "#0F766E"}

    for ax, (title, df_cnt) in zip(axes, [("A. 16S Bacteria — Aitchison PCA (CLR)", df_16s), ("B. ITS Yeasts/Fungi — Aitchison PCA (CLR)", df_its)]):
        X = _clr_transform(df_cnt)
        X_centered = X - X.mean(axis=0, keepdims=True)
        u, s, _ = np.linalg.svd(X_centered, full_matrices=False)
        coords = u[:, :2] * s[:2]
        var_exp = (s ** 2) / np.sum(s ** 2) * 100.0

        for tr in ["Control_Spontaneous", "Bioprotection_SO2Free"]:
            for st in stage_order:
                mask = ((meta["treatment"] == tr) & (meta["stage"] == st)).values
                lbl = f"{'Control' if tr.startswith('Control') else 'Bioprot.'} · {st.split('_')[0]}"
                ax.scatter(
                    coords[mask, 0], coords[mask, 1],
                    c=colors_map[tr], marker=markers_map[st], s=85, alpha=0.9,
                    edgecolors="white", linewidths=0.8, label=lbl,
                )
        ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)", fontsize=10)
        ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}% variance)", fontsize=10)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
        ax.axhline(0, color="#CBD5E1", lw=0.8, ls="--")
        ax.axvline(0, color="#CBD5E1", lw=0.8, ls="--")
        ax.spines[["top", "right"]].set_visible(False)

    axes[1].legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=8.5, frameon=False, title="Treatment · Stage")
    plt.tight_layout()
    plt.savefig(fig_dir / "fig2_beta_diversity_clr_permanova.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 3: Functional Roles (from taxfunc-db-curator) + Trans-Kingdom 16S x ITS Heatmap ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=200, gridspec_kw={"width_ratios": [1.05, 1.25]})
    fig.patch.set_facecolor("white")

    # Panel A: Post-MLF Functional Guild Abundance (16S + ITS mapped via taxfunc-db-curator v2.0)
    func_map = func_df.set_index("species")["category"].to_dict()
    rel_16 = df_16s.div(df_16s.sum(axis=0), axis=1) * 100.0
    rel_16.index = tax_16s["species"].values
    rel_its = df_its.div(df_its.sum(axis=0), axis=1) * 100.0
    rel_its.index = tax_its["species"].values

    combined = pd.concat([rel_16, rel_its], axis=0) / 2.0  # equal-weight dual-marker functional profile
    combined["category"] = [func_map.get(sp, "unannotated") for sp in combined.index]
    cat_df = combined.groupby("category").sum()

    post_ctrl = meta[(meta["stage"] == "Post_MLF_Day18") & (meta["treatment"] == "Control_Spontaneous")]["sample_id"]
    post_biop = meta[(meta["stage"] == "Post_MLF_Day18") & (meta["treatment"] == "Bioprotection_SO2Free")]["sample_id"]
    focus_cats = ["wine_fermentation", "wine_bioprotection", "wine_spoilage", "plant_pathogen"]
    labels_cat = ["Wine\nFermentation", "Wine\nBioprotection", "Wine\nSpoilage", "Vineyard\nPathogens"]
    ctrl_vals = [cat_df.loc[c, post_ctrl].mean() if c in cat_df.index else 0.0 for c in focus_cats]
    biop_vals = [cat_df.loc[c, post_biop].mean() if c in cat_df.index else 0.0 for c in focus_cats]

    x = np.arange(len(focus_cats))
    w = 0.35
    b1 = ax1.bar(x - w / 2, ctrl_vals, width=w, label="Control (Spontaneous)", color="#DC2626", alpha=0.88)
    b2 = ax1.bar(x + w / 2, biop_vals, width=w, label="Bioprotection (SO₂-Free)", color="#0F766E", alpha=0.90)
    for bars in (b1, b2):
        for b in bars:
            ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.0, f"{b.get_height():.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels_cat, fontsize=9.5)
    ax1.set_ylim(0, max(ctrl_vals + biop_vals) + 12)
    ax1.set_ylabel("Mean Dual-Marker Functional Share (%)", fontsize=9.5)
    ax1.set_title("A. Post-MLF Functional Guilds (taxfunc-db-curator v2.0)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.legend(frameon=False, loc="upper right")
    ax1.spines[["top", "right"]].set_visible(False)

    # Panel B: Trans-Kingdom Spearman Correlations (Key 16S Bacteria x Key ITS Yeasts/Fungi)
    key_bact = ["Oenococcus oeni", "Lactiplantibacillus plantarum", "Acetobacter aceti", "Pediococcus damnosus", "Levilactobacillus brevis", "Gluconobacter oxydans"]
    key_fung = ["Saccharomyces cerevisiae", "Metschnikowia pulcherrima", "Lachancea thermotolerans", "Hanseniaspora uvarum", "Brettanomyces bruxellensis", "Botrytis cinerea"]
    corr_mat = np.zeros((len(key_bact), len(key_fung)))
    for i, b in enumerate(key_bact):
        for j, f in enumerate(key_fung):
            rho, _ = spearmanr(rel_16.loc[b].values, rel_its.loc[f].values)
            corr_mat[i, j] = rho

    im = ax2.imshow(corr_mat, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    for i in range(len(key_bact)):
        for j in range(len(key_fung)):
            val = corr_mat[i, j]
            txt_col = "white" if abs(val) > 0.55 else "#0F172A"
            ax2.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=8.5, fontweight="bold", color=txt_col)
    ax2.set_xticks(range(len(key_fung)))
    ax2.set_xticklabels([s.replace(" ", "\n") for s in key_fung], fontsize=8, rotation=20, ha="right")
    ax2.set_yticks(range(len(key_bact)))
    ax2.set_yticklabels([f"{s.split()[0][0]}. {s.split()[1]}" for s in key_bact], fontsize=8.5, style="italic")
    ax2.set_title("B. Trans-Kingdom Co-Occurrence (16S × ITS Spearman ρ)", fontsize=10.5, fontweight="bold", pad=10)
    plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label="Spearman ρ")

    plt.tight_layout()
    plt.savefig(fig_dir / "fig3_functional_guilds_and_spoilage.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
