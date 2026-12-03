#!/usr/bin/env python3
"""
Unified Script: Disease Pathway Similarity (Reactome GSEA) & Cross-Disease Scaffold Jaccard
===========================================================================================
1. Computes Reactome GSEA signed NES profiles for 4 clinical indications and calculates
   pairwise Spearman rank correlation (Pathway Similarity Score) across all 6 disease pairs.
2. Computes Bemis-Murcko Scaffold Jaccard (%) across all 10 generative methods for:
   - Mean Cross-Disease Scaffold Jaccard (all 21 pairs averaged)
   - Distinct Pair: Hepatocellular Carcinoma vs. Cardiomyopathy
   - Similar Pair: Glaucoma vs. Parkinson's Disease
"""

import os
import pandas as pd
import numpy as np
import gseapy as gp
from scipy.stats import spearmanr, pearsonr
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial import ConvexHull
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

# Resolve project root (/users/stgrad/rojashrj/Projects/omics2mol)
BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT_DIR = os.path.join(BASE_DIR, "results", "tables_v2")
FIG_DIR_V2 = os.path.join(BASE_DIR, "Figures", "v2")
FIG_DIR_TF = os.path.join(BASE_DIR, "TheraFlow", "Figures")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR_V2, exist_ok=True)
os.makedirs(FIG_DIR_TF, exist_ok=True)


# ==============================================================================
# PART 1: PATHWAY SIMILARITY SCORE (REACTOME GSEA + SPEARMAN CORRELATION)
# ==============================================================================
def compute_pathway_similarity():
    print("=" * 70)
    print("PART 1: Computing Reactome GSEA & Pathway Similarity Scores")
    print("=" * 70)

    gene_info_path = os.path.join(
        BASE_DIR,
        "TheraFlow/method_processing/data/LINCS/GSE70138/GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz",
    )
    gmt_path = os.path.join(BASE_DIR, "data/pathways/c2.cp.reactome.v2024.1.Hs.symbols.gmt")

    gene_info = pd.read_csv(gene_info_path, sep="\t")
    lm_map = dict(zip(gene_info["pr_gene_id"].astype(str), gene_info["pr_gene_symbol"]))

    diseases = {
        "Cardiomyopathy": os.path.join(BASE_DIR, "TheraFlow/method_processing/data/test_datasets/rest_methods/cardiomyopathy.csv"),
        "Glaucoma": os.path.join(BASE_DIR, "TheraFlow/method_processing/data/test_datasets/rest_methods/glaucoma.csv"),
        "Hepatocellular Carcinoma": os.path.join(BASE_DIR, "TheraFlow/method_processing/data/test_datasets/rest_methods/hcc.csv"),
        "Parkinson's Disease": os.path.join(BASE_DIR, "TheraFlow/method_processing/data/test_datasets/rest_methods/parkinsons.csv"),
    }

    nes_dict = {}
    for dname, fpath in diseases.items():
        df = pd.read_csv(fpath)
        genes = [c for c in df.columns if c != "sig_id"]
        symbols = [lm_map.get(g, g) for g in genes]
        vals = df[genes].iloc[0].values
        rnk = (
            pd.DataFrame({"gene": symbols, "score": vals})
            .dropna()
            .drop_duplicates(subset="gene")
            .sort_values(by="score", ascending=False)
        )
        res = gp.prerank(
            rnk=rnk,
            gene_sets=gmt_path,
            min_size=5,
            max_size=500,
            permutation_num=1000,
            seed=42,
            verbose=False,
        )
        nes_dict[dname] = res.res2d.set_index("Term")["NES"].astype(float)

    nes_df = pd.DataFrame(nes_dict).dropna()
    print(f"Common Reactome pathways across all 4 diseases: {len(nes_df)}")

    disease_names = list(diseases.keys())
    pairwise_rows = []
    for i in range(len(disease_names)):
        for j in range(i + 1, len(disease_names)):
            d1, d2 = disease_names[i], disease_names[j]
            rho, pval = spearmanr(nes_df[d1], nes_df[d2])
            r_p, p_p = pearsonr(nes_df[d1], nes_df[d2])
            pairwise_rows.append(
                {
                    "Disease_1": d1,
                    "Disease_2": d2,
                    "Pair": f"{d1} vs. {d2}",
                    "Pathway_Similarity_Spearman_rho": round(rho, 6),
                    "Spearman_P_value": pval,
                    "Pearson_r": round(r_p, 6),
                    "Common_Pathways_N": len(nes_df),
                }
            )

    sim_df = pd.DataFrame(pairwise_rows).sort_values(by="Pathway_Similarity_Spearman_rho").reset_index(drop=True)
    sim_df["Biological_Rank"] = range(1, len(sim_df) + 1)

    out_path = os.path.join(OUT_DIR, "pathway_similarity_scores.csv")
    sim_df.to_csv(out_path, index=False)
    print("\nPathway Similarity Scores (Spearman rho across signed NES):")
    print(sim_df[["Biological_Rank", "Pair", "Pathway_Similarity_Spearman_rho", "Spearman_P_value"]].to_string(index=False))
    print(f"\nSaved pathway similarity table to: {out_path}")
    return sim_df


# ==============================================================================
# PART 2: CROSS-DISEASE BEMIS-MURCKO SCAFFOLD JACCARD TABLE
# ==============================================================================
def extract_scaffolds(csv_path):
    """Parse SMILES, canonicalize, and return set of unique non-empty Bemis-Murcko scaffolds."""
    if not os.path.exists(csv_path):
        return set()
    df = pd.read_csv(csv_path)
    if "SMILES" not in df.columns:
        return set()
    scaffolds = set()
    for raw_smi in df["SMILES"].dropna().astype(str):
        mol = Chem.MolFromSmiles(raw_smi)
        if mol is not None:
            scaff = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            if scaff:
                scaffolds.add(scaff)
    return scaffolds


def jaccard_pct(set_a, set_b):
    """Compute Jaccard similarity (%) between two sets."""
    union_len = len(set_a | set_b)
    if union_len == 0:
        return 0.0
    return (len(set_a & set_b) / union_len) * 100.0


def compute_scaffold_jaccard_table():
    print("\n" + "=" * 70)
    print("PART 2: Computing Cross-Disease Bemis-Murcko Scaffold Jaccard Table")
    print("=" * 70)

    outputs_dir = os.path.join(BASE_DIR, "TheraFlow/method_processing/outputs_v1")
    methods_map = {
        "biaae": "BiAAE",
        "bicev": "BiCEV",
        "fame": "FAME",
        "gex2sgen": "Gex2SGen",
        "gexmolgen": "GExMolGen",
        "gxrnn": "GxRNN",
        "paccmann_rl": "Paccmann RL",
        "smilesgen": "SmilesGEN",
        "transgem": "TransGEM",
        "triomphe": "TRIOMPHE",
    }

    all_diseases = [
        "cardiomyopathy",
        "glaucoma",
        "glaucoma_bulk",
        "hcc",
        "lincs1000_1",
        "lincs1000_2",
        "parkinsons",
    ]

    rows = []
    for folder, display_name in methods_map.items():
        method_dir = os.path.join(outputs_dir, folder)
        scaff_by_disease = {
            d: extract_scaffolds(os.path.join(method_dir, f"{d}.csv"))
            for d in all_diseases
        }

        # 1. Mean Cross-Disease Scaffold Jaccard (%) across all 21 pairs
        pair_jaccards = []
        for i in range(len(all_diseases)):
            for j in range(i + 1, len(all_diseases)):
                d1, d2 = all_diseases[i], all_diseases[j]
                pair_jaccards.append(jaccard_pct(scaff_by_disease[d1], scaff_by_disease[d2]))
        mean_jaccard = float(np.mean(pair_jaccards))

        # 2. Distinct Pair: Hepatocellular Carcinoma (hcc) vs. Cardiomyopathy
        distinct_jaccard = jaccard_pct(scaff_by_disease["hcc"], scaff_by_disease["cardiomyopathy"])

        # 3. Similar Pair: Glaucoma vs. Parkinson's Disease
        similar_jaccard = jaccard_pct(scaff_by_disease["glaucoma"], scaff_by_disease["parkinsons"])

        # 4. Null Permutation Model (50 iterations preserving per-disease scaffold pool sizes)
        all_unique_scaffs = list(set().union(*scaff_by_disease.values()))
        n_iters = 50
        null_mean_list, null_distinct_list, null_similar_list = [], [], []

        if len(all_unique_scaffs) > 0:
            for it in range(n_iters):
                rng = np.random.default_rng(100 + it)
                null_sets = {
                    d: set(rng.choice(all_unique_scaffs, size=len(scaff_by_disease[d]), replace=True))
                    if len(scaff_by_disease[d]) > 0 else set()
                    for d in all_diseases
                }
                it_pairs = [
                    jaccard_pct(null_sets[all_diseases[i]], null_sets[all_diseases[j]])
                    for i in range(len(all_diseases))
                    for j in range(i + 1, len(all_diseases))
                ]
                null_mean_list.append(float(np.mean(it_pairs)))
                null_distinct_list.append(jaccard_pct(null_sets["hcc"], null_sets["cardiomyopathy"]))
                null_similar_list.append(jaccard_pct(null_sets["glaucoma"], null_sets["parkinsons"]))

            mean_null = float(np.mean(null_mean_list))
            distinct_null = float(np.mean(null_distinct_list))
            similar_null = float(np.mean(null_similar_list))
        else:
            mean_null, distinct_null, similar_null = 0.0, 0.0, 0.0

        mean_ratio = (mean_jaccard / mean_null) if mean_null > 0 else 0.0
        distinct_ratio = (distinct_jaccard / distinct_null) if distinct_null > 0 else 0.0
        similar_ratio = (similar_jaccard / similar_null) if similar_null > 0 else 0.0

        rows.append(
            {
                "Method": display_name,
                "Mean_Cross_Disease_Scaffold_Jaccard_%": round(mean_jaccard, 2),
                "Mean_Null_Scaffold_Jaccard_%": round(mean_null, 2),
                "Mean_Obs_Null_Ratio": round(mean_ratio, 3),
                "Distinct_Pair_HCC_vs_Cardiomyopathy_%": round(distinct_jaccard, 2),
                "Distinct_Null_%": round(distinct_null, 2),
                "Distinct_Obs_Null_Ratio": round(distinct_ratio, 3),
                "Similar_Pair_Glaucoma_vs_Parkinsons_%": round(similar_jaccard, 2),
                "Similar_Null_%": round(similar_null, 2),
                "Similar_Obs_Null_Ratio": round(similar_ratio, 3),
            }
        )

    result_df = pd.DataFrame(rows).sort_values(
        by="Mean_Cross_Disease_Scaffold_Jaccard_%", ascending=True
    ).reset_index(drop=True)

    out_path = os.path.join(OUT_DIR, "cross_disease_scaffold_jaccard_summary.csv")
    result_df.to_csv(out_path, index=False)

    print("\nCross-Disease Scaffold Jaccard Summary (%):")
    print(result_df.to_string(index=False))
    print(f"\nSaved scaffold Jaccard table to: {out_path}")
    return result_df


# ==============================================================================
# PART 3: MULTIPLE CORRESPONDENCE ANALYSIS (MCA) ON 13 FEATURES
# (Excluding Cross_Disease_Fidelity, Consensus_Lead_Yield, Conformer_Strain_Tier)
# ==============================================================================
def compute_mca_13feat():
    print("\n" + "=" * 70)
    print("PART 3: Running 13-Feature MCA & Exporting PDF Plot")
    print("=" * 70)

    mca_in_path = os.path.join(OUT_DIR, "mca_features_matrix.csv")
    df_raw = pd.read_csv(mca_in_path).set_index("Method")
    exclude_cols = {
        "MCA_Cluster",
        "Cross_Disease_Fidelity",
        "Consensus_Lead_Yield",
        "Conformer_Strain_Tier",
    }
    feature_cols = [c for c in df_raw.columns if c not in exclude_cols]
    df_in = df_raw[feature_cols]
    print(f"Using {len(feature_cols)} features: {feature_cols}")

    Z = pd.get_dummies(df_in, prefix_sep=": ").astype(float)
    methods = df_in.index.tolist()
    categories = Z.columns.tolist()

    # Standard MCA via SVD of standardized correspondence matrix
    Z_mat = Z.values
    N = Z_mat.sum()
    P = Z_mat / N
    r = P.sum(axis=1)
    c = P.sum(axis=0)
    Dr_inv_sqrt = np.diag(1.0 / np.sqrt(r))
    Dc_inv_sqrt = np.diag(1.0 / np.sqrt(c))
    S = Dr_inv_sqrt @ (P - np.outer(r, c)) @ Dc_inv_sqrt

    U, s, Vt = np.linalg.svd(S, full_matrices=False)
    eigenvalues = s ** 2
    total_inertia = eigenvalues.sum()
    explained_pct = (eigenvalues / total_inertia) * 100.0

    # Principal coordinates for methods (F) and categories (G)
    F = Dr_inv_sqrt @ U @ np.diag(s)
    G = Dc_inv_sqrt @ Vt.T @ np.diag(s)

    # Hierarchical clustering (Ward linkage, k=4) on Dim 1 & Dim 2
    Z_link = linkage(F[:, :2], method="ward")
    clusters = fcluster(Z_link, t=4, criterion="maxclust")

    method_coords_df = pd.DataFrame(
        {
            "Method": methods,
            "Dim1": F[:, 0],
            "Dim2": F[:, 1],
            "Dim3": F[:, 2],
            "Dim4": F[:, 3],
            "Cluster": clusters,
        }
    )
    method_coords_df.to_csv(os.path.join(OUT_DIR, "mca_13feat_method_coordinates.csv"), index=False)

    eig_df = pd.DataFrame(
        {
            "Dimension": [f"Dim {i+1}" for i in range(len(eigenvalues))],
            "Eigenvalue": eigenvalues,
            "Explained_Inertia_%": explained_pct,
            "Cumulative_Inertia_%": np.cumsum(explained_pct),
        }
    )
    eig_df.to_csv(os.path.join(OUT_DIR, "mca_13feat_eigenvalues.csv"), index=False)

    print(f"Dim 1 inertia: {explained_pct[0]:.2f}% | Dim 2 inertia: {explained_pct[1]:.2f}% | Cumulative: {explained_pct[0]+explained_pct[1]:.2f}%")
    print(method_coords_df[["Method", "Dim1", "Dim2", "Cluster"]].to_string(index=False))

    # Plot Dim 1 vs. Dim 2
    fig, ax = plt.subplots(figsize=(11, 8.5), dpi=300)
    ax.axhline(0, color="#94a3b8", linestyle="--", linewidth=1.0, zorder=1)
    ax.axvline(0, color="#94a3b8", linestyle="--", linewidth=1.0, zorder=1)

    palette = {1: "#16a34a", 2: "#d97706", 3: "#2563eb", 4: "#dc2626"}
    cluster_names = {
        1: "Cluster 1: Fragment Graph (FAME, GExMolGen)",
        2: "Cluster 2: SELFIES Decoders (TransGEM, TRIOMPHE)",
        3: "Cluster 3: SMILES VAE/RNN (n=5)",
        4: "Cluster 4: Policy RL (Paccmann RL)",
    }
    unique_clusters = sorted(method_coords_df["Cluster"].unique())

    for cl in unique_clusters:
        sub = method_coords_df[method_coords_df["Cluster"] == cl]
        pts = sub[["Dim1", "Dim2"]].values
        col = palette.get(cl, "#475569")
        if len(pts) >= 3:
            hull = ConvexHull(pts)
            poly = Polygon(pts[hull.vertices], closed=True, facecolor=col, alpha=0.10, edgecolor=col, linewidth=1.5, linestyle="--", zorder=2)
            ax.add_patch(poly)
        elif len(pts) == 2:
            ax.plot(pts[:, 0], pts[:, 1], color=col, alpha=0.35, linewidth=2.0, linestyle="--", zorder=2)

        ax.scatter(
            pts[:, 0],
            pts[:, 1],
            s=140,
            color=col,
            edgecolors="#0f172a",
            linewidth=1.2,
            label=cluster_names.get(cl, f"Cluster {cl} (n={len(pts)})"),
            zorder=4,
        )

    for _, row in method_coords_df.iterrows():
        ax.annotate(
            row["Method"],
            (row["Dim1"], row["Dim2"]),
            xytext=(7, 6),
            textcoords="offset points",
            fontsize=10.5,
            fontweight="bold",
            color="#0f172a",
            zorder=5,
        )

    cat_contrib = (c[:, None] * (G[:, :2] ** 2)) / eigenvalues[:2]
    top_cat_idx = np.argsort(-(cat_contrib[:, 0] + cat_contrib[:, 1]))[:12]
    for idx in top_cat_idx:
        gx, gy = G[idx, 0] * 0.72, G[idx, 1] * 0.72
        ax.scatter(gx, gy, marker="^", s=45, color="#64748b", alpha=0.75, zorder=3)
        ax.annotate(
            categories[idx],
            (gx, gy),
            xytext=(4, -9),
            textcoords="offset points",
            fontsize=7.5,
            color="#475569",
            style="italic",
            alpha=0.85,
            zorder=3,
        )

    ax.set_xlabel(f"Dimension 1 ({explained_pct[0]:.2f}% Inertia)", fontsize=12, fontweight="bold", color="#0f172a")
    ax.set_ylabel(f"Dimension 2 ({explained_pct[1]:.2f}% Inertia)", fontsize=12, fontweight="bold", color="#0f172a")
    ax.set_title(
        "Multiple Correspondence Analysis (MCA) of 10 Generative Models\n"
        "(13 Features: 10 Architectural + Validity, QED, SA | Dim 1 vs. Dim 2)",
        fontsize=13.5,
        fontweight="bold",
        color="#0f172a",
        pad=14,
    )
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=10)
    ax.grid(True, linestyle=":", alpha=0.45, zorder=0)

    plt.tight_layout()
    pdf_v2 = os.path.join(FIG_DIR_V2, "fig_mca_13feat_dim1_vs_dim2.pdf")
    pdf_tf = os.path.join(FIG_DIR_TF, "fig_mca_13feat_dim1_vs_dim2.pdf")
    png_v2 = os.path.join(FIG_DIR_V2, "fig_mca_13feat_dim1_vs_dim2.png")
    fig.savefig(pdf_v2, format="pdf", bbox_inches="tight")
    fig.savefig(pdf_tf, format="pdf", bbox_inches="tight")
    fig.savefig(png_v2, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved MCA PDF plot to: {pdf_v2}")
    print(f"Saved MCA PDF plot to: {pdf_tf}")
    return method_coords_df, eig_df


if __name__ == "__main__":
    compute_pathway_similarity()
    compute_scaffold_jaccard_table()
    compute_mca_13feat()

