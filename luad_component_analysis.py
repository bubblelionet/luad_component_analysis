#!/usr/bin/env python
import argparse, yaml, os
import scanpy as sc
import anndata
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from utils.io_helpers import load_positions

def tag_components_from_nest(adata, nest_csv_path, components):
    """Tag adata.obs['Component'] using from_cell/to_cell barcodes for each component in list."""
    df = pd.read_csv(nest_csv_path)
    adata.obs['Component'] = 'Other'
    for comp in components:
        comp_num = int(comp) if str(comp).isdigit() else comp
        sub = df[df['component'] == comp_num]
        barcodes = pd.concat([sub['from_cell'], sub['to_cell']]).unique()
        adata.obs.loc[adata.obs.index.isin(barcodes), 'Component'] = str(comp)
    return adata

def export_rank_genes_groups(adata, out_csv_one_vs_rest):
    """Export one-vs-rest Scanpy rank_genes_groups as a tidy table."""
    r = adata.uns['rank_genes_groups']
    groups = list(r['names'].dtype.names)
    records = []
    for g in groups:
        names = r['names'][g]
        pvals = r['pvals'][g]
        pvals_adj = r.get('pvals_adj', r['pvals'])[g]
        lfc = r['logfoldchanges'][g]
        scores = r['scores'][g]
        for rank, (gene, p, pa, l, s) in enumerate(zip(names, pvals, pvals_adj, lfc, scores), start=1):
            records.append({
                'group': g,
                'rank': rank,
                'gene': gene,
                'logfoldchange': l,
                'score': s,
                'pval': p,
                'pval_adj': pa
            })
    tidy = pd.DataFrame.from_records(records)
    tidy.to_csv(out_csv_one_vs_rest, index=False)
    return tidy

def run_pairwise(adata, pairs, out_csv_pairwise):
    """Run pairwise DEG for (group, reference) pairs and export tidy table."""
    all_recs = []
    for group, ref in pairs:
        sc.tl.rank_genes_groups(adata, groupby='Component', groups=[group], reference=ref, method='wilcoxon')
        r = adata.uns['rank_genes_groups']
        names = r['names'][group]
        pvals = r['pvals'][group]
        pvals_adj = r.get('pvals_adj', r['pvals'])[group]
        lfc = r['logfoldchanges'][group]
        scores = r['scores'][group]
        for rank, (gene, p, pa, l, s) in enumerate(zip(names, pvals, pvals_adj, lfc, scores), start=1):
            all_recs.append({
                'group': group,
                'reference': ref,
                'rank': rank,
                'gene': gene,
                'logfoldchange': l,
                'score': s,
                'pval': p,
                'pval_adj': pa
            })
    tidy = pd.DataFrame.from_records(all_recs)
    tidy.to_csv(out_csv_pairwise, index=False)
    return tidy

def plot_top_genes_spatial(adata, group, top_n, output_path, cmap='magma_r', spot_size=100, point_size=1.5):
    """Plot top-N genes for a given group using Scanpy spatial grid plot."""
    r = adata.uns['rank_genes_groups']
    if group not in r['names'].dtype.names:
        raise ValueError(f"Group {group} not found in rank_genes_groups.")
    top_genes = list(r['names'][group][:top_n])
    sc.pl.spatial(
        adata, color=top_genes, cmap=cmap, ncols=5,
        spot_size=spot_size, size=point_size, legend_loc=None, img_key=None, show=False
    )
    plt.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close('all')

def plot_component_highlight(adata, highlight, output_path):
    """Plot a single highlight vs Other map."""
    col = 'Component_highlight'
    adata.obs[col] = np.where(adata.obs['Component'] == str(highlight), str(highlight), 'Other')
    palette = {'Other': 'darkgray', str(highlight): 'blue'}
    sc.pl.spatial(adata, color=col, palette=palette, size=1.5, spot_size=100, img_key=None, show=False)
    plt.savefig(output_path, dpi=400, bbox_inches="tight")
    plt.close('all')

def main():
    parser = argparse.ArgumentParser(description="LUAD component DEG + spatial plotting")
    parser.add_argument("--config", required=True, help="Path to YAML config")
    args = parser.parse_args()

    with open(args.config, "r") as f:
        cfg = yaml.safe_load(f)

    data_folder      = cfg["data_folder"]
    positions_csv    = cfg["positions_csv"]
    nest_output_csv  = cfg["nest_output_csv"]
    pos_fmt          = cfg.get("positions_format", {})
    has_header       = bool(pos_fmt.get("has_header", False))
    barcode_col      = int(pos_fmt.get("barcode_col", 0))
    x_col            = int(pos_fmt.get("x_col", 4))
    y_col            = int(pos_fmt.get("y_col", 5))
    flip_xy          = bool(cfg.get("flip_xy", True))
    components       = [str(x) for x in cfg.get("components", ["5","9","14"])]
    highlight        = str(cfg.get("highlight_component", "14"))
    top_n            = int(cfg.get("top_n_genes", 50))
    spot_size        = int(cfg.get("spot_size", 100))
    point_size       = float(cfg.get("point_size", 1.5))
    cmap             = str(cfg.get("cmap", "magma_r"))
    output_dir       = str(cfg.get("output_dir", "./outputs"))
    pairwise         = cfg.get("pairwise", [["5","9"], ["5","14"], ["9","14"]])

    os.makedirs(output_dir, exist_ok=True)

    # Load 10x MTX and positions
    adata = sc.read_10x_mtx(data_folder, var_names='gene_symbols', make_unique=True)
    pos = load_positions(positions_csv, has_header, barcode_col, x_col, y_col)
    pos = pos.reindex(adata.obs_names)
    xy = pos[["x","y"]].values
    if flip_xy:
        xy = xy[:, [1,0]]
    adata.obsm['spatial'] = xy

    # Tag components
    adata = tag_components_from_nest(adata, nest_output_csv, components)

    # Normalize THEN log1p
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # One-vs-rest DEG across all groups present in adata.obs['Component']
    sc.tl.rank_genes_groups(adata, groupby='Component', method='wilcoxon')
    # Quick summary plot
    sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False, show=False)
    plt.savefig(os.path.join(output_dir, "scanpy_rank_genes_groups.pdf"), bbox_inches="tight")
    plt.close('all')

    one_vs_rest_csv = os.path.join(output_dir, "deg_one_vs_rest.csv")
    export_rank_genes_groups(adata, one_vs_rest_csv)

    # Pairwise
    pairwise_csv = os.path.join(output_dir, "deg_pairwise.csv")
    run_pairwise(adata, pairwise, pairwise_csv)

    # Spatial plots: top-N genes for each requested component
    for comp in components:
        out_png = os.path.join(output_dir, f"spatial_top_genes_{comp}.png")
        try:
            plot_top_genes_spatial(
                adata, group=comp, top_n=top_n, output_path=out_png,
                cmap=cmap, spot_size=spot_size, point_size=point_size
            )
        except Exception as e:
            print(f"[WARN] Could not plot top genes for component {comp}: {e}")

    # Highlight map
    plot_component_highlight(
        adata, highlight=highlight,
        output_path=os.path.join(output_dir, f"component_{highlight}_highlight.png")
    )

    print(f"All done. Outputs in: {output_dir}")

if __name__ == "__main__":
    main()
