
# LUAD Component DEG & Spatial Plot (Reproducible Runner)

This mini-project makes your LUAD component analysis **portable and reproducible**.  
It:
1) loads a 10x Visium matrix (TD1),
2) attaches spatial coordinates from a positions CSV,
3) tags spots by NEST CCC **component membership** (5, 9, 14 by default),
4) runs Scanpy DEG (one-vs-rest and pairwise),
5) saves tidy DEG tables,
6) plots **top genes per component** and **component-highlight spatial maps**.

## Quick Start

```bash
# 1) Create and activate a fresh environment (conda example)
conda create -y -n luad_comp python=3.10
conda activate luad_comp

# 2) Install requirements
pip install -r requirements.txt

# 3) Edit config.yaml to point to your data
#    (paths on your cluster; components to analyze; output folder)

# 4) Run
bash run.sh
# or
python luad_component_analysis.py --config config.yaml
```

## Inputs

- 10x folder (Visium MTX) for LUAD_TD1
- positions CSV (with barcode + x/y; see `config.yaml`)
- NEST CCC output CSV with columns: `component`, `from_cell`, `to_cell`

## Outputs

- `outputs/deg_one_vs_rest.csv` — tidy one-vs-rest DEG table
- `outputs/deg_pairwise.csv` — tidy pairwise DEG table for requested comparisons
- `outputs/spatial_top_genes_{component}.png` — spatial grids for top-N genes
- `outputs/component_{component}_highlight.png` — component highlight map
- `outputs/scanpy_rank_genes_groups.pdf` — quick summary plot

## Notes

- We normalize **then** log1p (Scanpy best practice).
- XY swapping is configurable (`flip_xy: true` in `config.yaml`) to match your original script.
- You can add more components via `components:` in `config.yaml`.

## Reproducibility

- No notebooks; single CLI script.
- All knobs in `config.yaml`.
- Seed set where applicable. Scanpy’s Wilcoxon is deterministic given fixed inputs.

## License

MIT
