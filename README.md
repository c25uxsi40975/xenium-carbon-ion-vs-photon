# Spatial transcriptome analysis of connective tissue after carbon-ion irradiation and photon irradiation

```text
mouse_analysis/       mouse jejunal samples, 14 sections on two slides (No1, No2)
human_analysis/       human hypopharyngeal samples, 5 sections on one slide (SF1, SF2, Xray_Under, Xray_Late, Cion_Late)
xenium_data_*/        merge-rois-*.ipynb merges the ROI zarrs into integrated/integrated_*.zarr
dystroglycan_image_analysis/  β-dystroglycan-positive area of vessel walls (separate from the Xenium sections)
build_from_geo.ipynb  rebuilds the inputs of the notebooks from the GEO files
export_h5ad.py        script used to write the h5ad files deposited in GEO
figstyle.py           plot settings
```

## Running

The data are in GEO (GSE355955). Put all files of the series and its samples in `geo/` in this repository and run `build_from_geo.ipynb` from the repository root. It writes:

| File | From |
| --- | --- |
| `*_analysis_data/integrated_*_annotated.zarr` | `integrated_*_annotated.h5ad` |
| `*_analysis_data/integrated_*_preprocessed.zarr` | `integrated_*_annotated.h5ad`, without the cell types and other results of 01 |
| `*_analysis/results/00_preprocess_and_cluster/qc_per_cell_before.parquet` | `human_qc_per_cell_before.parquet`, `mouse_qc_per_cell_before.parquet` |
| `mouse_analysis/results/00_preprocess_and_cluster/roi_numbers.csv` | `mouse_roi_numbers.csv` |
| `xenium_data_*/integrated/integrated_*.zarr` | `integrated_*.h5ad` and the files of each sample (images, cell and nucleus outlines, transcripts) |

Notebooks 00 and 01 are kept as a record of how the clusters and cell types were made. Harmony does not always give the same result on a different machine, so rerunning them may not give the same annotation. `integrated_*_annotated.h5ad` in GEO holds the result of 01, so the analysis can be reproduced from 02:

- mouse: 02 to 06 in order (06 also reads the results of 03 and 04)
- human: 02, 03, `Rscript aux_downsample_fibroblast.R`, 04

For `dystroglycan_image_analysis/dystroglycan_violin.ipynb`, download `dystroglycan_measurement_result.csv` from the BioImage Archive (S-BIAD4450) into the same folder. Each row is one ROI (one vessel):

- `group`: SF, C-ion or X-ray
- `roi`: number of the ROI within the group (numbers do not correspond between groups)
- `area_fraction_pct`: β-dystroglycan-positive area as a percentage of the vessel wall area, measured with MIPAR
- `case`, `block`, `field`, `vessel`: where the ROI was measured
- `vessel_wall_area_px`, `positive_area_px`: areas in pixels
- `crop_x`, `crop_y`: crop position in the source image, in pixels
- `source_image`, `recipe_file`: paths of the image and the MIPAR recipe in the BioImage Archive submission
- `note`: remarks on the recipe

The notebook uses only `group` and `area_fraction_pct`.

Notebooks write to `*_analysis_data/` and `results/<notebook>/`. The figure panels are written as PDF and PNG, with file names that start with the panel number (`Ex`: Extended Data):

| Panels | Notebook | Output folder |
| --- | --- | --- |
| 1b–i, 2a–f, Ex1, Ex2 | `mouse_analysis/06_figures.ipynb` | `mouse_analysis/results/06_figures/` |
| 5a–d, Ex3 | `human_analysis/04_figures.ipynb` | `human_analysis/results/04_figures/` |

The β-dystroglycan violin plot and its statistics are written to `dystroglycan_image_analysis/results/dystroglycan_violin/`.

## Environment

Python 3.12 (`requirements.txt`). R 4.4.2 with Seurat 5.5.0, SeuratObject 5.4.0, DropletUtils 1.26.0 and tidyverse 2.0.0.
