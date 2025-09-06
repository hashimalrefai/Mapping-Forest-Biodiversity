# Segmentation Workflow

## Input

- SHP files in `data/interim/SHP/`.
- RGB files in `data/raw/RGB/`.
- DeepForest bounding boxes in `data/external/MLBS_2018.csv`.
- Taxonomies in `data/processed/taxons.csv`.
- File matching info from `data/processed/plots.csv`.

## Flow

For each plot in `plots.csv`:

### Prepare Input

- Load shapefile and RGB image.
- Crop RGB image to shapefile bounds and buffer to 50x50m. A larger image buffer will not cut any bounding boxes off, any missed trees will be removed at the end when cropped to 40x40m.
- Filter DF bounding boxes to bounds buffered to 40x40m.

### Segment Labeled Trees

- Match bounding points to boxes with the smallest area.
- If multiple points match, keep only the first one. Delete any points that are not matched.
- Give SAM2 the matched boxes along with the 50x50m RGB image.
- Add generated masks together to get one mask.

### Segment All Trees

- Input filtered bounding boxes into SAM2 and 50x50m RGB image.
- Add generated masks together to get one mask.

### Post-Process & Export

- Add masks for *all* trees to masks for *labeled* trees. If there is an overlap, use the labeled mask.
- Crop the sum to 40x40m.
- Downsample the sum and the transofmr to 1m resolution.
- Write to `data/processed/segs/`.
