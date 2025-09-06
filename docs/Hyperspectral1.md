# This workflow performs a complete pipeline to

- Generate a Canopy Height Model (CHM) from a classified LiDAR `.laz` file.
- Integrate CHM with hyperspectral reflectance data from NEON `.h5` datasets.
- Perform dimensionality reduction on hyperspectral bands using Kullback-Leibler divergence (KLD).
- Export the combined data as a multiband GeoTIFF aligned in the same spatial reference system.
- View segmentation or ground truth label maps and ensure coordinate system consistency.
- Crop the combined data to labelled segmentation raster.

## CHM Generation from LAZ File

### Input

- `.laz` LiDAR point cloud (classified, colorized).
- Key fields: `x`, `y`, `z`, and `classification`.

### Steps

- Read LAZ File using `laspy`.
- Extract coordinates and classification values.
- Filter ground points (`classification == 2`) to define Digital Terrain - Model (DTM).
- Interpolate ground surface using `scipy.griddata`.
- Compute Height Above Ground (HAG)
- Cap unreasonable values (e.g., top 0.5% outliers).
- Create a 2D raster of max HAG values in each 1m² cell using `binned_statistic_2d`.
- Save the CHM as a GeoTIFF using `rasterio`.

## Read and Align Hyperspectral Data

### Input

- NEON `.h5` hyperspectral reflectance data.

### Steps
- Open the `.h5` file and extract:
- Reflectance_Data`
- Metadata including `Map_Info` (to reconstruct geotransform).
- Read spatial origin and pixel size to reconstruct an affine geotransform.
- Align hyperspectral data to CHM extent:
- Use `from_bounds` to crop the HSI stack to the CHM raster’s bounding box.

## Data Flattening and Masking

### Steps

- Flatten cropped hyperspectral data and CHM.
- Mask out invalid pixels (e.g., all zeros in hyperspectral).
- Store only valid data points for processing.

## Dimensionality Reduction with KLD

Goal: Reduce 426 HSI bands to a smaller, information-rich subset.

### Steps

- Compute histograms for each spectral band.
- Compute average KLD from one band to all others.
- Select top `N` bands (default: 150) with highest average divergence.
- Store reduced-band image cube (`reflectance_reduced_clipped`).

## Combine CHM and HSI Bands

### Steps
 
- Concatenate reduced HSI features with CHM values into a matrix.
- Scale reflectance values using metadata scale factor (e.g., `0.0001`).
- Create a `DataFrame` with band numbers for convenience.

## Export Combined Data as Multi-band GeoTIFF

### Steps

- Reconstruct full raster shape (`H × W × B`) from valid values.
- Build the data cube: first band = CHM, rest = reduced HSI bands.
- Save combined data stack as `data/processed/input/{ID}_original.tif` with correct:
  - CRS
  - Affine transform
  - Band count and dtype

## Validation and Visualization

CRS Check: Ensure `data/processed/input/{ID}_original.tif` and label maps (`data/processed/segs{ID}.tif`) share the same CRS (e.g., `EPSG:32617`).

### Visualizations

- Print value range per band.
- Plot CHM raster with UTM coordinates.
- Display segmentation raster to visualize label distribution.

## Cropping to Match Segmentation

Input: labeled segmentation TIFF file, multiband TIFF combining CHM + selected HSI bands.

Cropping `data/processed/input{ID}_original.tif` to match bounds of a labeled segmentation raster includes:

- Reads segmentation raster bounds.
- Crops hyperspectral raster to same spatial extent.
- Saves as a new file (e.g., `data/processed/input{ID}.tif`).

## Output Files

- `data/interim/CHM/{ID}.tif`: Full rasterized CHM.
- `HSI_CHM_data/processed/input{ID}_original.tif`: Multiband TIFF combining CHM + selected HSI bands.
- `data/processed/input{ID}.tif`: HSI+CHM stack aligned to segmentation raster.

## Key Libraries

- `laspy` for LAZ parsing
- `scipy` for interpolation and KLD
- `rasterio` for raster I/O and geospatial transforms
- `h5py` for HSI reflectance extraction
- `pandas`, `numpy`, `matplotlib` for analysis and visualization

Author: Sophie Mao.
Edited by: Georgiy Zemlevskiy