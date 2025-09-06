# @author sophm1025
# @author gzemlevskiy17

import laspy
import numpy as np
from scipy.stats import binned_statistic_2d
from scipy.interpolate import griddata
from scipy.stats import entropy
import pandas as pd
import h5py
import rasterio
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.crs import CRS
from rasterio.transform import xy, from_origin
from rasterio.transform import from_bounds as compute_transform

import os
os.chdir("/hpc/group/dataplus/2025-Forest/Mapping-Forest-Biodiversity-Data-2025/data")

# Functions for KLD band reduction
def get_band_histograms(data, bins=100):
    hist_list = []
    for i in range(data.shape[1]):
        band = data[:, i]
        hist, _ = np.histogram(band, bins=bins, range=(np.nanmin(data), np.nanmax(data)), density=True)
        hist = hist + 1e-10  # avoid zeros
        hist = hist / hist.sum()
        hist_list.append(hist)
    return np.vstack(hist_list)  # shape: (bands, bins)

def get_avg_kld_scores(histograms):
    bands = histograms.shape[0]
    kld_scores = np.zeros(bands)
    #TODO: optimize this loop using hashtable
    for i in range(bands):
        for j in range(bands):
            if i != j:
                kld_scores[i] += entropy(histograms[i], histograms[j])
        kld_scores[i] /= (bands - 1)
    return kld_scores

def select_kld_bands(data, top_n=30):
    hists = get_band_histograms(data)
    scores = get_avg_kld_scores(hists)
    selected = np.argsort(scores)[-top_n:]
    reduced_data = data[:, selected]
    return reduced_data, selected


plots = pd.read_csv("processed/plots.csv")

j = 0 

for plotname, LAZ_path, HSI_path in zip(plots["ID"], plots["LAZ_path"], plots["HSI_path"]):
    print(j)
    if(j != 18):
        j+=1
        continue
    # Plot and view data in segmented/labelled tif file
    labs_path = os.path.join('processed/segs', plotname + ".tif")

    # Open the TIFF and get its bounds
    with rasterio.open(labs_path) as src:
        bounds = src.bounds
        # print(bounds)  # BoundingBox(left, bottom, right, top)
    
    # Example access
    xmin = bounds.left
    ymin = bounds.bottom
    xmax = bounds.right
    ymax = bounds.top
    
    # print("Bounds:", xmin, ymin, xmax, ymax)
    
    # === Load LAZ File ===
    las = laspy.read(LAZ_path)

    x = las.x
    y = las.y
    z = las.z
    classification = las.classification

    # Get CRS from LAZ metadata (if present)
    crs_obj = las.header.parse_crs()
    if crs_obj is not None:
        crs = crs_obj.to_wkt()
    else:
        # print("CRS not present")
        crs = 'EPSG:32617'  # fallback or manual input

    # print(f"Total points: {len(z)}")

    # === Define Bounding Box and Crop Points ===
    crop_mask = (
        (x >= xmin) & (x <= xmax) &
        (y >= ymin) & (y <= ymax)
    )
    
    x_cropped = x[crop_mask]
    y_cropped = y[crop_mask]
    z_cropped = z[crop_mask]
    classification_cropped = classification[crop_mask]
    
    # print(f"Cropped total points: {len(z_cropped)}")

    # === Filter Ground Points (classification == 2) ===
    ground_mask = (classification_cropped == 2)
    x_ground = x_cropped[ground_mask]
    y_ground = y_cropped[ground_mask]
    z_ground = z_cropped[ground_mask]

    # print(f"Ground points found: {len(z_ground)}")

    # === Interpolate Ground Surface (DTM) Over All Points ===
    z_ground_interp = griddata(
        (x_ground, y_ground),
        z_ground,
        (x_cropped, y_cropped),
        method='linear',
        fill_value=np.nanmin(z_ground)  # Conservative fill
    )

    # === Compute Height Above Ground (HAG) ===

    # === Step 5: Compute HAG (Height Above Ground) ===
    hag_cropped = z_cropped - z_ground_interp
    hag_cropped = np.where(np.isnan(hag_cropped), 0, hag_cropped)
    max_reasonable_hag = np.percentile(hag_cropped, 99.5)
    hag_cropped = np.clip(hag_cropped, 0, max_reasonable_hag)

    # print("HAG Stats - min:", np.min(hag_cropped), "max:", np.max(hag_cropped))

    # === Rasterize to CHM (cropped to bounding box) ===

    # === Define Raster Grid Based on Full Dataset Extent ===
    resolution = 1.0  # meters

    x_bins = np.arange(xmin, xmax + resolution, resolution)
    y_bins = np.arange(ymin, ymax + resolution, resolution)

    # === Bin Maximum HAG Per Cell Across Full Dataset ===
    chm_array, _, _, _ = binned_statistic_2d(
        x_cropped, y_cropped, hag_cropped,
        statistic='max',
        bins=[x_bins, y_bins]
    )

    # Replace NaNs (empty cells) with 0
    chm_array = np.nan_to_num(chm_array, nan=0)

    # print("Full CHM shape:", chm_array.shape)

    # === Save Full CHM as GeoTIFF ===
    transform = from_origin(xmin, ymax, resolution, resolution)

    chm_path = os.path.join("interim/CHM", plotname + ".tif")

    with rasterio.open(
        chm_path,
        'w',
        driver='GTiff',
        height=chm_array.shape[0],
        width=chm_array.shape[1],
        count=1,
        dtype='float32',
        crs= crs,
        transform=transform
    ) as dst:
        dst.write(chm_array.astype('float32'), 1)

    # print(f"Full CHM saved as {plotname}.tif")


    # # CONCATNATE CHM AND HYPERSPECTRAL DATA

    # Get hyperspectral data
    # Open NEON hyperspectral file
    h5file = h5py.File(HSI_path, "r")

    # Step into the top-level site group
    site_group = h5file["MLBS"]

    # Explore the contents under "Reflectance"
    # print(list(site_group['Reflectance'].keys()))

    # Get the reflectance data shape
    reflectance_data = site_group['Reflectance']['Reflectance_Data']
    # print("Reflectance data shape:", reflectance_data.shape)

    # Get hyperspectral data
    # Extract data
    reflectance = site_group['Reflectance']['Reflectance_Data'][:]
    # print(reflectance.shape)
    #reflectance = reflectance.transpose(1, 2, 0)

    # Extract map info
    map_info = site_group['Reflectance']['Metadata']['Coordinate_System']['Map_Info'][()]
    map_info = map_info.decode('utf-8').split(',')

    origin_x = float(map_info[3])
    origin_y = float(map_info[4])
    pixel_size_x = float(map_info[5])
    pixel_size_y = float(map_info[6])
    utm_zone = map_info[7]
    # print(utm_zone)


    # Crop the reflectance data to CHM bounds set

    # 1. Build HSI geotransform
    hsi_transform = from_origin(origin_x, origin_y, pixel_size_x, pixel_size_y)

    # 2. Get CHM bounds in the same CRS (assuming UTM zone matches)

    # Open and read bounds
    with rasterio.open(chm_path) as src:
        bounds = src.bounds
        chm_bounds = (bounds.left, bounds.bottom, bounds.right, bounds.top)

    # 3. Compute pixel window for cropping
    window = from_bounds(*chm_bounds, transform=hsi_transform)

    # 4. Convert window to integer slicing indices
    row_off = int(window.row_off)
    col_off = int(window.col_off)
    height = int(window.height)
    width = int(window.width)

    # 5. Crop hyperspectral data
    reflectance_clipped = reflectance[
        row_off : row_off + height,
        col_off : col_off + width,
        :
    ]

    # print("Cropped HSI shape:", reflectance_clipped.shape)

    # Flatten both
    hsi_flat = reflectance_clipped.reshape(-1, 426)
    chm_flat = chm_array.reshape(-1, 1)

    # Build mask BEFORE combining - use the clipped HSI data to create the mask
    # Modified mask condition to be less strict
    mask = np.any(reflectance_clipped > 0, axis=2).flatten() # Assuming values > 0 are valid for HSI in at least one band

    # Apply mask to both
    hsi_valid = hsi_flat[mask]

    # Let's use the mask created from the reflectance_clipped to filter the chm_flat as well
    chm_valid = chm_flat[mask.reshape(chm_array.shape).flatten()] # Reshape mask to CHM shape before flattening

    # print(hsi_flat.shape)
    # print(hsi_valid.shape)

    # Apply KLD band reduction to hsi_values
    num_bands = 150
    hsi_reduced, selected_indices = select_kld_bands(hsi_valid, top_n=num_bands)
    reflectance_reduced = reflectance[:, :, selected_indices]
    reflectance_reduced_clipped = reflectance_clipped[:, :, selected_indices]
    hsi_flat_reduced = hsi_flat[:, selected_indices]
    # print("Selected band indices:", selected_indices)
    # print("Reduced HSI shape:", hsi_reduced.shape)


    # Find scale factor of bands
    scale_factor = 0.0001

    with h5py.File(HSI_path, "r") as f:
        refl = f['MLBS']['Reflectance']['Reflectance_Data']
        if 'scale_factor' in refl.attrs:
            scale_factor = refl.attrs['scale_factor']
            # print("Scale factor from metadata:", refl.attrs['scale_factor'])
        # else:
            # print("No scale factor found. Defaulting to 0.0001")


    # Create matrix of cancatnated CHM and hyperspectral data

    # Combine only valid pixels
    combined = np.hstack([hsi_reduced, chm_valid])
    # print(combined.shape)

    # Create column names: Band_1, Band_2, ..., CHM
    band_names = [f"Band_{i+1}" for i in range(num_bands)] + ["CHM"]

    df = pd.DataFrame(combined, columns=band_names)


    # Scale the band columns

    # Select all columns that start with "band_"
    band_cols = [col for col in df.columns if col.startswith("Band_")]

    # print(band_cols[:5])     # ['band_1', 'band_2', ...]
    # print(len(band_cols))

    # Apply scaling: divide by 10,000 (or use correct scale factor)
    df[band_cols] = df[band_cols] * scale_factor

    # print(df.head())


    # Store the matrix as a tif file

    # Environment setup

    # Reconstruct shape
    H, W, B = reflectance_reduced_clipped.shape  # Spatial shape from clipped HSI

    # Rebuild full-size raster using CHM values (fill with NaN or 0)
    chm_raster = np.full((H * W,), np.nan)
    # Need to re-apply the mask based on the clipped HSI shape
    mask_clipped = np.any(reflectance_clipped > 0, axis=2).flatten()
    chm_raster[mask_clipped] = df["CHM"].values
    chm_raster = chm_raster.reshape((H, W))

    # Calculate the transform for the clipped HSI data based on CHM bounds and clipped shape
    clipped_transform = from_origin(
        chm_bounds[0],  # left (X_min)
        chm_bounds[3],  # top (Y_max)
        (chm_bounds[2] - chm_bounds[0]) / W,  # pixel width
        (chm_bounds[3] - chm_bounds[1]) / H   # pixel height
    )

    # Add band parameters
    bands = []

    bands.append("CHM")

    for i in range(num_bands):
        bands.append(f"Band_{i+1}")

    cube = np.full((len(bands), H * W), np.nan)

    # Apply the mask_clipped which corresponds to the shape of the clipped data
    for i, col in enumerate(bands):
        cube[i, mask_clipped] = df[col].values

    cube = cube.reshape((len(bands), H, W))

    hsi_chm_path = os.path.join("processed/finput", plotname + "_original.tif")

    # Write HSI_CHM_stack.tif
    with rasterio.open(
        hsi_chm_path,
        "w",
        driver="GTiff",
        height=H,
        width=W,
        count=len(bands),
        dtype="float32",
        crs=crs,
        transform=clipped_transform, # Use the clipped transform
    ) as dst:
        dst.write(cube.astype("float32"))


    # Confirm file has correct UTM coordinates
    with rasterio.open(hsi_chm_path) as src:
        # print("CRS:", src.crs)
        # print("Transform:", src.transform)   # Affine transform
        # print("Shape:", src.shape)           # (height, width)
        # print("Bounds:", src.bounds)         # (left, bottom, right, top)

        # Get UTM coordinate of the top-left pixel (row 0, col 0)
        x0, y0 = xy(src.transform, 0, 0)
        # print(f"Top-left corner UTM coords: ({x0}, {y0})")

        # Optionally get UTM coordinates of the center of each pixel
        rows, cols = src.height, src.width
        x_all, y_all = xy(src.transform, [0]*cols, list(range(cols)), offset='center')


    # Print tif file with CHM as the parameter
    with rasterio.open(hsi_chm_path) as src:
        # print("Band count:", src.count)

        for i in range(1, 5):  # Example: first 4 bands (note band 1 is now CHM)
            band = src.read(i)
            if not np.isnan(band).all():
                band_min = np.nanmin(band)
                band_max = np.nanmax(band)
                # print(f"Band {i} is all NaNs.")
            # else:
                # print(f"Band {i}: min={band_min:.4f}, max={band_max:.4f}")

        # Read band
        band_num = 1
        band = src.read(band_num)

        # Get spatial bounds
        bounds = src.bounds

        # Plot with UTM coordinates on axes
        plt.figure(figsize=(8, 6))
        plt.imshow(
            band,
            cmap='terrain',
            vmin=np.nanmin(band),  # or 0 if reflectance can't be negative
            vmax=np.nanpercentile(band, 98),  # stretch to ignore outliers
            extent=(bounds.left, bounds.right, bounds.bottom, bounds.top),
            origin='upper'
        )

        # plt.title(band_num)
        # plt.xlabel("Easting (m)")
        # plt.ylabel("Northing (m)")
        # plt.colorbar(label="Scale")
        # plt.grid(True, linestyle=":", color="gray", linewidth=0.5)
        # plt.savefig('chm.png')


    # # Combine Segmented Data (w/ Ground Truth) with Hyperspectral Data

    # Open the GeoTIFF
    with rasterio.open(labs_path) as src:
        label_band = src.read(1)              # Read first band
        transform = src.transform             # Affine transform
        crs = src.crs                         # Coordinate reference system

    # Print some info
    # print("CRS:", crs)
    # print("Transform:", transform)
    # print("Unique values in label band:", np.unique(label_band))

    # Plot with real-world coordinates from transform
    height, width = label_band.shape
    xmin = transform.c
    ymax = transform.f
    xmax = xmin + width * transform.a
    ymin = ymax + height * transform.e

    # plt.figure(figsize=(8, 6))
    # plt.imshow(label_band, cmap='tab20', extent=(xmin, xmax, ymin, ymax))
    # plt.xlabel("Easting")
    # plt.ylabel("Northing")
    # plt.title("Segmentation View (Label Map)")
    # plt.colorbar(label="Class Label")
    # plt.savefig('labels.png')

    # the other intermidary values could come from compression noise or rounding or rendering artifact


    # Find CRS of hsi and confirm it matches labelled/segmented data
    # hsi_chm_path = "input/HSI_CHM_stack.tif"

    with rasterio.open(hsi_chm_path) as src:
        label_band = src.read(1)              # Read first band
        transform = src.transform             # Affine transform
        crs = src.crs                         # Coordinate reference system

    # Print some info
    # print("CRS:", crs)


    output_path = os.path.join('processed/input', plotname + ".tif")

    # Load labels to get bounds
    with rasterio.open(labs_path) as labs_src:
        labs_bounds = labs_src.bounds
        labs_crs = labs_src.crs

    # Open HSI/CHM stack and crop
    with rasterio.open(hsi_chm_path) as hsi_src:
        crop_bounds = labs_bounds
        window = from_bounds(*crop_bounds, transform=hsi_src.transform)

        hsi_cropped = hsi_src.read(window=window)  # (bands, rows, cols)
        cropped_height, cropped_width = hsi_cropped.shape[1], hsi_cropped.shape[2]

        # Compute new transform based on crop bounds and output size
        new_transform = compute_transform(
            crop_bounds[0], crop_bounds[1], crop_bounds[2], crop_bounds[3],
            cropped_width, cropped_height
        )

        # Update profile
        profile = hsi_src.profile.copy()
        profile.update({
            'height': cropped_height,
            'width': cropped_width,
            'transform': new_transform
        })

        # Save cropped HSI
        with rasterio.open(output_path, 'w', **profile) as dst:
            dst.write(hsi_cropped)

    # print("✅ Cropped HSI saved:", output_path)
    with rasterio.open(output_path) as src:
        bounds = src.bounds
        # print("Bounds:")
        # print("Left (X_min):", bounds.left)
        # print("Bottom (Y_min):", bounds.bottom)
        # print("Right (X_max):", bounds.right)
        # print("Top (Y_max):", bounds.top)
