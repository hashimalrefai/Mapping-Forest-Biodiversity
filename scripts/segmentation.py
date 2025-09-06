# @author gzemlevskiy17
# @author Dabble-cpu

import os
# if using Apple MPS, fall back to CPU for unsupported ops
os.environ["PYTORCH_ENABLE_MPS_FALLBACK"] = "1"

#Set these environment variables according to env location.
# os.environ['GDAL_DATA'] = "/hpc/group/dataplus/2025-Forest/envs/mapping/share/gdal"
# os.environ['PROJ_LIB'] = "/hpc/group/dataplus/2025-Forest/envs/mapping/share/proj"
os.environ['PROJ_DATA'] = "/hpc/group/dataplus/2025-Forest/Mapping-Forest-Biodiversity-Data-2025/envs/mapping/share/proj"

import numpy as np
import torch
import matplotlib.pyplot as plt
from PIL import Image
import geopandas as gpd
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import rasterio
import rioxarray as rxr
import numpy as np
import matplotlib.pyplot as plt
from affine import Affine
import shapely.geometry
from sam2.build_sam import build_sam2
from sam2.sam2_image_predictor import SAM2ImagePredictor

os.chdir("/hpc/group/dataplus/2025-Forest/Mapping-Forest-Biodiversity-Data-2025/")


#TODO: Clean up: create functions, etc.
# def main():

# select the device for computation
if torch.cuda.is_available():
    device = torch.device("cuda")
elif torch.backends.mps.is_available():
    device = torch.device("mps")
else:
    device = torch.device("cpu")
print(f"using device: {device}")

if device.type == "cuda":
    # use bfloat16 for the entire notebook
    torch.autocast("cuda", dtype=torch.bfloat16).__enter__()
    # turn on tfloat32 for Ampere GPUs (https://pytorch.org/docs/stable/notes/cuda.html#tensorfloat-32-tf32-on-ampere-devices)
    if torch.cuda.get_device_properties(0).major >= 8:
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
elif device.type == "mps":
    print(
        "\nSupport for MPS devices is preliminary. SAM 2 is trained with CUDA and might "
        "give numerically different outputs and sometimes degraded performance on MPS. "
        "See e.g. https://github.com/pytorch/pytorch/issues/84936 for a discussion."
    )

## SAM Initialization
sam2_checkpoint = "/hpc/group/dataplus/2025-Forest/Mapping-Forest-Biodiversity-Data-2025/holder/sam2/checkpoints/sam2.1_hiera_large.pt"
model_cfg = "//hpc/group/dataplus/2025-Forest/Mapping-Forest-Biodiversity-Data-2025/holder/sam2/sam2/configs/sam2.1/sam2.1_hiera_l.yaml"
sam2_model = build_sam2(model_cfg, sam2_checkpoint, device=device)
predictor = SAM2ImagePredictor(sam2_model)

# Import species and plot matching tables.
species = pd.read_csv("data/processed/taxons.csv")['x']
plots = pd.read_csv("data/processed/plots.csv")
csv_df = pd.read_csv("data/external/DF/MLBS_2018.csv")

j = 0

### BIG LOOP!
for plotname, RGB_path in zip(plots["ID"], plots["RGB_path"]):
    print(plotname)
    print(j)
    # testing
    if j==1:
        break
    j += 1
    # Parse shapefile
    gt = gpd.read_file(os.path.join('data/interim/SHP', plotname + ".shp"))
    crs = gt.crs
    extent = gt.total_bounds
    xdiff = extent[2] - extent[0]
    ydiff = extent[3] - extent[1]
    xbuffer = (50 - xdiff)/2
    ybuffer = (50 - ydiff)/2
    #TODO: Get size to be 500x500 instead of 501x501
    # Testing
    # print(xdiff)
    # print(ydiff)

    # print(xbuffer)
    # print(ybuffer)

    crop_xmin = extent[0] - xbuffer
    crop_xmax = extent[2] + xbuffer
    crop_ymin = extent[1] - ybuffer
    crop_ymax = extent[3] + ybuffer

    # Testing
    # print(crop_xmin)
    # print(crop_ymin)
    # print(crop_xmax)
    # print(crop_ymax)


    coords = gt.get_coordinates().to_numpy()


    # Load DeepForest bounding boxes.

    ### Create geometry column from bounding box coordinates
    csv_df['geometry'] = csv_df.apply(lambda row: shapely.geometry.box(row['left'], row['bottom'], row['right'], row['top']), axis=1)
    gdf_boxes = gpd.GeoDataFrame(csv_df, geometry='geometry')

    ### Define crop RGB image bounds as a box. 
    ### These bounds are slightly smaller than the original cropping bounds above so that no boxes are cut off.
    ### After segmentation, the image will be cropped to these bounds.
    crop_geom = shapely.geometry.box(crop_xmin + 5, crop_ymin + 5, crop_xmax - 5, crop_ymax - 5)

    ### Filter through bounding boxes by intersection
    possible_matches_index = list(gdf_boxes.sindex.query(crop_geom, predicate="intersects"))
    filtered_boxes = gdf_boxes.iloc[possible_matches_index]

    # Process RGB file.
    raw = rxr.open_rasterio(RGB_path, masked=True)
    im = raw.transpose("y", "x", "band").astype(np.uint8)

    buffered_im = im.rio.clip_box(
        minx=crop_xmin,
        miny=crop_ymin,
        maxx=crop_xmax,
        maxy=crop_ymax
    )

    # print(buffered_im.shape) #Testing

    transform = buffered_im.rio.transform()

    pixel_coords = [~transform*point for point in coords]

    # Process DeepForest Bounding Boxes
    ## Filter by box score:
    #TODO: actually consider implementing this

    #score_threshold = 0.5
    #filtered_boxes = filtered_boxes[filtered_boxes['score'] >= score_threshold]

    ## Extract bounds from each geometry
    boxes = []
    for geom in filtered_boxes.geometry:
        xmin, ymin, xmax, ymax = geom.bounds
        # For bboxes
        boxes.append([xmin, ymin, xmax, ymax])
    boxes = np.array(boxes)

    ## Convert to pixel coordinates (bboxes)
    pixel_boxes = []
    for box in boxes:
        xmin, ymin = ~transform * (box[0], box[1])
        xmax, ymax = ~transform * (box[2], box[3])
        # Ensure xmin < xmax and ymin < ymax
        ymin_pixel, ymax_pixel = sorted([ymin, ymax])
        xmin_pixel, xmax_pixel = sorted([xmin, xmax])
        pixel_boxes.append([xmin_pixel, ymin_pixel, xmax_pixel, ymax_pixel])
    pixel_boxes = np.array(pixel_boxes)

    ## Extract box centers
    box_centers = []
    for geom in filtered_boxes.geometry:
        xmin, ymin, xmax, ymax = geom.bounds
        xcenter = (xmin + xmax) / 2
        ycenter = (ymin + ymax) / 2
        box_centers.append([xcenter, ycenter])
    box_centers = np.array(box_centers)

    ## Convert to pixel coordinates (bbox centers)
    pixel_centers = []
    for point in box_centers:
        xcenter_pixel, ycenter_pixel = ~transform * (point[0], point[1])
        pixel_centers.append([xcenter_pixel, ycenter_pixel])
    pixel_centers = np.array(pixel_centers)

    # Match input points to boxes for better SAM result.

    ## Records the indices of bboxes
    box_assignments = []
    used_boxes = set()
    pixel_coords = np.array(pixel_coords) # Convert to numpy array
    original_gt_indices = gt.index.tolist() # Store original indices
    indices_to_keep = [] # Store indices of pixel_coords that have a box assignment

    for i, point in enumerate(pixel_coords):
        matches = []

        ### Check which boxes contain the point
        for idx, box in enumerate(pixel_boxes):
            if idx in used_boxes:
                continue 

            if box[0] <= point[0] <= box[2] and box[1] <= point[1] <= box[3]:
                area = (box[2] - box[0]) * (box[3] - box[1])
                matches.append((idx, area))

        if matches:
            ### pick the smallest bbox
            best_idx = min(matches, key=lambda x: x[1])[0]
            box_assignments.append(best_idx)
            used_boxes.add(best_idx)
            indices_to_keep.append(i) ### Keep this pixel_coord
        else:
            box_assignments.append(None)  ### No match


    ## Drop rows from gt where no box was assigned using original indices
    indices_to_drop = [original_gt_indices[i] for i in range(len(original_gt_indices)) if i not in indices_to_keep]
    gt = gt.drop(indices_to_drop).reset_index(drop=True)

    ## Filter pixel_coords to keep only those with box assignments
    pixel_coords = pixel_coords[indices_to_keep]

    ## Remove None assignments from box_assignments
    box_assignments = [assignment for assignment in box_assignments if assignment is not None]

    # Segmentation of Labeled Trees
    # plt.imshow(buffered_im) #testing
    # plt.savefig("figs/buffered_im.png")

    buffered_im_in = buffered_im.values # Just this should work as input - it passes all of the tests in set_image, but errors out. Maybe model is an old version?
    pil_img = Image.fromarray(buffered_im_in, mode='RGB')
    predictor.set_image(pil_img)
    input_label = np.ones(len(pixel_coords))
    # print(len(coords))
    labels = [species[species == gt.taxonID[i]].index[0] + 2 for i in range(len(pixel_coords))]

    # Running SAM
    #TODO: np.zeros
    masks = []
    scores = []
    logits = []

    for i in range(len(pixel_coords)):
        if box_assignments[i] is None:
            continue
        else:
            mask, score, logit = predictor.predict(
                box=np.array([pixel_boxes[box_assignments[i]]]), #TODO: np.array needed here?
                # point_coords=np.array([pixel_coords[i]]),
                point_labels=np.array([input_label[i]]),
                multimask_output=False,
            )

        masks.append(mask[0]*labels[i])
        scores.append(score[0])
        logits.append(logit[0])

    sum = masks[0]

    ## Add labeled masks together
    for i in range(len(masks)):    
        sum = np.where(np.logical_xor(sum, masks[i]), masks[i]+sum, sum)
    
    # plt.imshow(sum) #Testing
    # plt.savefig("figs/sum.png")
    
    # Unknown Tree Segmentation with DeepForest
    df_masks = []

    #TODO: determine correct value for this
    max_area_fraction = 0.5
    max_area = max_area_fraction*np.sum(np.ones((buffered_im_in.shape[0], buffered_im_in.shape[1])))

    # For bounding boxes
    for box in pixel_boxes:
        mask, _, _ = predictor.predict(
            box=np.array([box]),
            multimask_output=False,
        )
        area = np.sum(mask[0])
        if area <= max_area:
            df_masks.append(mask[0])

    ## Add unknown masks together
    df_sum = df_masks[0]


    for i in range(1, len(df_masks)):
        df_sum = np.logical_or(df_sum, df_masks[i])

    sum = np.where(np.logical_and(sum, df_sum), sum, sum + df_sum) # Add unknown masks to labeled masks.
    # print(sum.shape) #testing

    
    # Crop extended image.& downsample

    cropped_im = im.rio.clip_box(
        minx=crop_xmin + 5,
        miny=crop_ymin + 5,
        maxx=crop_xmax - 5,
        maxy=crop_ymax - 5
    )

    cropped_transform = cropped_im.rio.transform()

    x0, y0 = ~transform * (crop_xmin + 5, crop_ymin + 5)  # upper-left
    x1, y1 = ~transform * (crop_xmax - 5, crop_ymax - 5)  # lower-right

    x_start, x_end = int(min(x0, x1)), int(max(x0, x1))
    y_start, y_end = int(min(y0, y1)), int(max(y0, y1))

    #Ends should have +1, but it is ommitted to get from 401x401 to 400x400
    sum = sum[y_start:y_end, x_start:x_end]

    # plt.imshow(sum) #Testing
    # plt.savefig('figs/sum_cropped.png')

    mask_vis = sum
    
    plt.figure(figsize=(10, 10))
    plt.imshow(cropped_im)

    # Overlay the mask with transparency
    plt.imshow(mask_vis, alpha=0.4, cmap='jet')  # 'jet' for multiclass; adjust the alpha as needed
    plt.axis('off')
    plt.show()

    # plt.savefig('figs/sum_overlayed_a_0.4.png') # testing
    # plt.close()

    # print(sum.shape) #testing
    sum = sum[::10, ::10]

    # plt.imshow(sum) #Testing
    # plt.savefig('figs/sum_downsampled.png')

    # print(sum.shape) #Testing
    downsampled_transform = cropped_transform * Affine.scale(10, 10)

    # Write to GeoTIFF
    profile = {
        'driver': 'GTiff',
        'height': sum.shape[0],
        'width': sum.shape[1],
        'count': 1,
        'dtype': sum.dtype,
        'crs': crs,
        'transform': downsampled_transform
    }

    with rasterio.open(os.path.join('processed/segs', plotname + '.tif'), 'w', **profile) as dst:
        dst.write(sum, 1)