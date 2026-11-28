#!/usr/bin/env python3
# =============================================================================
# Author: Haodong Tian
# Description: Construct liver and spleen masks/ROIs from segmentation
#              predictions and export the image-mask lists used by
#              PyRadiomics.
# Inputs: Mapped predictions, nnU-Net source images and conversion.pkl; local directories
#         are supplied through environment variables.
# Outputs: Organ masks and ROIs in segments/; liver and spleen input CSVs in radiomics/.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Set the source, prediction and output directories.
## Step 1: Load the conversion map and select a subject batch.
## Step 2: Create masks and ROIs for the water and in-phase contrasts.
## Step 3: Export PyRadiomics image-mask lists.


### Imports -------------------------------------------------------------------
import SimpleITK as sitk
import argparse
import numpy as np
import nibabel as nib
import pandas as pd
import pickle
import multiprocessing as mp
import os
from collections import ChainMap
import csv

### Step 0: Local paths and image contrasts -----------------------------------

# This prefix is a lookup key in conversion.pkl; it need not be a local directory.
stitched_dir = os.environ['STITCHED_KEY_PREFIX'].rstrip('/')
nnunet_folder = os.path.abspath(os.environ['NNUNET_INPUT_DIR'])
# Radiomics uses the in-phase and water contrasts only.
stitched_exts = ['inp.nii.gz', 'wat.nii.gz']
work_dir = os.path.abspath(os.environ['LIVER_MRI_WORKDIR'])
directory = os.path.join(work_dir, 'outputs')
segments = os.path.join(work_dir, 'segments')


### Image and mask helper functions -------------------------------------------

# Read the locally prepared conversion map.
def load_pickle(pickle_path):
    with open(pickle_path, 'rb') as f:
        pkl_file = pickle.load(f)
    return pkl_file


# Read image voxels using the same SimpleITK array convention as the study workflow.
def array_from_image(filename):
    sitk_t1 = sitk.ReadImage(filename)
    t1 = sitk.GetArrayFromImage(sitk_t1)
    return t1


# Convert one organ label from the multiclass segmentation into a binary mask.
def segment_one_org(array, org_label=5):

    def map_label(i, org_label=org_label):
        if i == org_label:
            return 1
        else:
            return 0
    vec_map = np.vectorize(map_label)
    updatedArray = vec_map(array)
    print('Number of pixels for label %d: %d' % (org_label, np.sum(updatedArray)))
    return updatedArray


# Resolve the original contrast through the conversion map and local input folder.
def get_orig_image(stitched_dir, subject_id, i, stitched_ext, conversion_map):
    stitched_vol_fn = '/'.join([stitched_dir, subject_id, stitched_ext])
    if stitched_vol_fn in conversion_map:
        nnunet_image = os.path.join(
            nnunet_folder,
            os.path.basename(conversion_map[stitched_vol_fn]),
        )
        orig_image = array_from_image(nnunet_image)
        orig_image = np.array(orig_image)
        return orig_image
    else:
        print(subject_id + 'is missing')
        return None


### ROI construction for one subject ------------------------------------------

def extract_voxel_helper(subject_id, counter, conversion_map):
    print('Subject %s' % subject_id)
    pred_file = directory + '/' + subject_id + '/prd.nii.gz'
    try:
        segment_map = array_from_image(pred_file)
        segment_map = np.array(segment_map)
    except:
        print("didn't work")
        print(subject_id)
        return ({}, {})
    (dict1, dict2) = ({}, {})
    for (i, stitched_ext) in enumerate(stitched_exts):
        try:
            orig_image = get_orig_image(stitched_dir, subject_id, i, stitched_ext, conversion_map)
            if orig_image is None:
                continue
            # The pretrained segmentation labels are 1 for liver and 2 for spleen.
            for org_label in [1, 2]:
                os.makedirs(os.path.join(segments, subject_id), exist_ok=True)
                segment_org = segment_one_org(segment_map, org_label)
                # Retain the original array/identity-affine convention for both mask and ROI.
                segment_org_nifti = nib.Nifti1Image(segment_org, affine=np.eye(4), dtype=float)
                segment_org_path = os.path.join(
                    segments,
                    subject_id,
                    str(org_label) + '_seg_org_' + stitched_ext,
                )
                nib.save(segment_org_nifti, segment_org_path)

                # Zero voxels outside the organ; retain the original intensities inside the mask.
                desired_voxel = np.multiply(segment_org, orig_image)
                final_img = nib.Nifti1Image(desired_voxel, affine=np.eye(4))
                final_img_path = os.path.join(
                    segments,
                    subject_id,
                    str(org_label) + '_' + stitched_ext,
                )
                nib.save(final_img, final_img_path)

                # Each entry records the ROI path, matching mask path and subject identifier.
                if org_label == 1:
                    dict1[str(counter) + stitched_ext] = [final_img_path, segment_org_path, subject_id]
                else:
                    dict2[str(counter) + stitched_ext] = [final_img_path, segment_org_path, subject_id]
        except:
            print(subject_id)
    return (dict1, dict2)


### Batch processing and export -----------------------------------------------

def main():
    ## Step 1: Select the subject batch -------------------------------------------
    # --counter is one-based; --increment is the number of subjects per batch.
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--increment',
        required=True,
        help='how many subjects to process each batch',
    )
    parser.add_argument('--counter', required=True, help='which batch to be processed')
    args = parser.parse_args()
    increment = int(args.increment)
    counter = int(args.counter)
    orig_conversion_map = load_pickle(os.path.join(nnunet_folder, 'conversion.pkl'))
    # Flatten the upstream records into original-image -> nnU-Net-image lookups.
    conversion_map = {}
    for entry in orig_conversion_map:
        entry = entry[0]
        for img_path in entry['img_paths']:
            conversion_map[img_path['orig']] = img_path['nnunet']
    print(len(conversion_map))
    args = []

    # Use subject directories at the first level only, excluding the root folder.
    first_level = next(os.walk(directory))[1]
    subject_ids = sorted([d for d in first_level if d.isdigit() and len(d) == 7])
    start = (counter - 1) * increment
    end = min(counter * increment, len(subject_ids))
    if start >= len(subject_ids):
        print('No subjects to process in this batch.')
        return
    batch = subject_ids[start:end]
    args = [(sid, counter + i, conversion_map) for (i, sid) in enumerate(batch)]

    ## Step 2: Generate organ masks and ROIs ---------------------------------------
    pool = mp.Pool(int(os.environ.get('RADIOMICS_WORKERS', '16')))
    res = pool.starmap(extract_voxel_helper, args)
    pool.close()
    pool.join()
    (dict1_list, dict2_list) = zip(*res)
    dict1 = dict(ChainMap(*list(dict1_list)))
    dict2 = dict(ChainMap(*list(dict2_list)))

    ## Step 3: Export image-mask lists ---------------------------------------------
    # PyRadiomics expects Image and Mask columns; ID is retained for private linkage.
    df1 = pd.DataFrame.from_dict(dict1, orient='index', columns=['Image', 'Mask', 'ID'])
    df2 = pd.DataFrame.from_dict(dict2, orient='index', columns=['Image', 'Mask', 'ID'])
    radiomics_dir = os.path.join(work_dir, 'radiomics')
    os.makedirs(radiomics_dir, exist_ok=True)
    # Suffix 1 denotes liver; suffix 2 denotes spleen.
    df1.to_csv(os.path.join(radiomics_dir, 'radiomics_filenames_1.csv'))
    df2.to_csv(os.path.join(radiomics_dir, 'radiomics_filenames_2.csv'))

### Command-line entry point --------------------------------------------------

if __name__ == '__main__':
    main()
