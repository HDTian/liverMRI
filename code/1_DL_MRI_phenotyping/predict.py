#!/usr/bin/env python3
# =============================================================================
# Author: Haodong Tian
# Description: Run pretrained nnU-Net segmentation of abdominal MRI. The
#              study uses the four-channel UKBB model with test-time
#              augmentation disabled.
# Inputs: nnU-Net image folder, dataset.json, conversion.pkl, and the local model directory
#         (RESULTS_FOLDER).
# Outputs: Predicted segmentation NIfTI files, copied conversion metadata and a run log.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

# Adapted from the UKBB/GNC abdominal segmentation workflow:
# https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation

## Pipeline overview:
## Step 0: Read arguments and local environment settings.
## Step 1: Locate or obtain the published pretrained model.
## Step 2: Copy the metadata needed for prediction-name mapping.
## Step 3: Run nnU-Net inference.


### Imports -------------------------------------------------------------------
import sys
import os
import shutil
import logging
import zipfile
import argparse
import urllib.request


### Helper function -----------------------------------------------------------

# Construct the log filename under the requested output directory.
def get_log_file(dir_path=None, basename=None):
    (file_name, file_extension) = os.path.splitext(__file__)
    if dir_path is None and basename is None:
        log_file_path = file_name + '_log.txt'
    elif dir_path is not None and basename is None:
        log_file_path = os.path.join(dir_path, os.path.basename(file_name) + '_log.txt')
    elif dir_path is None and basename is not None:
        log_file_path = os.path.join(os.path.dirname(file_name), basename)
    else:
        log_file_path = os.path.join(dir_path, basename)
    return log_file_path


### Segmentation workflow -----------------------------------------------------

def main():
    ## Step 0: Arguments and environment -----------------------------------------
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--nnunet_folder',
        required=True,
        help='nnU-Net input folder prepared by convert2nnunet.py; see README.md for channel naming.',
    )
    parser.add_argument(
        '--prediction_folder',
        required=True,
        help='Folder that contains final predictions',
    )
    parser.add_argument(
        '--dataset_name',
        required=True,
        choices=['ukbb', 'gnc'],
        help='Dataset name is either ukbb or gnc',
    )
    parser.add_argument(
        '--num_channels',
        type=int,
        required=True,
        choices=[1, 4],
        help='Number of channels.',
    )
    parser.add_argument(
        '--num_threads_preprocessing',
        type=int,
        required=True,
        choices=[1, 12],
        help='Number of threads to process. Up to 12',
    )
    parser.add_argument(
        '--num_threads_nifti_save',
        type=int,
        required=True,
        choices=[1, 4],
        help='Number of threads to nifti save.',
    )
    parser.add_argument(
        '--disable_tta',
        type=int,
        required=False,
        default=True,
        help='disable tta.',
    )
    args = parser.parse_args()
    for variable in ('CUDA_VISIBLE_DEVICES', 'RESULTS_FOLDER'):
        if not os.environ.get(variable):
            parser.error('Set ' + variable + ' before running segmentation.')
    # Import nnU-Net after validating its model-directory environment setting.
    import nnunet.inference.predict_simple as ps
    nnunet_folder = os.path.abspath(args.nnunet_folder)
    prediction_folder = os.path.abspath(args.prediction_folder)
    dataset_name = args.dataset_name
    num_channels = args.num_channels
    num_threads_preprocessing = args.num_threads_preprocessing
    num_threads_nifti_save = args.num_threads_nifti_save
    disable_tta = args.disable_tta
    os.makedirs(prediction_folder, exist_ok=True)
    log_file_path = get_log_file(dir_path=prediction_folder)
    logging.basicConfig(
        format='%(asctime)s: %(message)s',
        level=logging.NOTSET,
        handlers=[logging.FileHandler(filename=log_file_path, mode='w', encoding='utf-8'), logging.StreamHandler(sys.stdout)],
    )
    logging.info('Started predict...')
    logging.info('CUDA_VISIBLE_DEVICES: {0}'.format(os.environ['CUDA_VISIBLE_DEVICES']))
    logging.info('RESULTS_FOLDER: {0}'.format(os.environ['RESULTS_FOLDER']))
    logging.info('nnunet_folder: {0}'.format(nnunet_folder))
    logging.info('prediction_folder: {0}'.format(prediction_folder))
    logging.info('dataset_name: {0}'.format(dataset_name))
    logging.info('num_channels: {0}\n'.format(num_channels))
    logging.info('num_threads_preprocessing: {0}\n'.format(num_threads_preprocessing))
    logging.info('num_threads_nifti_save: {0}\n'.format(num_threads_nifti_save))
    if 'CUDA_VISIBLE_DEVICES' not in os.environ:
        raise RuntimeError(
            'The environment variable CUDA_VISIBLE_DEVICES must be set. '
            'This is the GPU number which nnUNet will use for predictions.'
        )
    if 'RESULTS_FOLDER' not in os.environ:
        raise RuntimeError(
            'The environment variable RESULTS_FOLDER must be set. '
            'This is the place where nnUNet will look for the models.'
        )
    os.makedirs(os.environ['RESULTS_FOLDER'], exist_ok=True)

    ## Step 1: Published pretrained model ----------------------------------------
    model = '3d_fullres'
    folds = 'all'
    # Task 501 is the four-channel UKBB model used for this study.
    if dataset_name == 'ukbb' and num_channels == 4:
        task_name = '501'
        retrieval_url = 'https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation/-/raw/main/ukbb_4ch_model.zip?inline=false'
        retrival_name = 'ukbb_4ch_model.zip'
    elif dataset_name == 'ukbb' and num_channels == 1:
        task_name = '502'
        retrieval_url = 'https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation/-/raw/main/ukbb_1ch_model.zip?inline=false'
        retrival_name = 'ukbb_1ch_model.zip'
    elif dataset_name == 'gnc' and num_channels == 4:
        task_name = '503'
        retrieval_url = 'https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation/-/raw/main/gnc_4ch_model.zip?inline=false'
        retrival_name = 'gnc_4ch_model.zip'
    elif dataset_name == 'gnc' and num_channels == 1:
        task_name = '504'
        retrieval_url = 'https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation/-/raw/main/gnc_1ch_model.zip?inline=false'
        retrival_name = 'gnc_1ch_model.zip'

    # Store any downloaded model archive in the local model directory.
    retrival_name = os.path.join(os.environ['RESULTS_FOLDER'], retrival_name)
    model_location = os.path.join(
        os.environ['RESULTS_FOLDER'],
        'nnUNet',
        model,
        'Task{0}_{1}_{2}ch'.format(task_name, dataset_name, num_channels),
        'nnUNetTrainerV2__nnUNetPlansv2.1',
        folds,
        'model_final_checkpoint.model',
    )
    logging.info('model_location: {0}\n'.format(model_location))
    if os.path.isfile(model_location):
        logging.info('model exists at the location...')
    else:
        logging.info('Downloading: [Dataset: {0}, Number_of_Channels:{1}]...'.format(dataset_name, num_channels))
        urllib.request.urlretrieve(retrieval_url, retrival_name)
        zip_ref = zipfile.ZipFile(retrival_name, 'r')
        zip_ref.extractall(os.environ['RESULTS_FOLDER'])
        zip_ref.close()
        logging.info('model is downloaded.')
    os.makedirs(prediction_folder, exist_ok=True)

    ## Step 2: Metadata for mapping predictions back to subject folders ------------
    shutil.copy2(
        os.path.join(nnunet_folder, 'conversion.pkl'),
        os.path.join(prediction_folder, 'conversion.pkl'),
    )
    shutil.copy2(
        os.path.join(nnunet_folder, 'dataset.json'),
        os.path.join(prediction_folder, 'dataset.json'),
    )
    logging.info('dataset.json: {0}'.format(os.path.join(prediction_folder, 'dataset.json')))
    logging.info('conversion.pkl: {0}\n'.format(os.path.join(prediction_folder, 'conversion.pkl')))

    ## Step 3: Run inference ------------------------------------------------------
    # Preserve the study settings: full-resolution 3D model, all folds, no TTA.
    sys.argv = [
        sys.argv[0],
        '--input_folder',
        nnunet_folder,
        '--output_folder',
        prediction_folder,
        '--task_name',
        task_name,
        '--model',
        model,
        '--folds',
        folds,
        '--num_threads_preprocessing',
        str(num_threads_preprocessing),
        '--num_threads_nifti_save',
        str(num_threads_nifti_save),
        '--disable_tta',
    ]
    logging.info('sys.argv: {0}\n'.format(sys.argv))
    ps.main()
    logging.info('Finished predict...')

### Command-line entry point --------------------------------------------------

if __name__ == '__main__':
    main()
