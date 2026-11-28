# MRI phenotyping

Three scripts cover segmentation, prediction-name mapping and ROI export. PyRadiomics performs feature extraction using the study defaults recorded in `PyRadiomics_Params.yaml`.

- `predict.py`: published four-channel UKBB nnU-Net model inference.
- `convert2original.py`: map predictions back to subject folders using the private conversion map.
- `my_extractvoxel.py`: prepare liver and spleen masks/ROIs for water and in-phase images, retaining the original array and identity-affine export convention.

Requires nnU-Net v1 (study version 1.7.0), compatible PyTorch/CUDA, PyRadiomics 3.1.0, SimpleITK, nibabel, numpy and pandas. Prepare stitched nnU-Net inputs with the [upstream UKBB/GNC tools](https://gitlab.com/turkaykart/ukbb-gnc-abdominal-segmentation), including `dataset.json` and `conversion.pkl`. Four channels are water, opposed-phase, fat and in-phase, respectively.

Set `NNUNET_INPUT_DIR`, `LIVER_MRI_WORKDIR` and `RESULTS_FOLDER` to private absolute input, output and model directories; set `STITCHED_KEY_PREFIX` to the original prefix in `conversion.pkl` and `CUDA_VISIBLE_DEVICES` to the GPU number. Then run from this code directory:

```bash
python3 predict.py --nnunet_folder "$NNUNET_INPUT_DIR" --prediction_folder "$LIVER_MRI_WORKDIR/predictions" --dataset_name ukbb --num_channels 4 --num_threads_preprocessing 12 --num_threads_nifti_save 4
python3 convert2original.py --prediction_folder "$LIVER_MRI_WORKDIR/predictions" --output_folder "$LIVER_MRI_WORKDIR/outputs"
python3 my_extractvoxel.py --increment 1000 --counter 1
pyradiomics "$LIVER_MRI_WORKDIR/radiomics/radiomics_filenames_1.csv" -o "$LIVER_MRI_WORKDIR/liver_features_batch_1.csv" -f csv --jobs 16
```

Repeat the last two steps with increasing `--counter` and distinct output filenames for additional batches. `_1.csv` is the liver input list. Extraction uses the original PyRadiomics default-based command; the YAML documents those settings. Keep all images, conversion maps, feature tables and logs outside the repository. Only code and settings are distributed here.
