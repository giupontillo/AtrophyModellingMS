#!/usr/bin/env python3

import nibabel as nib
import numpy as np

# 1. Load the list
with open('list_lesion.txt', 'r') as f:
    files = [line.strip() for line in f if line.strip()]

num_files = len(files)
first_img = nib.load(files[0])
affine = first_img.affine
header = first_img.header

# Initialize arrays
# aggregate_mean (M) and aggregate_sq_diff (S)
mean = np.zeros(first_img.shape, dtype=np.float64)
sq_diff = np.zeros(first_img.shape, dtype=np.float64)

print(f"Calculating Std Dev for {num_files} files...")

for i, file_path in enumerate(files, start=1):
    data = nib.load(file_path).get_fdata(dtype=np.float64)
    
    # Welford's Update
    old_mean = mean.copy()
    mean += (data - mean) / i
    sq_diff += (data - mean) * (data - old_mean)
    
    if i % 100 == 0:
        print(f"Progress: {i}/{num_files}")

# Final Calculation
# Variance = sq_diff / (n - 1) for sample SD, or / n for population SD
variance = sq_diff / num_files
std_dev = np.sqrt(variance)
std_dev = std_dev * 100

# Save the output
std_img = nib.Nifti1Image(std_dev.astype(np.float32), affine, header)
nib.save(std_img, 'std_lesion_probability.nii.gz')

print("Success! Standard deviation saved to std_lesion_probability.nii.gz")


# 1. Load the list
with open('list_disconnection.txt', 'r') as f:
    files = [line.strip() for line in f if line.strip()]

num_files = len(files)
first_img = nib.load(files[0])
affine = first_img.affine
header = first_img.header

# Initialize arrays
# aggregate_mean (M) and aggregate_sq_diff (S)
mean = np.zeros(first_img.shape, dtype=np.float64)
sq_diff = np.zeros(first_img.shape, dtype=np.float64)

print(f"Calculating Std Dev for {num_files} files...")

for i, file_path in enumerate(files, start=1):
    data = nib.load(file_path).get_fdata(dtype=np.float64)
    
    # Welford's Update
    old_mean = mean.copy()
    mean += (data - mean) / i
    sq_diff += (data - mean) * (data - old_mean)
    
    if i % 100 == 0:
        print(f"Progress: {i}/{num_files}")

# Final Calculation
# Variance = sq_diff / (n - 1) for sample SD, or / n for population SD
variance = sq_diff / num_files
std_dev = np.sqrt(variance)

# Save the output
std_img = nib.Nifti1Image(std_dev.astype(np.float32), affine, header)
nib.save(std_img, 'std_disconnection_probability.nii.gz')

print("Success! Standard deviation saved to std_disconnection_probability.nii.gz")
