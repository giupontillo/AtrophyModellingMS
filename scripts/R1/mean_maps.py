#!/usr/bin/env python3
import nibabel as nib
import numpy as np

# 1. Load the list of files
list_file = 'list_lesion.txt'
with open(list_file, 'r') as f:
    # Read lines and strip whitespace/newlines
    files = [line.strip() for line in f if line.strip()]

num_files = len(files)
print(f"Total files to process: {num_files}")

# 2. Initialize with the first file to get dimensions and affine
first_img = nib.load(files[0])
running_sum = first_img.get_fdata(dtype=np.float64)
affine = first_img.affine
header = first_img.header

# 3. Loop through the rest of the list
for i, file_path in enumerate(files[1:], start=2):
    try:
        img = nib.load(file_path)
        # Add to the sum
        running_sum += img.get_fdata(dtype=np.float64)
        
        if i % 100 == 0:
            print(f"Progress: {i}/{num_files}")
    except Exception as e:
        print(f"Error loading {file_path}: {e}")

# 4. Compute the mean and save
final_mean = running_sum / num_files
final_mean = final_mean*100

# Save as float32 to keep the file size standard
mean_img = nib.Nifti1Image(final_mean.astype(np.float32), affine, header)
nib.save(mean_img, 'mean_lesion_probability.nii.gz')

print("Success! Mean image saved.")

# 1. Load the list of files
list_file = 'list_disconnection.txt'
with open(list_file, 'r') as f:
    # Read lines and strip whitespace/newlines
    files = [line.strip() for line in f if line.strip()]

num_files = len(files)
print(f"Total files to process: {num_files}")

# 2. Initialize with the first file to get dimensions and affine
first_img = nib.load(files[0])
running_sum = first_img.get_fdata(dtype=np.float64)
affine = first_img.affine
header = first_img.header

# 3. Loop through the rest of the list
for i, file_path in enumerate(files[1:], start=2):
    try:
        img = nib.load(file_path)
        # Add to the sum
        running_sum += img.get_fdata(dtype=np.float64)
        
        if i % 100 == 0:
            print(f"Progress: {i}/{num_files}")
    except Exception as e:
        print(f"Error loading {file_path}: {e}")

# 4. Compute the mean and save
final_mean = running_sum / num_files

# Save as float32 to keep the file size standard
mean_img = nib.Nifti1Image(final_mean.astype(np.float32), affine, header)
nib.save(mean_img, 'mean_disconnection_probability.nii.gz')

print("Success! Mean image saved.")