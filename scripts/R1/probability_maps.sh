#!/bin/bash

  # figure lesion probability map
  render --outfile LPM.png --size 6000 4500 \
    --showColourBar --colourBarLocation bottom --colourBarLabelSide bottom-right --colourBarSize 90 --labelSize 150 --performance 3 \
    --scene lightbox --zaxis 2 --zrange 0.15 0.75 --sliceSpacing 0.06 --sliceOverlap 0.0 \
    --displaySpace $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
    --hideCursor --bgColour 0 0 0 --fgColour 1 1 1 \
    $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
      --cmap greyscale --displayRange 0.0 10098.99 \
    mean_lesion_probability.nii.gz \
      --name "Mean Lesion Probability (%)" --alpha 75.0 --cmap fsleyes_hot --displayRange 2.5 75

  # figure disconnection probability map
  render --outfile DPM.png --size 6000 4500 \
    --showColourBar --colourBarLocation bottom --colourBarLabelSide bottom-right --colourBarSize 90 --labelSize 150 --performance 3 \
    --scene lightbox --zaxis 2 --zrange 0.15 0.75 --sliceSpacing 0.06 --sliceOverlap 0.0 \
    --displaySpace $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
    --hideCursor --bgColour 0 0 0 --fgColour 1 1 1 \
    $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
      --cmap greyscale --displayRange 0.0 10098.99 \
    mean_disconnection_probability.nii.gz \
      --name "Mean Disconnection Probability (%)" --alpha 75.0 --cmap brain_colours_nih --displayRange 2.5 75

  # figure std lesion probability map
  render --outfile std_LPM.png --size 6000 4500 \
    --showColourBar --colourBarLocation bottom --colourBarLabelSide bottom-right --colourBarSize 90 --labelSize 150 --performance 3 \
    --scene lightbox --zaxis 2 --zrange 0.15 0.75 --sliceSpacing 0.06 --sliceOverlap 0.0 \
    --displaySpace $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
    --hideCursor --bgColour 0 0 0 --fgColour 1 1 1 \
    $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
      --cmap greyscale --displayRange 0.0 10098.99 \
    std_lesion_probability.nii.gz \
      --name "SD Lesion Probability (%)" --alpha 75.0 --cmap brain_colours_nih_fire --displayRange 10 50

  # figure std lesion probability map
  render --outfile std_DPM.png --size 6000 4500 \
    --showColourBar --colourBarLocation bottom --colourBarLabelSide bottom-right --colourBarSize 90 --labelSize 150 --performance 3 \
    --scene lightbox --zaxis 2 --zrange 0.15 0.75 --sliceSpacing 0.06 --sliceOverlap 0.0 \
    --displaySpace $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
    --hideCursor --bgColour 0 0 0 --fgColour 1 1 1 \
    $FSLDIR/data/standard/MNI152_T1_1mm.nii.gz \
      --cmap greyscale --displayRange 0.0 10098.99 \
    std_disconnection_probability.nii.gz \
      --name "SD Disconnection Probability (%)" --alpha 75.0 --cmap brain_colours_nih_fire --displayRange 10 50