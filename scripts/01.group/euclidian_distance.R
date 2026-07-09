setwd("/Users/mt/Desktop/MS_science-advances/")
getwd()

datadir <- "/Users/mt/Desktop/MS_science-advances/"

# Load lookup table
LUT <- read.csv(
  file.path(datadir, "atlas-SchaeferSubcortex114Parcels_space-MNI152NLin2009cAsym_res-01_dseg_label_coordinates.csv"),
  header = TRUE
)

# Drop second column (if needed)
LUT <- LUT[, -1]

# Rename columns
colnames(LUT) <- c("region", "R", "A", "S")

# Ensure numeric coordinates
LUT$R <- as.numeric(LUT$R)
LUT$A <- as.numeric(LUT$A)
LUT$S <- as.numeric(LUT$S)

# Create coordinate matrix
coords <- as.matrix(LUT[, c("R", "A", "S")])
rownames(coords) <- LUT$region

# Compute Euclidean distance matrix
ecd <- as.matrix(dist(coords, method = "euclidean"))

# Save result
write.csv(ecd, file = "SchaeferSubcortex114Parcels_ecd.csv")
