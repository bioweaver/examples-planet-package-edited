# examples-planet-package-edited
Examples from planet package from Bioconductor. Some modifications were performed.

This repository contains the code for the example provided with the "planet" package from Bioconductor. 
This package is designed to analyze methylation data (epigenetic data).
https://bioconductor.org/packages/release/bioc/vignettes/planet/inst/doc/planet.html

This repository was developed using R version 4.5.1, RStudio version 2025.09.1, and BiocManager version 3.21.
Due to this, a modification was necessary to ensure the predictive model would function correctly,
as the `predictPreeclampsia()` function was not compatible with these versions. 
This modification reorganizes the data using the "MixOmics" package to enable the model to operate.

Additionally, modifications were made to the code for generating the cell composition 
and prediction plots, improving their readability and allowing them to be saved in .png format.

The user must create the output folder.