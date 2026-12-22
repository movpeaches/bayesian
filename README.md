# Bayesian Models of Cognitive Processes Project: instructions on how to run the code

Authors: Ilham El Idrissi, Barbora Lukacova, Violeta Sandu.

All the analysis is in the following file: `bmpc_project_code.Rmd` (steps 3 to 8 of the project).

To run it:
1. **Download the whole project folder** (this repository plus the fitted models from the following folder, which contains all the rds files: https://drive.google.com/drive/folders/1QSzXIweBvvB9ihXRltc7uVMQrJdNPns7). **Very important:** Do not rename or move any file or folder because the code uses relative paths. 
2. Open `bmpc_project_code.Rmd` from inside that folder and knit it. The Rmd loads the saved fits, so it does not refit anything. The code that produced them is in the Rmd, commented out.

Packages used:  `dplyr`, `tidyr`, `ggplot2`, `ggnewscale`, `bayesplot`, `posterior`, `loo`, `logspline`,
`fabricatr`, `cmdstanr` (with CmdStan) and `bcogsci`.
