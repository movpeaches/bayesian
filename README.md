# Bayesian Models of Cognitive Processes Project: instructions on how to run the code

Authors: Ilham El Idrissi, Barbora Lukacova, Violeta Sandu.

All the analysis is in the following file: `bmpc_project_code.Rmd` (steps 3 to 8 of the project).

To run it:
1. **Download** the files mentioned below from this repository plus the fitted models from the following folder, which contains all the rds files: https://drive.google.com/drive/folders/1QSzXIweBvvB9ihXRltc7uVMQrJdNPns7 (for us also worked better installing Google Drive on our desktop).
**Very important:** Do not rename or move any file or folder because the code uses relative paths. 
2. Open `bmpc_project_code.Rmd` from inside that folder and knit it. The Rmd loads the saved fits, so it does not refit anything. The code that produced them is in the Rmd, commented out.

Files needed from GitHub (should put them in the same Google Drive folder for when running the code):
```
bmpc_project_code.Rmd                      all the code
df_50.csv                                  dataset
model1_standardized.stan                   Model 1: relatedness acts on initial memory strength b
model2_standardized.stan                   Model 2: relatedness acts on the half-life h
model1_sensitivity.stan                    same models with the prior SDs as data (step 5)
model2_sensitivity.stan
fit_model1_standardized_final.rds          final fits on the real data (steps 6 to 8)
fit_model2_standardized_final.rds
```
Packages used:  `dplyr`, `tidyr`, `ggplot2`, `ggnewscale`, `bayesplot`, `posterior`, `loo`, `logspline`,
`fabricatr`, `cmdstanr` (with CmdStan) and `bcogsci`.
