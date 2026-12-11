# HPFS cluster scripts

These instructions apply to the cluster copies prepared in this folder. Follow the project instructions for scientific methods and execution. For cluster script headers, use the conventions below.

## Cluster paths

- The current cluster project root is `~/Frailty`. The Git checkout is `~/Frailty/Code`. Datasets are under `~/Frailty/Data` and outputs are under `~/Frailty/Results`.
- At the start of a cluster task, confirm the project path with `normalizePath("~/Frailty", mustWork = TRUE)`. Verify the Git checkout with `system2("git", c("-C", shQuote(path.expand("~/Frailty/Code")), "rev-parse", "--show-toplevel"))`. If the paths cannot be verified, ask Nemo to confirm them before changing files or pulling.
- Keep `HPFS_PROJECT_ROOT` configurable with `path.expand("~/Frailty")` as the default. Build input and output paths from that root.
- Check the destination folder and filename before adding or updating a script. The cluster files `8_compute_fi_without_cancer.R`, `9_classify_cancer_events.R`, and `10_add_baseline_covariates.R` correspond to local bundle steps `09`, `10`, and `11`, respectively. Update the existing cluster file when the names differ. Keep the established matching and joint-model subfolders.

## Running commands on the cluster

- Give Nemo commands that can be pasted directly into the cluster RStudio **R Console**. Use R for setup and script execution, and use `system2("git", ...)` for Git commands.
- When running several scripts, call each complete file in order with `system2(file.path(R.home("bin"), "Rscript"), shQuote(script_path))`. Stop on the first nonzero exit status and name the failing script. For joint modeling, set the intended `JM_PROFILE` in R before launching the script.

## Script conventions

- Keep references to Codex and AI out of cluster scripts, including comments, attribution, messages, and paths.
- Omit the `Date started` and `Date last updated` header fields in new and updated cluster scripts.
- Preserve the requested analysis settings, input and output filenames, and validation checks. If a script path changes, update its active source references and preserve the recorded historical hashes.
- Parse and safely source each changed script. Use model-free checks or temporary fixtures as appropriate, and follow the project's execution rules for production runs.

## Cluster outputs

- Save the main analysis outputs and the files required by downstream scripts. Keep validation checks active and report failures in the R console. Save detailed review diagnostics only when running the corresponding scripts in the local project.
- Use fixed output paths and replace the previous outputs when rerunning the same analysis. Joint-model outputs use `Results/cancer/data/<analysis>/<profile>/latest`, with a site folder before the profile for individual cancers. A failed fit leaves the previous successful outputs in place.
- Keep matched datasets and assignment ledgers in `Data`. Keep Gate G4, run metadata, age-scaling metadata and the individual-site matching status in `Results/cancer/data/matching_diagnostics`. The joint-model scripts read these files as inputs.
- Retain recorded source fingerprints. If matching scripts change, regenerate their outputs before running the joint models.

## GitHub and cluster sync

Use the public [frailty_cancer repository](https://github.com/ZhouNemo/frailty_cancer) for cluster scripts. Keep datasets, analytical results, credentials, and workspace files outside Git commits.

1. When Nemo asks to publish, verify the repository and target branch and check the working tree for unrelated changes. Review and stage the intended scripts by path, then check the staged diff before committing and pushing.
2. After the push, verify on the cluster that the checkout points to `ZhouNemo/frailty_cancer`, is on the intended branch, and has a clean working tree. Pull with `--ff-only`. If the checkout has local changes or the pull cannot fast-forward, report the discrepancy before changing either history or local files.
3. Check the cluster commit and compare it with the published commit.
4. After editing files on GitHub, always give Nemo the exact pull and verification commands for the cluster R Console. Use the cluster checkout path and the branch containing the update, give the expected commit SHA, and state whether the cluster checkout was verified.

After the checkout checks, use these R commands to pull and verify `main`.

```r
checkout <- normalizePath("~/Frailty/Code", mustWork = TRUE)
status <- system2("git", c("-C", shQuote(checkout), "pull", "--ff-only", "origin", "main"))
if (status != 0L) stop("Git pull failed.", call. = FALSE)
system2("git", c("-C", shQuote(checkout), "rev-parse", "HEAD"))
```
