# Detailed GitHub upload guide

## A. Prepare the local folder
1. Create one clean folder for upload, for example: `IJMS_code_repository/`.
2. Put all renamed scripts from this bundle into that folder.
3. Add the following repository files before upload:
   - `README.md`
   - `LICENSE`
   - `CITATION.cff`
   - `.gitignore`
   - `sessionInfo.txt` or `sessionInfo.md`
4. Add non-sensitive input manifests if available:
   - target IV manifest
   - metabolite list / pathway mapping
   - mediation pair manifest
   - colocalization pair manifest
5. Remove any API token, email password, local absolute path, or private key from all files.

## B. Create the repository on GitHub (web method)
1. Sign in to GitHub.
2. Click the `+` icon in the upper-right corner and choose `New repository`.
3. Repository name recommendation:
   - `ovarian-cancer-histotype-MR-code`
   - or `IJMS-ovarian-cancer-MR-reproducibility`
4. Choose `Public` if you want the reviewer/editor to access it directly.
5. Initialize with:
   - `README`
   - `.gitignore` (R)
   - `LICENSE`
6. Click `Create repository`.

## C. Upload files in the browser
1. Open the new repository.
2. Click `Add file` -> `Upload files`.
3. Drag all files from your prepared folder into the browser window.
4. Wait for upload to complete.
5. At the bottom, enter a commit message such as:
   - `Initial reproducibility upload for IJMS revision`
6. Click `Commit changes`.

## D. Create a release
1. On the repository page, click `Releases` -> `Create a new release`.
2. Tag recommendation:
   - `v1.0.0-IJMS-revision`
3. Release title example:
   - `IJMS revision reproducibility release`
4. In the release notes, briefly state that the repository contains scripts for:
   - metabolome-wide MR screening
   - pathway enrichment
   - pathway-tracing UVMR/BWMR
   - MVMR template
   - drug-target MR
   - colocalization
   - triangulation
   - mediation/MVMR robustness
5. Publish the release.

## E. What to report in the rebuttal letter
In the response to Reviewer 2, you can state that analysis scripts have been deposited in a public GitHub repository/release and that the repository contains code for all major public-data analyses reported in the manuscript and supplementary materials.

## F. Optional command-line method
If you prefer git locally:
```bash
git init
git add .
git commit -m "Initial reproducibility upload for IJMS revision"
git branch -M main
git remote add origin <your-repo-url>
git push -u origin main
```
