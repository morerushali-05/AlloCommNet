# Lightweight Test & Benchmark Data

This directory holds small, subsampled structural and trajectory files used for rapid code verification and unit testing. 

## Storage Policy
* **Included here:** Lightweight reference structures (`.pdb`) and heavily strided mini-trajectories (typically `< 5 MB`, 10–20 frames) used to verify that `allocommnet` modules run without syntax or memory errors.
* **Excluded (Stored Externally):** Full-scale MD trajectories (`.xtc`, `.dcd`, `.trr`) exceed GitHub's file size limits and should be stored in Google Drive or Zenodo and mounted directly into Google Colab during full production runs
