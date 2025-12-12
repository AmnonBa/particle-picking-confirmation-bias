# particle-picking-confirmation-bias

Code accompanying the paper

> A. Balanov, A. Zabatani, and T. Bendory,  
> **“Structure from Noise: Confirmation Bias in Particle Picking in Structural Biology,”**  
> arXiv:2507.03951 [eess.SP], 2025.  
> Available at: https://arxiv.org/abs/2507.03951

This repository contains MATLAB and Python scripts that reproduce the main synthetic experiments in the paper:
- A pedagogical **“famous physicists”** toy example illustrating confirmation bias in 2D.
- Bias propagation to **3D reconstruction** (cryo-ET–style subtomogram averaging).
- Bias propagation to **2D classification / GMM-EM** (cryo-EM style).
- An experiment with a **deep-learning–based particle picker (Topaz)** on pure-noise micrographs.

The code is organized in the following subdirectories:

- `assets/` – volumetric maps and portrait images used as templates / ground truth.
- `CryoEM/` – 2D particle-picking and 2D classification pipeline (template matching, K-means, GMM-EM, and RELION interface).
- `CryoET/` – 3D template-based picking and 3D reconstruction bias experiment.
- `General/` – toy example with portraits of physicists.
- `Topaz/` – Topaz-based particle picking from pure-noise micrographs.

All paths in the MATLAB scripts assume that `assets/`, `CryoEM/`, `CryoET/`, `General/`, and `Topaz/` are all subfolders of the same repository root.

---

## 1. Repository structure

```text
assets/
  albert-einstein.jpg
  Bohr2.jpg
  Boltzman.jpg
  Curie.jpg
  Dirac.jpg
  emdb_2984.mat
  Feynman.jpg
  Galilleli.jpg
  Maxwell.jpg
  Neuman2.jpg
  Newton3.jpg
  Plank.jpg
  Reimann.jpg
  S80_ribosome.mat

CryoEM/
  PickParticlesByTemplatesMatching.m
  simulate_template_matching_and_2D_classification.m
  createParticlesStarFile.py
  mat2MrcsConversion.py
  particles.star
  Guide for running RELION as part of template matching.docx
  Guide for running RELION as part of template matching.pdf

CryoET/
  CryoETbias.m
  findBest3Dalignment.m

General/
  particlePickingPhysicists.m

Topaz/
  ConfirmationBiasinParticlePicking.py
  readResultsTxt.py
  (and any auxiliary helpers such as readMrcFile.py)


All paths in the MATLAB scripts assume the `assets/` folder is in the same root directory as the `CryoEM`, `CryoET`, and `General` folders (i.e., this repository root).

---

## 2. Requirements

### MATLAB

Most of the simulations are written in MATLAB and require:

- MATLAB R2021a or newer (older versions may also work).
- **Image Processing Toolbox** (for `imresize3`, `imrotate3`, `imshow`, etc.).
- **Statistics and Machine Learning Toolbox** (for `kmeans`, `fitgmdist`).

### Python (optional, for RELION pipeline)

For the CryoEM → RELION interface:

- Python 3.8+  
- `numpy`
- `mrcfile`
- A working installation of **RELION** (not included in this repo).

---

## 3. Cryo-EM: 2D template matching and 2D classification

### 3.1 Main entry point

**Script:** `CryoEM/simulate_template_matching_and_2D_classification.m`

This script:

1. Loads 3D volumes from `assets/emdb_2984.mat` and `assets/S80_ribosome.mat`.
2. Generates random projections of the “true” volume to simulate particles.
3. Embeds them into synthetic micrographs as noisy patches **without overlap**.
4. Runs template-based particle picking using a bank of 2D projection templates.
5. Collects the extracted patches and saves them as unlabeled particles.
6. Runs:
   - K-means clustering on flattened particles.
   - (Optionally) a diagonal-covariance, shared-covariance GMM via `fitgmdist`.
7. Visualizes:
   - Initial templates.
   - K-means centroids.
   - GMM-EM centroids.
   - Class averages from the picked particles.

#### How to run

From MATLAB, in the repository root:

```matlab
cd CryoEM
simulate_template_matching_and_2D_classification
```

Key parameters (near the top of the script):

- `N` – total number of candidate particles / noise patches.
- `maxParticles` – maximum number of selected particles.
- `d` – particle size (pixels).
- `L` – number of templates / classes used in K-means and GMM.
- `treshold` – correlation threshold for template matching.

The script calls:

- `CryoEM/PickParticlesByTemplatesMatching.m` – performs template-based picking on synthetic micrographs.
- Saves picked particles to `unlabeledParticles5.mat` (configurable).
- Optionally, cluster them with `kmeans` and `fitgmdist`.

### 3.2 Particle picking function

**File:** `CryoEM/PickParticlesByTemplatesMatching.m`

- Inputs:
  - `micrographs` – array of size `(nMicrographs, nRows, nCols)`.
  - `templates` – array of size `(nTemplates, d, d)` (normalized templates).
  - `treshold` – correlation threshold.
  - `maxParticles` – maximum number of particles to store.
- Outputs:
  - `extractedParticles` – array `(maxParticles, d, d)` containing the extracted patches.
  - `nParticles` – actual number of particles collected.

Implementation details:

- Computes the correlation map for each template via `filter2` and takes the pixelwise maximum across templates.
- Applies a global threshold on the resulting heatmap.
- Uses a simple **non-overlap** rule: once a region is used, surrounding pixels are blocked by a `permittedOverlap` margin.

---

## 4. Cryo-ET / 3D reconstruction bias experiment

### 4.1 Main script

**Script:** `CryoET/CryoETbias.m`

This script demonstrates bias propagation into 3D reconstruction when:

- Candidate subtomograms are pure noise.
- Particle picking is template-based with a high correlation threshold.
- Reconstruction is performed using a maximum-likelihood style alignment / averaging.

High-level steps:

1. Load 3D volumes from `assets/emdb_2984.mat` and `assets/S80_ribosome.mat`.
2. Normalize volumes and generate a grid of random SO(3) rotations.
3. Build a bank of rotated templates.
4. Generate pure Gaussian noise subtomograms and perform template-MAP picking:
   - Keep subtomograms whose correlation with at least one template exceeds a threshold.
5. Iterate a hard-assignment EM-like scheme:
   - For each extracted volume, estimate its best rotation (MAP over a random SO(3) grid).
   - Rotate and average to update the current volume estimate.
6. Align the reconstructed volume to the true template volume using:

   ```matlab
   [axang, aligned_vol] = findBest3Dalignment(vol_template, vol_estimate);
   ```

7. Inspect visually or via correlation that the reconstruction converges to the **template** used for picking, rather than to zero.

### 4.2 3D alignment helper

**File:** `CryoET/findBest3Dalignment.m`

```matlab
[axang, vol2_rotated] = findBest3Dalignment(vol1, vol2)
```

- Randomly samples a large number of rotations on SO(3) via random quaternions.
- Rotates `vol2` by each candidate rotation using `imrotate3`.
- Computes the Pearson correlation between `vol1(:)` and each rotated `vol2(:)`.
- Returns:
  - `axang` – axis-angle representation `[axis_x, axis_y, axis_z, angle]` of the best rotation.
  - `vol2_rotated` – `vol2` rotated by the best rotation.

---

## 5. Toy example: “picking famous physicists from noise”

**Script:** `General/particlePickingPhysicists.m`

This script provides an intuitive 2D toy example of the same phenomenon:

1. Load 12 grayscale portraits from `assets/`:

   - `albert-einstein.jpg`
   - `Feynman.jpg`
   - `Newton3.jpg`
   - `Bohr2.jpg`
   - `Curie.jpg`
   - `Galilleli.jpg`
   - `Dirac.jpg`
   - `Plank.jpg`
   - `Maxwell.jpg`
   - `Boltzman.jpg`
   - `Neuman2.jpg`
   - `Reimann.jpg`

2. Convert each portrait to lightness (via `rgb2lightness`), resize to a small grid (e.g. `L x L`), subtract mean and normalize to unit Frobenius norm.
3. Treat the normalized portraits as templates.
4. Generate many i.i.d. Gaussian noise images.
5. For each noise image:
   - Compute correlations with all templates.
   - If any correlation exceeds a template-specific threshold, “select” the noise image and record which template triggered the selection.
6. Run K-means and GMM-EM on the selected noise images.
7. Visualize:
   - The original templates.
   - K-means centroids and GMM-EM centroids.
   - Class averages of the selected noise images.

Outcome: the class averages and GMM means visually resemble the original physicist portraits, even though **all input data were pure noise**.

---

## 6. RELION interface (optional)

In `CryoEM/`:

- `createParticlesStarFile.py` – helper script to create a RELION `.star` file from MATLAB-generated particle stacks.
- `mat2MrcsConversion.py` – converts `.mat` particle stacks into `.mrcs` files suitable for RELION.
- `particles.star` – example RELION star file.
- `Guide for running RELION as part of template matching.(docx/pdf)` – written instructions for using the synthetic particles with RELION’s 2D classification / refinement.

These components allow you to:

1. Generate synthetic particles in MATLAB.
2. Convert them to `.mrcs` + `.star`.
3. Run RELION 2D classification or 3D refinement.
4. Observe the same confirmation bias using a standard cryo-EM processing pipeline.

---

## 7. Reproducibility notes

- Randomness: most scripts use unconstrained `randn`/`rand` calls. For exact reproducibility, set the random seed explicitly at the top of each script, e.g.
  ```matlab
  rng(1);         % MATLAB
  ```
  and  
  ```python
  np.random.seed(1)  # Python
  ```

- Performance: some simulations (especially those with `N` up to `1e8` candidate patches) are primarily conceptual and may be very computationally intensive. For quick tests, reduce:
  - `N`, `maxParticles`, and the number of micrographs.
  - The resolution `d` of particles / subtomograms.
  - The number of iterations `TT` in the 3D EM-like loops.

---

## 8. Citation

If you use this code in your work, please cite the associated paper:

```bibtex
@article{Balanov2025StructureNoise,
  title         = {Structure from Noise: Confirmation Bias in Particle Picking in Structural Biology},
  author        = {Balanov, Amnon and Zabatani, Alon and Bendory, Tamir},
  journal       = {arXiv preprint arXiv:2507.03951},
  year          = {2025},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SP},
  doi           = {10.48550/arXiv.2507.03951}
}
```

---

## 9. License

This code is intended for research and educational use.  
A formal license (e.g., MIT or BSD) can be added as `LICENSE` in the repository; until then, please contact the authors for questions about redistribution or commercial use.
