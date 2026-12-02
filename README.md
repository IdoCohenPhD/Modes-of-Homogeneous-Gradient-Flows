# Modes of Homogeneous Gradient Flows

Code repository for **["Modes of Homogeneous Gradient Flows"](https://doi.org/10.1137/20M1388577)**
by [Ido Cohen](https://idoc.webgr.technion.ac.il/), Omri Azencot, Pavel Lifshits and [Guy Gilboa](https://guygilboa.net.technion.ac.il/),
Technion – Israel Institute of Technology. Published in *SIAM Journal on Imaging Sciences*, 14(3):913–945, 2021.
[Download](https://github.com/IdoCohenPhD/Modes-of-Homogeneous-Gradient-Flows/archive/refs/heads/master.zip)

Finding latent structures in data is drawing increasing attention in diverse fields such as image and signal processing,
fluid dynamics, and machine learning. In this work we examine the problem of finding the main modes of gradient flows.
Gradient descent is a fundamental process in optimization, and its stochastic version is prominent in training neural networks.
Here our aim is to establish a consistent theory for gradient flows $`\psi_t = P(\psi)`$, where $`P`$ is a nonlinear
homogeneous operator. Our proposed framework stems from analytic solutions of homogeneous flows, previously formalized by
Cohen and Gilboa, where the initial condition $`\psi_0`$ admits the nonlinear eigenvalue problem $`P(\psi_0) = \lambda \psi_0`$.

We first present an analytic solution for Dynamic Mode Decomposition (DMD) in such cases. We show an inherent flaw of DMD:
it is unable to recover the essential dynamics of the flow, and it is best suited for homogeneous flows of degree one.
We propose an adaptive time-sampling scheme and show that its dynamics are analogous to homogeneous flows of degree one
with a fixed step size. Moreover, we adapt DMD to yield a real spectrum, using symmetric matrices. Our analytic solution of
the proposed scheme recovers the dynamics perfectly and yields zero error.

We then show the relation between the orthogonal modes $`\{\phi_i\}`$ and their decay profiles under the gradient flow.
We formulate the *Orthogonal Nonlinear Spectral decomposition* (**OrthoNS**), which recovers the essential latent structures
of the gradient descent process. Definitions for spectrum and filtering are given, and a Parseval-type identity is shown.
Experimental results on images show the resemblance to direct computations of nonlinear spectral decomposition.
A significant speedup, of about two orders of magnitude, is achieved for this application using the proposed method.

<p align="center"><img src="images/orthons_zebra.png" width="800" /></p>
<p align="center"><em>OrthoNS of the zebra image with p = 1.01 (Figure 11 of the paper). Top: the p-Laplacian spectral decomposition. Middle: OrthoNS. Bottom: posterior OrthoNS, where neither the operator nor the step size is known.</em></p>

---

## Method

The experiments use the $`p`$-Laplacian flow as the homogeneous operator:

```math
\psi_t = P(\psi) = \Delta_p \psi = \mathrm{div}\left( |\nabla \psi|^{p-2} \nabla \psi \right), \qquad \psi(0) = f .
```

**1. Decay of an eigenfunction.** If $`P(f) = \lambda f`$ with $`\lambda < 0`$, the flow keeps the shape of $`f`$ and only
its amplitude decays:

```math
\psi(t) = a(t)\, f, \qquad a(t) = \bigl(1 + (2-p)\,\lambda\, t\bigr)_+^{\frac{1}{2-p}},
```

so the flow vanishes at the extinction time $`T = -1 / \bigl((2-p)\lambda\bigr)`$.

**2. Adaptive time sampling.** The flow is sampled with the adaptive step

```math
\Delta t_k = -\delta\, \frac{\langle P(\psi_k), \psi_k \rangle}{\lVert P(\psi_k) \rVert^2},
\qquad \psi_{k+1} = \psi_k + \Delta t_k\, P(\psi_k),
```

which makes the sampled dynamics behave like a degree-one homogeneous flow with a fixed step, the setting where DMD works well.

**3. Symmetric DMD.** The snapshots $`\Psi_0 = [\psi_0, \dots, \psi_{K-1}]`$ and $`\Psi_1 = [\psi_1, \dots, \psi_K]`$ are
projected onto the leading $`r`$ left singular vectors $`U_r`$ of $`\Psi_0`$: $`X = U_r^{\top} \Psi_0`$, $`Y = U_r^{\top} \Psi_1`$.
A **symmetric** operator $`A`$ is fitted by solving the Sylvester equation

```math
X X^{\top} A + A\, X X^{\top} = X Y^{\top} + Y X^{\top},
```

so its eigen-decomposition $`A = V D V^{\top}`$ is real and its eigenvectors are orthogonal.

**4. OrthoNS.** The orthogonal modes and their coefficients are

```math
\Phi = U_r V, \qquad c = V^{\top} U_r^{\top} f, \qquad f \approx \sum_{i=1}^{r} c_i \phi_i .
```

Each mode $`c_i \phi_i`$ is assigned the extinction time $`T_i`$ of its decay profile, as in step 1.
The spectrum is the set of pairs $`(T_i, c_i^2)`$, and it satisfies a Parseval-type identity:

```math
\lVert f \rVert^2 \approx \sum_{i=1}^{r} c_i^2 .
```

**5. Filtering.** A filtered image keeps only the modes whose extinction times fall in a band $`\mathcal{B}`$:

```math
f_{\mathcal{B}} = \sum_{i \,:\, T_i \in \mathcal{B}} c_i\, \phi_i .
```

The zebra experiments use the same four bands as the $`p`$-Laplacian spectrum:
$`0\%-1.5\%`$, $`1.5\%-7.5\%`$, $`7.5\%-20\%`$ and $`20\%-100\%`$ of the maximal time.

---

## Requirements

- MATLAB. The code was implemented with MATLAB R2018b.
- Image Processing Toolbox, for `imread`, `imresize`, `rgb2gray` and `psnr`.
- Signal Processing Toolbox, for `resample`, which `mainAdaptiveDecompositionKnownHN2Art.m` uses.

## Data & directory tree

```
Modes-of-Homogeneous-Gradient-Flows
├── mainAdaptiveDecomposition2Art.m        # OrthoNS of the zebra image (p = 1.01), adaptive time step
├── mainAdaptiveDecompositionKnownHN2Art.m # posterior ("blind") OrthoNS: fixed step, resampled to adaptive times
├── mainAdaptiveDecompositionNS2Art.m      # zebra decomposition with a fixed step size
├── mainAdaptiveDenoising2Art.m            # OrthoNS denoising of the noisy zebra image
├── mainEFAdaptive2Art.m                   # adaptive DMD on a p-Laplacian eigenfunction (p = 1.5)
├── mainEFAdaptiveNS2Art.m                 # the same eigenfunction with a non-adaptive (growing) step
├── mainEFAdaptiveFiltering2Art.m          # filtering a noisy eigenfunction
├── pFlowDecayProfile2Art.m                # decay profile a(t) of an eigenfunction under the p-flow
├── pulsePdiffFinal2Art.m                  # 1D pulse experiment
├── pLaplace/                              # discrete p-Laplacian (lapi.m), gradient (grad.m), divergence (div.m)
├── eigenpairs/                            # precomputed p-Laplacian eigenfunctions and eigenvalues (1D and 2D)
├── write_pdf_New.m, write_pdf_New_Image.m # helpers that save figures as PDF
├── images/                                # figures used in this README
└── zebra_media_gmu.jpg                    # test image
```

The 2D eigenfunction used in the `mainEF*` and `pFlowDecayProfile2Art.m` experiments
(`eigenpairs/eigenFun2DNewmann_1_5.mat`, $`p = 1.5`$, Neumann boundary conditions):

<p align="center"><img src="images/eigenfunction_p1.5.png" width="220" /></p>

The eigenpairs were computed numerically with the algorithm of
[Cohen & Gilboa, "Energy dissipating flows for solving nonlinear eigenpair problems"](https://doi.org/10.1016/j.jcp.2018.09.012),
*Journal of Computational Physics* 375 (2018) 1138–1158.

## Run algorithm

Run the scripts from the repository root, so that `./pLaplace`, `./eigenpairs` and the image are found:

```matlab
% OrthoNS of the zebra image
mainAdaptiveDecomposition2Art

% Posterior OrthoNS (operator and step size unknown)
mainAdaptiveDecompositionKnownHN2Art

% Eigenfunction experiments
mainEFAdaptive2Art
pFlowDecayProfile2Art
```

Main parameters, set at the top of each script:

| Parameter | Meaning |
|-----------|---------|
| `p` | Exponent $`p`$ of the $`p`$-Laplacian. |
| `delta` | Scale $`\delta`$ of the adaptive time step. |
| `numItr` | Number of flow iterations (snapshots). |
| `r` | Number of OrthoNS modes, the rank of the SVD truncation. |

Some scripts save their figures as PDF files in the current folder via `write_pdf_New_Image`.
These helpers build the path with a Windows separator (`\`), so on Linux or macOS comment out
those calls or change the separator to `filesep`.

## Citation

If you find our work useful, please cite our paper:

```bibtex
@article{cohen2021modes,
  title   = {Modes of Homogeneous Gradient Flows},
  author  = {Cohen, Ido and Azencot, Omri and Lifshits, Pavel and Gilboa, Guy},
  journal = {SIAM Journal on Imaging Sciences},
  volume  = {14},
  number  = {3},
  pages   = {913--945},
  year    = {2021},
  doi     = {10.1137/20M1388577}
}
```

If you use the precomputed eigenpairs, please also cite:

```bibtex
@article{cohen2018energy,
  title   = {Energy dissipating flows for solving nonlinear eigenpair problems},
  author  = {Cohen, Ido and Gilboa, Guy},
  journal = {Journal of Computational Physics},
  volume  = {375},
  pages   = {1138--1158},
  year    = {2018},
  publisher = {Elsevier}
}
```

Feel free to open issues here or contact me via the e-mail on my personal page.
