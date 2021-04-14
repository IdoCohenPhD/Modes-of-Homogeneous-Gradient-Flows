# Modes of Homogeneous Gradient Flow

Code repository for our version of ["Modes of Homogeneous Gradient Flow"](https://www.researchgate.net/profile/Ido-Cohen-7/publication/347965239_Modes_of_Homogeneous_Gradient_Flows/links/5fea965145851553a00188a3/Modes-of-Homogeneous-Gradient-Flows.pdf) by [Ido Cohen](https://idoc.webgr.technion.ac.il/), Omri Azencot, Pavel Lifshits, [Guy Gilboa](https://guygilboa.net.technion.ac.il/), at Technion - Israel Institute of Technology.

Finding latent structures in data is drawing increasing attention in diverse fields such as image and signal processing, fluid dynamics, and machine learning. 
In this work we examine the problem of finding the main modes of gradient flows. Gradient descent is a fundamental process in optimization where its stochastic version is prominent in training of neural networks. 
Here our aim is to establish a consistent theory for gradient flows $\bm{\psi}_t = P(\bm{\psi})$, where $P$ is a nonlinear homogeneous operator. Our proposed framework stems from analytic solutions of homogeneous flows, previously formalized by Cohen-Gilboa, where the initial condition $\bm{\psi}_0$ admits the nonlinear eigenvalue problem $P(\bm{\psi}_0)=\lambda \bm{\psi}_0 $.
We first present an analytic solution for \ac{DMD} in such cases.
We show an inherent flaw of \ac{DMD}, which is unable to recover the essential dynamics of the flow. It is evident that \ac{DMD} is best suited for homogeneous flows of degree one. We propose an adaptive time sampling scheme and show its dynamics are analogue to homogeneous flows of degree one with a fixed step size. Moreover, we adapt \ac{DMD} to yield a real spectrum, using symmetric matrices.
Our analytic solution of the proposed scheme recovers the dynamics perfectly and yields zero error. We then proceed to show the relation between the orthogonal modes $\{ \phi_i \}$ and their decay profiles under the gradient flow. We formulate Orthogonal Nonlinear Spectral decomposition (\emph{OrthoNS}), which recovers the essential latent structures of the gradient descent process. Definitions for spectrum and filtering are given, and a Parseval-type identity is shown. Experimental results on images, show the resemblance to direct computations of nonlinear spectral decomposition. A significant speedup (by about two orders of magnitude) is achieved for this application using the proposed method. 


<p align="center">
	<img src="https://i.imgur.com/7K9v5M0.png" | height=250>
</p>
TV flow decomposed into nonlinear modes (using time-rescaled-DMD):

<p align="center">
	<img src="https://i.imgur.com/UKDQt6Z.png" | height=140 >
</p>

Comparison of original TV flow vs. Time-Rescaled TV flow:
<p align="center">
	<img src="https://i.imgur.com/6Q5hDU4.gif">
</p>




## Requirements
This code has been implemented using Matlab-2018b

## Data & directory tree

```
code_submission 	# code and data together
├── fast_experiment1D_final.m  		 # Full experiment script for toy example (Three pulses)
├── fast_experiment2D_zebra_final.m  # Full experiment script for harder example (Line from zebra image)
├── proj_tvl2.m          			 # Helper function for ss_freq_tv_evolve
├── ss_freq_tv_evolve.m   			 # Mathematical Engine of TV - evolve TV flow
├── TV_data1D.mat         		     # Data for toy example (three pulse) experiment
├── TV_ZebraLine.mat      			 # Data for zebra experiment
├── zebra_media_gmu.jpg   			 # Image from which the input signal for zebra experiment was taken
├── Additional Data       			 # More Data can be added here
```

## Run algorithm
```bash
# Run toy example experiment
fast_experiment1D_final
```

```bash
# Run zebra row experiment
fast_experiment2D_zebra_final
```
Full computational mode:
```bash
# In order to run either code without relying on pre-saved data in .mat files, please change the loadData flag in line 3 to 0
loadData = 0;
```

## Runtime
Running in full computational mode (without loading data) might change from machine to machine. Results presented for running experiment on a 8-Gen. Core i7 laptop, with 16BG of RAM.

- A full run of the basic toy example experiment takes ~8.5 Minutes
- A full run of the advanced experiment with the row from the zebra image takes ~2 Hours

The above mentioned long times are due to usage of standard method for computing subgradients iteratively, which is the method we compare to.

- All other run modes take less than 1 minute


## Citation
If you find our work useful, please cite our paper:
```bash
@inproceedings{cohen2020Total,
  title={Total-Variation Mode Decomposition},
  author={Cohen, Ido and Berkov, Tom and Gilboa, Guy},
  booktitle={International Conference on Scale Space and Variational Methods in Computer Vision},
  note={To appear.},
  year={2021},
  organization={Springer}
}
```

Feel free to place issues here or contact me via the e-mail in my personal page.
