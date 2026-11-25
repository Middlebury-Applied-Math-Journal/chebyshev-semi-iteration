# The Chebyshev Acceleration of the Jacobi Method for Solving Sparse Linear Systems
## Abstract
When discretizing differential equations, large sparse linear systems tend to arise, which standard, linear, stationary iteration methods (e.g. Jacobi, Gauss-Seidel, SOR) struggle to solve in an efficient manner. In this project, we shall investigate the first- and second-order Chebyshev semi-iteration (SI) methods, more broadly known as the Chebyshev accelerations, as a way to accelerate the Jacobi method, using two-dimensional Model Poisson Problem (MPP) as our application, with an extension to the third-dimensional problem. The main idea is to bound the eigenvalues of a matrix associated with the iterations and construct a polynomial that reduces the error over successive steps. We will derive the formulation for the error-polynomial and observe convergence rates implementing the method in MATLAB.

## Description 
This repository contains all the MATLAB files used in this project and how to use them.

## Required files structure

- `README.md` — this file
- `pdf/` — location for the final PDF paper
- `bio/` — location for bio information and image



## Repository structure 
- `mpp_main_app_2d.mlx`
