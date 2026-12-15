# The Chebyshev Acceleration of the Jacobi Method for Solving Sparse Linear Systems

**Course:** MATH 0728 Advanced Numerical Analysis

**Author:** Halimatou Dieye

**Environment:** MATLAB (Online or Desktop)

## Abstract
Solving linear systems is a task shared among several fields such as math, science, and engineering. Using direct row reduction or Gaussian elimination to tackle these problems is common, but becomes computationally expensive when linear systems are large and sparse. As a result, we use linear, stationary iteration methods (e.g., Jacobi, Gauss-Seidel, SOR) to address the computational cost by starting with an initial guess to be linearly updated until we reach the true solution within a set tolerance. However, as the system is large, a stationary method may be slow to converge to the true solution, which motivates the need for an acceleration method to improve its convergence. In this project, we investigate the first- and second-order Chebyshev semi-iteration (SI) methods, more broadly known as Chebyshev accelerations, as a way to accelerate the Jacobi method, using two- and three-dimensional Model Poisson Problems (MPP) as our applications. The main idea is to bound the eigenvalues of the iteration matrix and construct a polynomial that reduces the error over successive steps. We will implement code and design experiments in MATLAB to assess changes in convergence due to spatial dimensions, eigenvalues, and mesh-grid refinement of discretized problems.
## Description 
This repository contains all the MATLAB files used in this project.

## Repository structure

- `README.md` — this file
- `article` — location for the final journal article in PDF
- `bio` — location for bio information and image
- `Functions` - location for function files
- `Figures` - figures of results appearing in the article
- `Experiments` - files to run the experiments described in the article



## Attribution and AI Disclosure statement
- Citations: in the journal article, ChatGPT was used to write references in an appropriate citation format.
- LaTeX equations: in the journal article, ChatGPT was used to write align consecutive lines of equations for easier legibility.
- MATLAB: ChatGPT was used to clean up lines of code by suggesting comments, removing unnecessary lines, and adding safety check points. ChatGPT was also used to learn how to use unfamiliar function handles in MATLAB.
- MATLAB: Prof. Michaela Kubacki provided the function files applying the Jacobi method to any linear system, and a separate file encoding the two-dimensional Model Poisson Problem, and Halimatou Dieye derived the three-dimensional case and Chebyshev acceleration methods using these files.
- Nonstationary parameters in MATLAB: I used formulas from
    - Eric Darve, The Chebyshev iteration method, 2026, `https://ericdarve.github.ioNLA/content/chebyshev_acceleration.html`.
    - Martin H. Gutknecht, Stefan Röllin, The Chebyshev iteration revisited, Parallel Computing, Volume 28, Issue 2, 2002, Pages 263-283, ISSN 0167-8191, `https://doi.org/10.1016/S0167-8191(01)00139-9`.
