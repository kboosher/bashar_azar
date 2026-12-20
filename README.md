# bashar_azar
Scientific Computing

Student in applied and computational mathematics, focused on numerical
methods, PDEs, optimization and linear algebra. This repository collects my
coursework and projects, implemented in Python (NumPy, SciPy, Matplotlib,
NGSolve).

## Contents

| Folder | Description |
|--------|-------------|
| [`optimization/`](optimization/) | Nonsmooth convex optimization: subgradient method (Polyak step sizes), cutting-plane method and bundle method (QP subproblem solved with CVXOPT), including a convergence comparison |
| [`fem/`](fem/) | Finite element method with NGSolve: weak formulations, convergence studies, quadrilateral elements, and a FitzHugh-Nagumo reaction-diffusion system with rotating spiral waves |
| [`machine_learning/`](machine_learning/) | From-scratch implementations of logistic regression, kNN, cosine similarity, perceptron, SVM, PCA, SVD (with image compression) and dimensionality reduction |
| [`edersee_reservoir/`](edersee_reservoir/) | Optimal control of the Edersee reservoir (modelling camp project) |
| [`radon_transform/`](radon_transform/) | Implementation of the Radon transform |
| [`numerics`](numerics/) | Implementation of ODE schemes, Matrix computations etc. |

## Highlighted projects

### Edersee reservoir optimal control
Optimal operation of the Edersee dam reservoir. The model includes inflow,
evaporation and hydropower dispatch. The problem is solved with SLSQP using a
multi-term cost functional, and the optimality conditions are derived with
Pontryagin's Maximum Principle. The approach is based on physical modelling
and classical optimization rather than machine learning.

### Nonsmooth convex optimization
Python implementations of the subgradient method, cutting-plane method and
bundle method, with convergence plots and a comparison of the algorithms on
the same test problems.

### Reaction-diffusion simulation (FitzHugh-Nagumo)
Finite difference simulation of a FitzHugh-Nagumo reaction-diffusion system
that produces a rotating spiral wave.

### Finite element method with NGSolve
Poisson equation with weak formulation, stiffness matrix assembly and mesh
convergence studies; extension to quadrilateral elements.

## Tools

Python, NumPy, SciPy, Matplotlib, NGSolve, CVXOPT, Jupyter

## Running the notebooks

```bash
git clone https://github.com/YOUR_USERNAME/REPO_NAME.git
cd REPO_NAME
pip install -r requirements.txt
jupyter notebook
```

## Contact

- Email: bashar.azar@student.univaq.com
- LinkedIn: www.linkedin.com/in/bashar-azar-4788b0244
