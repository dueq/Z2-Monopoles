# Z_2 Monopole Solver

This project implements a numerical solver for a system of nonlinear boundary value problems arising in nonabelian gauge theory. The goal is to compute monopole field configurations by solving for radial profile functions subject to physically motivated boundary conditions. The implementation is based on results published as "Mass Hierarchy of Z_2 Monopoles" (JHEP, 2025)

# Problem Overview

We consider spherically symmetric monopole configurations obtained from embeddings $\{T_1,T_2,T_3\}$ of $su(2)$ into $su(4)$. The vector potential and scalar field read, respectively,

$$
\begin{aligned}
\vec{A}&=v^2 e\frac{1-K(\xi)}{\xi^2}\ \hat{r}\times \vec{T},\\
\phi&=\sum_{b=1}^2\frac{H_b(\xi)}{\xi}\sum_{m=-l_b}^{l_b}\ Y_{l_b}^{m*}(\theta,\varphi)\ket{l_b, m}.\\
\end{aligned}
$$

where $v$ is the vacuum expectation value, $e$ is the coupling constant, $K(\xi)$ and $H_b(\xi)$ are radial profile functions to be determined, $\xi=ver$ is a dimensionless radial coordinate, $Y_{l_b}^m$ are spherical harmonics and $\ket{l_b, m}$, $b=1,2$, $m=-l_b,...,l_b$, are eigenstates of $T_3$.

Minimizing the energy functional leads to a coupled nonlinear system:

$$
\begin{aligned}
\xi^2 K'' &= \sum_{b=1}^2\frac{l_b(l_b+1)}{\rho^2}KH_b^2 + K(K^2-1),\\
\xi^2 H_b''&= l_b(l_b+1)K^2 H_b.\\
\end{aligned}
$$

subject to the boundary conditions

$$K(0)=1,\ \ H_b(0)=0,\ \ K(\xi)\rightarrow 0,\ \ H_b(\xi)\rightarrow (v_b/v)\xi- w_b,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$

Where $\rho^2/2$ is the embedding index, $l_b(l_b+1)$ are the Casimir eigenvalues, $v_b$ is the vacuum expectation value of the $b$-th multiplet and $w_b$ are tail parameters to be determined numerically.



