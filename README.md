# Z_2 Monopole Solver

This project implements a numerical solver for a system of nonlinear boundary value problems arising in nonabelian gauge theory. The goal is to compute monopole field configurations by solving for radial profile functions subject to physically motivated boundary conditions. The implementation is based on results published as "Mass Hierarchy of Z_2 Monopoles" (JHEP, 2025)

## Problem Overview

To produce a monopole field configuration based on general $su(2)$ embeddings we define generators $\{T_1,T_2,T_3\}$ of $su(2)$ into $su(4)$. The assymptotic monopole fields can then be expressed as $\vec{A}=1/(er)\tan(\theta/2)T_3\hat\varphi$ and $\vert\phi \rangle=\sum_{b=1}^2 v_b\ket{l_b,0}$, where $v_b/v$ are projections of the vacuum state and $\ket{l_b,m}$ eigenstates of $T_3$, summing over some number of multiplets labeled by $b$. A nonsingular gauge transformation turns this Dirac-type monopole into a spherically symmetric asymptotic field configuration. Modulating each field by radial profile functions $K, H_1, H_2$ of $\xi=ver$, their expressions read,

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
\xi^2 \frac{d^2}{d\xi^2}K &= \sum_{b=1}^2\frac{l_b(l_b+1)}{\rho^2}KH_b^2 + K(K^2-1),\\
\xi^2 \frac{d^2}{d\xi^2}H_b &= l_b(l_b+1)K^2 H_b.\\
\end{aligned}
$$

subject to the boundary conditions set by the assymptotic field configuration,

$$K(0)=1,\ \ H_b(0)=0,\ \ K(\xi)\rightarrow 0,\ \ H_b(\xi)\rightarrow (v_b/v)\xi- w_b,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$

Where $\rho^2/2$ is the embedding index, $l_b(l_b+1)$ are the Casimir eigenvalues, $v_b$ is the vacuum expectation value of the $b$-th multiplet and $w_b$ are tail parameters to be determined numerically. This boundary condition ensures that the solution is smooth at the origin and that the vacuum state is recovered at infinity, so the total energy is finite.

There are four classes of $su(2)$ embbedings into $su(4)$, classified by embedding indices 1, 2, 4 and 10, each leading to a different system of equations and a different monopole solution. The following table lists the relevant algebraic results of each $su(2)$ embedding and assymptotic field by index.

| Index $\rho^2/2$ | Vector | Branching Rules   | Vacuum Decomposition $\vert \phi_{\infty}\rangle=(v_1/v)\vert l_1,0\rangle + (v_2/v)\vert l_2,0\rangle$|
|-------|-----|-------------|---------|
| 1 |  $(1,-1,0,0)$ | **10**$\rightarrow$**3**+**2**+**2**+**1**+**1**  | $\sqrt{1/2}\vert 1,0 \rangle + \sqrt{1/2}\vert 0,0 \rangle$ |
| 2 | $(1,-1,1,-1)$ |  **10**$\rightarrow$**3**+**3**+**3**+**1** | $\sqrt{1/2}\vert 1,0 \rangle' + \sqrt{1/2}\vert 1,0 \rangle' '$ |
| 4 |  $(2,0,-2,0)$ |  **10**$\rightarrow$**5**+**3**+**1**+**1**   | $\sqrt{2/3}\vert 2,0 \rangle + \sqrt{1/3}\vert 0,0 \rangle$ |
| 10 | $(3,1,-1,-3)$ | **10**$\rightarrow$**7**+**3**  |$\sqrt{4/5}\vert 3,0 \rangle + \sqrt{1/5}\vert 1,0 \rangle$|

  Embedding vectors determine the image of the Cartan element $T_3$. The *10* of $su(4)$ transforms under each embedded $su(2)$ as a combination of $su(2)$ multiplets summarized by branching rules. Accordingly, the vacuum state decomposes into a specific combination of those multiplets. Since it is always a pair of pure states, the $b$ sum runs over $b=1,2$ in every case.


## Explicit Boundary Value Problems

### Index 1
Substituting the algebraic results from the previous table into the coupled nonlinear system we get, for index 1, $\rho^2/2=1$, $l_1=1,l_2=0$ and $v_1/v=\sqrt{1/2}$, $v_2/v=0$ therefore

$$\begin{aligned}
\xi^2 \frac{d^2}{d\xi^2}K &= KH_1^2 + K(K^2-1),\\
\xi^2 \frac{d^2}{d\xi^2}H_1 &= 2K^2 H_1.\\
\xi^2 \frac{d^2}{d\xi^2}H_2 &= 0.\\
\end{aligned}$$

subject to $$K(0)=1, H_1(0)=H_2(0)=0,$$ $$K(\xi)\rightarrow 0, H_1(\xi)\rightarrow \sqrt{1/2}\xi- w_1, H_2(\xi)\rightarrow \sqrt{1/2}\xi - w_2,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$

### Index 2
Here $\rho^2/2=2$, and $l_1=l_2=1$, so

$$\begin{aligned}
\xi^2 \frac{d^2}{d\xi^2}K &= (1/2)KH_1^2 + (1/2)KH_2^2 + K(K^2-1),\\
\xi^2 \frac{d^2}{d\xi^2}H_1 &= 2K^2 H_1.\\
\xi^2 \frac{d^2}{d\xi^2}H_2&= 2K^2 H_2.\\
\end{aligned}$$

subject to $$K(0)=1, H_1(0)=H_1(0)=0,$$ $$K(\xi)\rightarrow 0, H_1(\xi)\rightarrow \sqrt{1/2}\xi- w_1, H_2(\xi)\rightarrow \sqrt{1/2}\xi- w_2,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$

### Index 4
Now $\rho^2/2=4$, and $l_1=2,l_2=0$ so

$$\begin{aligned}
\xi^2 \frac{d^2}{d\xi^2}K &= (3/4)KH^2  + K(K^2-1),\\
\xi^2 \frac{d^2}{d\xi^2}H_1 &= 6K^2 H_1.\\
\xi^2 \frac{d^2}{d\xi^2}H_2 &= 0.\\
\end{aligned}$$

subject to $$K(0)=1, H_1(0)=H_1(0)=0,$$ $$K(\xi)\rightarrow 0, H_1(\xi)\rightarrow \sqrt{2/3}\xi- w_1, H_2(\xi)\rightarrow \sqrt{1/3}\xi- w_2,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$

### Index 10
Finally for $\rho^2/2=10$, and $l_1=3,l_2=1$ we have

$$\begin{aligned}
\xi^2 \frac{d^2}{d\xi^2}K &= (3/5)KH_1^2 + (1/10)KH_2^2 + K(K^2-1),\\
\xi^2 \frac{d^2}{d\xi^2}H_1 &= 12K^2 H_1.\\
\xi^2 \frac{d^2}{d\xi^2}H_2&= 2K^2 H_2.\\
\end{aligned}$$

subject to $$K(0)=1, H_1(0)=H_1(0)=0,$$ $$K(\xi)\rightarrow 0, H_1(\xi)\rightarrow \sqrt{4/5}\xi- w_1, H_2(\xi)\rightarrow \sqrt{1/5}\xi- w_2,\ \mathrm{\ as\ }\ \xi \rightarrow \infty.$$







