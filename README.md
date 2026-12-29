# yarn

Yarn-level knitted cloth, following Kaldor et al. 2008 [1].

**Status.**

- Done: the initial yarn shape. One yarn, three knit styles (stockinette,
  garter, 2-2 rib), shown in a Polyscope viewer.
- Done: the structure of the simulation. Backward Euler as the minimisation of
  the incremental potential, solved by Newton's method, with the energy as a
  list of terms that can be added to.
- Not done: the energies. Bending and contact are placeholders that return
  zero, so a step is free flight for now. The viewer does not simulate yet.

| Folder | What it holds |
|---|---|
| `solvers/` | a function to minimise, Newton, line search, linear solver |
| `energies/` | one class per energy term (bending, contact: placeholders) |
| `models/` | the yarn: mass matrix and the sum of its energy terms |
| `integrators/` | the incremental potential and the backward Euler step |

## Build

```
cmake -S . -B build
cmake --build build --config Release
```

This gives `knit_viewer` (the viewer), `knit_check` (checks of the yarn shape)
and `sim_check` (checks of the simulation structure).
Needs C++20 and CMake; Eigen and Polyscope are downloaded by CMake.

## Formulation

### Yarn: cubic B-spline, control points are the unknowns

```math
\mathbf{y}(s)=\sum_{k=1}^{m} b_k(s)\,\mathbf{q}_k ,\qquad \mathbf{q}\in\mathbb{R}^{3m}
```

$b_k$ is the cubic B-spline basis of control point $\mathbf{q}_k$. The $m$ control
points give $N=m-3$ segments. Segment $i$ is $\mathbf{y}_i(s)$, $s\in[0,1]$, with
rest length $\ell_i$. The yarn has constant radius $r$.

### Bending energy [1, eq. 4]

```math
E^{\text{bend}}_i = k_{\text{bend}}\,\ell_i\int_0^1 \kappa_i(s)^2\,ds ,\qquad
\kappa_i(s)=\frac{\lVert \mathbf{y}_i'(s)\times\mathbf{y}_i''(s)\rVert}{\lVert \mathbf{y}_i'(s)\rVert^{3}}
```

### Contact energy [1, eq. 7-8]

For every pair of segments with $|i-j|>1$:

```math
E^{\text{contact}}_{(i,j)} = k_{\text{contact}}\,\ell_i\,\ell_j\int_0^1\!\!\int_0^1
f\!\left(\frac{\lVert \mathbf{y}_j(s')-\mathbf{y}_i(s)\rVert}{2r}\right)ds\,ds' ,\qquad
f(d)=\begin{cases}\dfrac{1}{d^2}+d^2-2, & d<1\\[4pt] 0, & \text{otherwise}\end{cases}
```

The energy is zero until two pieces of yarn are closer than one diameter, and
grows without bound as they approach.

### Discretization

- **Space.** The spline is the discretization; there is no extra mesh. Every
  integral above is evaluated with Simpson's rule at 11 fixed points per segment
  [1, sec. 5.1]. The contact integral is only evaluated for pairs of points that
  are close to each other.
- **Mass.** $\mathbf{M}_{kl}=\int_0^N m(s)\,b_k(s)\,b_l(s)\,ds$ with
  $m(s)=m_{\text{unit}}\,\ell_{\lfloor s\rfloor}$.
- **Time.** Backward Euler with step $h$. This differs from the paper, which uses
  an explicit step followed by length constraints.

### Time integration: incremental potential

Each backward Euler step is solved as a minimization:

```math
\mathbf{q}^{n+1}=\arg\min_{\mathbf{q}}\;
\frac{1}{2h^2}\,(\mathbf{q}-\tilde{\mathbf{q}})^{T}\mathbf{M}\,(\mathbf{q}-\tilde{\mathbf{q}})+E(\mathbf{q}),
\qquad
\tilde{\mathbf{q}}=\mathbf{q}^{n}+h\,\mathbf{v}^{n}+h^2\,\mathbf{M}^{-1}\mathbf{f}_{\text{ext}}
```

```math
\mathbf{v}^{n+1}=\frac{\mathbf{q}^{n+1}-\mathbf{q}^{n}}{h},\qquad
E(\mathbf{q})=\sum_i E^{\text{bend}}_i+\sum_{(i,j)}E^{\text{contact}}_{(i,j)}
```

## Reference

[1] Jonathan M. Kaldor, Doug L. James, Steve Marschner. *Simulating Knitted Cloth
at the Yarn Level.* ACM Transactions on Graphics 27(3) (SIGGRAPH 2008), Article 65.
https://doi.org/10.1145/1360612.1360664
