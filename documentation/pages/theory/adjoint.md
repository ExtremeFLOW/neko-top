# Adjoint sensitivity analysis {#adjoint}

\tableofcontents

## Adjoint fluid
In `neko`, and by extension `neko-top`, we solve the Navier--Stokes equations

\f[
    {\frac {\partial \mathbf {u} }{\partial t}}
    + (\mathbf {u} \cdot \nabla)\mathbf {u}
    =
    -\nabla p
    +{\frac {1}{Re}}\nabla ^{2}\mathbf {u}
    +  \mathbf{f}, \text{ in } \Omega,\\
    \nabla \cdot \mathbf {u} = 0,  \text{ in } \Omega, 
\f]
where \f$\mathbf {u}(\mathbf{x},t)\f$ denotes the velocity field,
\f$p(\mathbf{x},t)\f$
the pressure field, \f$\mathbf{f}\f$ a forcing term and where \f$Re\f$ denotes
the Reynolds number. 
The governing equations are subjected  boundary conditions on
\f[
    \frac{1}{Re} \nabla \mathbf{u} \cdot \mathbf{n} -p \mathbf{n} = 0, 
    \text{ on } \Gamma_O, \\
    \mathbf{u} = \mathbf{u}_\text{in}, \text{ on } \Gamma_D, \\
\f]
where \f$\Gamma_N\f$ and \f$\Gamma_D\f$ denote outflow and dirichlet boundaries
respectively.

A common formulation of the adjoint Navier-Stokes
equations reads

\f[
    {-\frac {\partial \mathbf {u}^\dagger }{\partial t}}
    + (\nabla \mathbf {u})^T \mathbf {u}^\dagger
    - (\mathbf {u} \cdot \nabla) \mathbf {u}^\dagger
    =
    -\nabla p^\dagger
    +{\frac {1}{Re}}\nabla ^{2}\mathbf {u}^\dagger
    +  \mathbf{f}^\dagger, \\
    \nabla \cdot \mathbf {u} ^\dagger= 0,
\f]

where
where \f$\mathbf {u}^\dagger(\mathbf{x},t)\f$ denotes the adjoint velocity field,
\f$p^\dagger(\mathbf{x},t)\f$ the adjoint pressure field and \f$\mathbf{f}^\dagger\f$
denoting a forcing term applied to the adjoint system which generally arises
as a consequence of objective functions being evaluated.

The corresponding boundary conditions generally read

\f[
    \frac{1}{Re} \nabla \mathbf{u}^\dagger \cdot \mathbf{n} 
    -p^\dagger \mathbf{n}
    + (\mathbf{u} \cdot \mathbf{n}) \mathbf{u}^\dagger = \mathbf{0}
    \text{ on } \Gamma_N, \\
    \mathbf{u} = \mathbf{0}, \text{ on } \Gamma_D. \\
\f]

The spectral element method which underpins `neko` solves
the above system of equations using the weak formulation, which has important
implications when solving the adjoint system. Primarily, when deriving the
adjoint system in strong form, one introduces additional boundary terms on
Neumann boundaries, and more importantly, one applies the divergence free
condition strongly.

An alternative to the above adjoint system is to remain in weak form and not
integrate the convective term by parts, resulting in no additional boundary
terms, and more importantly, no pointwise application of the divergence free
condition.

This alternative system is what is implemented in `neko-top`, which reads (in
weak form),

\f[
    -\int_\Omega \mathbf{v}\cdot {\frac {\partial \mathbf {u}^\dagger }
    {\partial t}}
    + \int_\Omega \mathbf{v}\cdot (\nabla \mathbf {u})^T \mathbf {u}^\dagger
    + \int_\Omega \nabla \mathbf{v}\cdot  (\mathbf {u} \otimes \mathbf {u}^\dagger )
    =
    -\int_\Omega \mathbf{v}\cdot \nabla p^\dagger
    +{\frac {1}{Re}}\int_\Omega \nabla \mathbf{v}\cdot \nabla \mathbf {u}^\dagger
    + \int_\Omega \mathbf{v}\cdot  \mathbf{f}^\dagger, \\
    \int_\Omega q  \nabla \cdot \mathbf {u} ^\dagger= 0,
\f]
where \f$\mathbf {v}\f$ is a test function.

\warning The density must be uniform in space. Like `Neko`'s fluid step, the
adjoint step multiplies its explicit terms by the density field point by
point, but it takes the time derivative and the pressure solve at the
density of a single point, so with a density that varies in space it is not
the transpose of the forward step and the sensitivities are wrong. A
density set in the case file (`rho`, or `Re`) is uniform. The density is
checked over all points when the adjoint is set up, when the forward and the
adjoint runs start, and after every forward time step and every adjoint time
step that calls a user `material_properties` routine, so a density that
varies stops the run with an error, whether a user `material_properties`
routine or another user routine writing the `fluid_rho` field set it. The
check is exact: a user routine must write one value to every point (as
`field_cfill` does), since a density computed point by point can differ by
round-off.

## Adjoint scalar
The adjoint scalar equation takes the following form
\f[
    {\frac {\partial \phi }{\partial t}}
    + (\mathbf {u} \cdot \nabla)\phi
    =
    {\frac {1}{Pe}}\nabla ^{2}\phi
    , \text{ in } \Omega,\\
\f]
where \f$\phi(\mathbf{x},t)\f$ denotes the scalar field,
and where \f$Pe\f$ denotes the Peclet number. In the context of conjugate
heat transfer, the velocity equation is often coupled to the scalar equation
through the Boussinesq approximation for instance, however, in lieu of this
coupling the scalar is often referred to as a "passive scalar" to imply the
one way coupling.

In `neko-top` the adjoint scalar reads (in weak form),
\f[
    -\int_\Omega  \psi\cdot {\frac {\partial \phi^\dagger }
    {\partial t}}
    + \int_\Omega (\nabla \psi \cdot  \mathbf {u})  \phi^\dagger 
    =
    {\frac {1}{Pe}}\int_\Omega \nabla \psi \cdot \nabla \phi^\dagger,\\
\f]
where \f$\phi(\mathbf{x},t)^\dagger\f$ denotes the adjoint scalar field and 
where \f$\psi\f$ is a test function. In addition, the perturbation of the term
\f$(\mathbf {u} \cdot \nabla)\phi\f$ results in an additional term in adjoint
velocity momentum equation, which now reads
\f[
    -\int_\Omega \mathbf{v}\cdot {\frac {\partial \mathbf {u}^\dagger }
    {\partial t}}
    + \int_\Omega \mathbf{v}\cdot (\nabla \mathbf {u})^T \mathbf {u}^\dagger
    + \int_\Omega \nabla \mathbf{v}\cdot  (\mathbf {u} \otimes \mathbf {u}^\dagger )
    \underline{+ \int_\Omega (\mathbf{v}\cdot \nabla \phi ) \phi^\dagger}
    =
    -\int_\Omega \mathbf{v}\cdot \nabla p^\dagger
    +{\frac {1}{Re}}\int_\Omega \nabla \mathbf{v}\cdot \nabla \mathbf {u}^\dagger
    + \int_\Omega \mathbf{v}\cdot  \mathbf{f}^\dagger.
\f]

It can be seen from the above equations that due to the one way coupling between
\f$\mathbf{u}\f$ and \f$\phi\f$, when solving the forward problem one must first
solve for \f$\mathbf{u}\f$ and then solve for \f$\phi\f$. However, in the
adjoint the opposite occurs as the equation for \f$\mathbf{u}^\dagger\f$ depends
on \f$\phi^\dagger\f$, hence in `neko-top` we first solve for the adjoint scalar
and then solve for the adjoint velocity.

The underlined coupling term is the transpose of the linearised advection term
of the primal scalar, so it is dealiased exactly when that advection is: it is
integrated on the over-integration (Gauss-Legendre) points when
`case.numerics.dealias` is `true`, and on the GLL points otherwise. Any other
choice would make the computed sensitivity something other than the gradient of
the objective, so there is no separate switch for this term: the key
`case.adjoint_scalar.dealias_coupling_term`, which used to provide one, has been
removed: the code does not read it, so it has no effect, and the case-file
schema rejects it. With
dealiasing on, the coupling term uses the adjoint fluid's own over-integration
points, \f$\lfloor 3(N+2)/2 \rfloor\f$ per direction for polynomial order
\f$N\f$, and ignores `case.numerics.dealiased_polynomial_order`; it is the
exact transpose only where both quadratures are exact, for example on affine
elements with `dealiased_polynomial_order` at its default.

### Time levels in the unsteady adjoint {#adjoint-scalar-time-levels}

Restoring primal step \f$i\f$ does not give the adjoint step everything at
level \f$i\f$: the forward solver advects the scalar of step \f$i-1\f$ with the
velocity of step \f$i\f$, and advects the scalar of step \f$i\f$ with the
velocity of step \f$i+1\f$, at every advection time order. Transposing both,
the adjoint step after restoring step \f$i\f$ advects the adjoint scalar with
the velocity of step \f$i+1\f$ (kept from before the restore, not the velocity
just restored), and the underlined coupling term above reads the scalar of step
\f$i-1\f$, which the checkpoint keeps as the scalar's first time lag for
exactly this reason (see \ref unsteady_simulation "Unsteady simulations"). The
adjoint fluid extrapolates the coupling term over adjoint steps the same way
the forward solver extrapolates the advection over forward steps, rather than
shifting its level, so the lag is correct at every time order and the term is
the exact transpose of the forward one at a constant time step; Neko-TOP
rejects a variable time step on the unsteady path. The rest of the
accumulated sensitivity is exact under the same condition because of the
\f$n = 0\f$ term of the discrete sensitivity formula in
\ref adjoint-time-integration "Time integration" -- the sample pairing
the run's initial velocity with the adjoint velocity of the first adjoint
step, \f$\mathbf{u}_1^{\dagger}\f$, which is added once the backward loop
ends. The steady adjoint has no state recovery and reads the scalar field
itself rather than a lag.

### Multiple scalars
In the case of using multiple scalar transport equations involving multiple
scalar fields \f$\phi_i(\mathbf{x},t)\f$, the assumption is made that
all scalars are passive, that is, coupled in one way to the velocity, and,
in no way coupled to one another. If this is not the case, additional care
must be taken by the user when deriving their adjoint equations, and will likely
introduce additional coupling terms in the adjoint equations. In lieu of this,
each adjoint equation will take an identical form to that stated above, and
the adjoint velocity momentum equation will contain the summation over all the
additional coupling terms

\f[
    - \int_\Omega \mathbf{v} \cdot \frac{\partial \mathbf{u}^\dagger}{\partial t}
    + \int_\Omega \mathbf{v} \cdot (\nabla \mathbf{u})^T \mathbf{u}^\dagger
    + \int_\Omega \nabla \mathbf{v} \cdot (\mathbf{u} \otimes \mathbf{u}^\dagger)
    + \underline{\sum_i \int_\Omega (\mathbf{v} \cdot \nabla \phi_i) \phi_i^\dagger}
    =
    - \int_\Omega \mathbf{v} \cdot \nabla p^\dagger
    + \frac{1}{Re} \int_\Omega \nabla \mathbf{v} \cdot \nabla \mathbf{u}^\dagger
    + \int_\Omega \mathbf{v} \cdot \mathbf{f}^\dagger.
\f]

\warning The case file currently supports a single scalar with its adjoint
(`case.scalar` and `case.adjoint_scalar`). The array form `case.adjoint_scalars`
is read, but any non-empty array stops the run after the whole initialisation,
because the coupling term is not implemented for multiple scalars. See
\ref adjoint_case_keys.

\note If a given \f$\phi_i(\mathbf{x},t)\f$ is not contained in the
objective, there will be no resulting forcing to drive the adjoint scalar
equation, effectively yielding \f$\phi_i(\mathbf{x},t)^\dagger = \mathbf{0}\f$,
and hence, will in theory have no contribution to the adjoint momentum equation.

## Immersed Boundary Methods
Following a Brinkman style immersed boundary method, the presence of an
immersed object is imposed by the Brinkman forcing term \f$\mathbf{f} = - \chi
    \mathbf{u}\f$, 
    where \f$\chi\f$ is the spatially dependent Brinkman coefficient, satisfying 
\f[
    \chi =
    \begin{cases} 
    0 & \text{in the fluid region,} \\
    \overline{\chi} & \text{in the solid region.}
    \end{cases}
\f]
Considering \f$\overline{\chi}\f$ to be a large value, this discontinuous forcing 
term models a momentum loss in solid region, and thereby simulating porous 
media with very low permeability. It is worth noting that while the Brinkman 
penalization method is rooted in the idea of modelling solid regions as porous
media with vanishing permeability, the  approach proposed by 
[Goldstein](https://doi.org/10.1006/jcph.1993.1081) frames the interaction of
the solid on the fluid as a control problem, where the feedback force is tuned 
to drive the velocity to zero in the solid region.
Regardless of their different motivation, both methods result in a similar 
mathematical structure. More information regarding the mapping of \f$\chi\f$ can
be found in [Mapping cascade](@ref mapping_cascade).

\note In the future we will provide a full adjoint derivation in this section
of the theory guide. This will tie together all aspects from the mapping, to
how these terms arise etc. For now we are simply documenting the equations
being solved.

## Time integration {#adjoint-time-integration}
This section summarizes the discrete adjoint for the pressure-correction
time integration used in `Neko-TOP`. We start from a right-handed Riemann sum
for the objective,
\f[
  F \approx \Delta t \sum_{n=1}^{N} f(\mathbf{u}_n), \qquad
  \mathrm{d}F = \Delta t \sum_{n=1}^{N}
  \int_\Omega \nabla_{\mathbf{u}_n} f(\mathbf{u}_n)\cdot \delta \mathbf{u}_n \, \mathrm{d}\Omega.
\f]

The velocity-pressure splitting currently implemented `Neko` follows that of
[Karniadakis et al. 1991](https://doi.org/10.1016/0021-9991(91)90007-8) and is commonly
referred to as the  \f$ \mathbb{P}_N-\mathbb{P}_N\f$ formulation, whereby
we introduce an intermediate velocity \f$\mathbf{u}_n^{\star}\f$ and write the
forward time step as three sub-problems:
\f[
  \int_\Omega \mathbf{v}_n \cdot \frac{\mathbf{u}_n^{\star}}{\Delta t} \, \mathrm{d}\Omega
  =
  \int_\Omega \mathbf{v}_n \cdot \frac{\mathbf{u}_{n-1}}{\Delta t} \, \mathrm{d}\Omega
  - \int_\Omega \mathbf{v}_n \cdot \mathcal{C}_{\mathbf{u}_{n-1}}\,\mathbf{u}_{n-1} \, \mathrm{d}\Omega
  - \int_\Omega \mathbf{v}_n \cdot \chi\,\mathbf{u}_{n-1} \, \mathrm{d}\Omega,
\f]
\f[
  \int_\Omega \nabla q_n \cdot \nabla p_n \, \mathrm{d}\Omega
  =
  \int_\Omega \nabla q_n \cdot \frac{\mathbf{u}_n^{\star}}{\Delta t} \, \mathrm{d}\Omega
  - \int_\Omega \nabla q_n \cdot \nabla \times (\nabla \times \mathbf{u}_{n-1}) \, \mathrm{d}\Omega,
\f]
\f[
  \int_\Omega \mathbf{w}_n \cdot \frac{\mathbf{u}_n}{\Delta t} \, \mathrm{d}\Omega
  + \int_\Omega \mathbf{w}_n \cdot \mathcal{L}\mathbf{u}_n \, \mathrm{d}\Omega
  =
  \int_\Omega \mathbf{w}_n \cdot \frac{\mathbf{u}_n^{\star}}{\Delta t} \, \mathrm{d}\Omega
  - \int_\Omega \mathbf{w}_n \cdot \nabla p_n \, \mathrm{d}\Omega.
\f]
Here \f$\mathcal{C}_{\mathbf{u}_{n-1}}\f$ denotes the linearized convection
operator about \f$\mathbf{u}_{n-1}\f$, \f$\chi\f$ denotes any explicit linear
operator (e.g. Brinkman), and \f$\mathcal{L}\f$ is the implicit
diffusion/Helmholtz operator.

Perturbing these equations and collecting terms yields a discrete adjoint that
is solved in three steps (backward in time). First, solve for the adjoint
velocity associated with the implicit step,
\f[
  -\int_\Omega \frac{\mathbf{u}_n^{*\dagger}}{\Delta t} \, \mathrm{d}\Omega
  + \int_\Omega \mathcal{L}^\dagger \mathbf{u}_n^{*\dagger} \, \mathrm{d}\Omega
  =
  \int_\Omega \nabla_{\mathbf{u}_n} f(\mathbf{u}_n)\,\Delta t \, \mathrm{d}\Omega
  + \int_\Omega \frac{\mathbf{u}_{n+1}^{\dagger}}{\Delta t} \, \mathrm{d}\Omega
  - \int_\Omega \mathcal{C}^\dagger_{\mathbf{u}_n}\,\mathbf{u}_{n+1}^{\dagger} \, \mathrm{d}\Omega
  - \int_\Omega \chi^\dagger\, \mathbf{u}_{n+1}^{\dagger} \, \mathrm{d}\Omega.
\f]
Second, solve the adjoint pressure equation,
\f[
  \int_\Omega \nabla q_n \cdot \nabla p_n^{\dagger} \, \mathrm{d}\Omega
  =
  \int_\Omega -\mathbf{u}_n^{*\dagger} \cdot \nabla p_n^{\dagger} \, \mathrm{d}\Omega.
\f]
Finally, recover the adjoint velocity associated with the explicit step,
\f[
  \mathbf{u}_n^{\dagger}
  = \mathbf{u}_n^{*\dagger} - \nabla p_n^{\dagger}.
\f]

With these adjoint variables, the discrete gradient contribution associated
with an explicit linear operator \f$\chi\f$ is
\f[
  \mathrm{d}F(\chi,\delta \chi)
  = -\sum_{n=0}^{N} \int_\Omega \delta \chi\,
  \mathbf{u}_{n+1}^{\dagger} \mathbf{u}_n \, \mathrm{d}\Omega,
\f]
where \f$\mathbf{u}_0\f$ is the velocity the forward run started from and
\f$\mathbf{u}_{N+1}^{\dagger} = \mathbf{0}\f$ is the adjoint's zero terminal
condition, so the \f$n = N\f$ term is always zero.

The backward loop that solves the implicit adjoint step, then the adjoint
pressure correction, then forms the projection to recover
\f$\mathbf{u}_n^{\dagger}\f$, runs for \f$n = N, \ldots, 1\f$ and samples
the \f$n\f$ term there, pairing the velocity it has just restored,
\f$\mathbf{u}_n\f$, with the adjoint velocity left over from the previous
iteration, \f$\mathbf{u}_{n+1}^{\dagger}\f$ (the zero terminal condition on
the loop's first iteration). That accounts for \f$n = 1, \ldots, N\f$. The
\f$n = 0\f$ term is sampled once the loop ends, pairing the velocity the
forward run started from, \f$\mathbf{u}_0\f$, with the adjoint velocity the
loop has just produced, \f$\mathbf{u}_1^{\dagger}\f$.

### The curl--curl term {#adjoint-curl-curl}
The forward pressure equation above contains the curl--curl term
\f$-\int_\Omega \nabla q_n \cdot \nabla \times (\nabla \times
\mathbf{u}_{n-1})\,\mathrm{d}\Omega\f$, which `Neko` evaluates on the
extrapolated velocity \f$\mathbf{u}_e\f$ (the same extrapolation as for the
explicit terms). Its adjoint therefore enters the adjoint velocity equation as
an explicit load in the adjoint pressure. In the continuous setting,
\f$\nabla \times \nabla p^\dagger = 0\f$ reduces this load to a boundary
integral. The discrete operators do not satisfy that identity, so a
boundary-only form is not the transpose of what the forward solver computes
and biases the gradient. The implementation
([`adjoint_curl_curl`](@ref adjoint_curl_curl)) instead uses the exact
transpose of the discrete term, which acts on the whole volume.

Before gather-scatter, the forward solver adds to the pressure residual
\f[
  r_{cc}(\mathbf{u}_e) = -\frac{\mu}{\rho}\, G^T M \mathbf{W}, \qquad
  \mathbf{W} = M D_c M D_c\, \mathbf{u}_e,
\f]
where \f$D_c\f$ is the element-local, pointwise curl,
\f$M\mathbf{y} = \bar{B}^{-1}\,\mathrm{gs}(B\mathbf{y})\f$ is the
mass-weighted average applied by `Neko`'s `curl` (with \f$B\f$ the
element-local diagonal mass matrix, \f$\mathrm{gs}\f$ the gather-scatter sum
and \f$\bar{B} = \mathrm{gs}(B)\f$ the assembled mass matrix), and \f$G\f$ is
the weak gradient, \f$G_i p = B D_i p\f$. Because \f$\mathrm{gs}\f$ replaces
every degree of freedom in a shared group by the sum over that group,
\f$M\mathbf{y}\f$ already carries the same value on every copy of a shared
degree of freedom; a second application of \f$M\f$ multiplies that
group-uniform value by the local \f$B\f$, sums it back to \f$\bar{B}\f$ times
the value, then divides by \f$\bar{B}\f$ again, so it returns the input
unchanged. \f$M\f$ is therefore a projection, \f$M^2 = M\f$, and the
\f$M^2\f$ that would otherwise appear where the leading \f$M\f$ of
\f$r_{cc}\f$ meets the leading \f$M\f$ of \f$\mathbf{W}\f$ collapses to a
single \f$M\f$. Since \f$r_{cc}\f$ is linear in \f$\mathbf{u}_e\f$, the
adjoint load is
\f[
  \mathbf{L} = -\Big(\frac{\partial r_{cc}}{\partial \mathbf{u}_e}\Big)^T
  p^\dagger
  = \frac{\mu}{\rho}\, D_c^T M^T D_c^T M^T G\, p^\dagger, \qquad
  M^T\mathbf{y} = B\,\mathrm{gs}(\bar{B}^{-1}\mathbf{y}),
\f]
carrying two \f$M^T\f$ factors rather than the three a term-by-term
transpose of \f$\mathbf{W}\f$ would suggest. It is added to the adjoint
forcing before the forcing is scaled by \f$\rho\f$ and extrapolated in
time with the lagged values, so the adjoint velocity right-hand side
receives \f$\mu\, D_c^T M^T D_c^T M^T G\, p^\dagger\f$, weighted over
the adjoint pressures of the later forward steps exactly as the forward
extrapolation weights \f$\mathbf{u}_e\f$.

\warning A mesh that is not three-dimensional is rejected before the
adjoint fluid is initialised: the curl--curl transpose is exact in three
dimensions only. The forward solver also applies the curl--curl term
through the symmetry-surface term of the pressure residual and through the
rotations at cyclic boundaries; neither transpose is implemented, so a
`symmetry` velocity boundary condition in either
`case.fluid.boundary_conditions` or `case.adjoint_fluid.boundary_conditions`,
and `case.fluid.cyclic` set to `true`, are rejected when the adjoint is set
up.
