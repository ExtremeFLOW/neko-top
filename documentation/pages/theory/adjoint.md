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
removed, and a case file that still sets it has no effect: the key is not
read. With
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
the exact transpose of the forward one at a constant time step (see
\ref adjoint-variable-time-step "Variable time step"). The rest of the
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
condition, so the \f$n = N\f$ term is always zero. The \f$n = 0\f$ term
vanishes for a flow that starts at rest.

The backward loop that solves the implicit adjoint step, then the adjoint
pressure correction, then forms the projection to recover
\f$\mathbf{u}_n^{\dagger}\f$, runs for \f$n = N, \ldots, 1\f$ and samples
the \f$n\f$ term there, pairing the velocity it has just restored,
\f$\mathbf{u}_n\f$, with the adjoint velocity left over from the previous
iteration, \f$\mathbf{u}_{n+1}^{\dagger}\f$ (the zero terminal condition on
the loop's first iteration). That accounts for \f$n = 1, \ldots, N\f$. The
\f$n = 0\f$ term is sampled once the loop ends, pairing the velocity the
forward run started from, \f$\mathbf{u}_0\f$, which the state recovery keeps
as its initial state, with the adjoint velocity the loop has just produced,
\f$\mathbf{u}_1^{\dagger}\f$.

### Variable time step {#adjoint-variable-time-step}
With a variable time step, forward step \f$n\f$ advances from
\f$t_{n-1}\f$ to \f$t_n = t_{n-1} + \Delta t_n\f$ and the objective is
\f$F \approx \sum_{n=1}^{N} \Delta t_n f(\mathbf{u}_n)\f$. Step \f$n\f$
takes the BDF coefficients \f$b_j^{(n)}\f$ and the EXT coefficients
\f$a_j^{(n)}\f$ of its own history of steps: it solves with
\f$b_1^{(n)} / \Delta t_n\f$, weights \f$\mathbf{u}_{n-j}\f$ in its BDF
history by \f$b_{j+1}^{(n)} / \Delta t_n\f$, and extrapolates the explicit
terms evaluated at \f$\mathbf{u}_{n-j}\f$ with \f$a_j^{(n)}\f$, for
\f$j = 1, 2, 3\f$. The state recovery records every \f$t_n\f$,
\f$\Delta t_n\f$ and these coefficients, and the adjoint goes back over
forward step \f$n\f$ with \f$\Delta t_n\f$.

The exact discrete transpose combines, for every forward state, the
coefficients of the forward steps that use it. Scaled by
\f$1 / \Delta t_m\f$, so that its forcing is \f$\nabla f(\mathbf{u}_m)\f$
itself, the adjoint of \f$\mathbf{u}_m\f$ takes
- the implicit operator of forward step \f$m\f$, with \f$b_1^{(m)}\f$;
- the BDF column \f$(b_2^{(m+1)}, b_3^{(m+2)}, b_4^{(m+3)})\f$ on the
  adjoints of the next three levels, divided by \f$\Delta t_m\f$ alone;
- the EXT column \f$c_j^m = a_j^{(m+j)} \Delta t_{m+j} / \Delta t_m\f$ on
  their explicit terms,

where a step past the last one contributes nothing. The explicit terms whose
operator does not depend on the forward state, the Brinkman term and the
curl--curl load of the adjoint pressure, are extrapolated with the EXT column.
The convection depends on the forward state, so it is applied once, at
\f$\mathbf{u}_m\f$, to the combined adjoint velocity
\f$\mathbf{u}^\dagger_{e,m} = \sum_{j=1}^{3} c_j^m
\mathbf{u}^\dagger_{m+j}\f$. The adjoint forcing of the objective enters at
its own level, without extrapolation. An objective with a time window gates
it at \f$t_m\f$, with the test its value applies to the sample of
\f$\mathbf{u}_m\f$, and scales it by the length of the run over that of the
window, so that every level is forced exactly when its state is sampled. The
gradient pairs every state with the combined adjoint velocity,
\f[
  \mathrm{d}F(\chi,\delta \chi)
  = -\sum_{m=0}^{N} \Delta t_{\max(m,1)} \int_\Omega \delta \chi\,
  \mathbf{u}_{e,m}^{\dagger} \cdot \mathbf{u}_m \, \mathrm{d}\Omega,
\f]
normalised by the same time as the objective. The initial state takes the
column \f$c_j^0 = a_j^{(j)} \Delta t_j / \Delta t_1\f$ and adds no time to
the normalisation. At a constant time step the columns are the constant
coefficients and the two forms agree: \f$\mathbf{u}^\dagger_{e,m}\f$ is
then the adjoint velocity \f$\mathbf{u}^\dagger_{m+1}\f$ above as the
reverse replay below computes it, which at time order 2 and 3 is itself a
combination of the levels the exact transpose solves for. It is not the adjoint
velocity of level \f$m+1\f$ of the exact transpose, from which it differs at
time order 2 and 3. The coefficients are recorded rather than rebuilt from the
time steps, because those of the first steps also depend on how the history of
the forward run was started.

The adjoint scalar follows the same pattern. Forward step \f$n\f$ advances
the fluid first and the scalar after, so its scalar step advects
\f$\phi_{n-1}\f$ with the new velocity \f$\mathbf{u}_n\f$, and the scalar
steps \f$n\f$ to \f$n+2\f$ extrapolate that advection with
\f$a_1^{(n)}\f$, \f$a_2^{(n+1)}\f$ and \f$a_3^{(n+2)}\f$. The scalar
shares the time scheme of the fluid, so the adjoint of \f$\phi_m\f$ takes
the implicit operator, the BDF column and the EXT column of the fluid. It
applies its advection once, with the velocity \f$\mathbf{u}_{m+1}\f$ of the
next forward step, to the combined adjoint scalar
\f$\phi^\dagger_{e,m} = \sum_{j=1}^{3} c_j^m \phi^\dagger_{m+j}\f$, and
its forcing enters at its own level. The term the adjoint scalar adds to the
adjoint fluid of \f$\mathbf{u}_m\f$ transposes the advection of scalar
steps \f$m\f$ to \f$m+2\f$, which all advect with \f$\mathbf{u}_m\f$
in their own slot. It is evaluated with the gradient of the scalar of the
previous state, \f$\phi_{m-1}\f$, which the state recovery keeps with
every state as the first lag of the scalar, on the combination
\f[
  \phi^\dagger_{c,m} = \sum_{j=0}^{2} d_j^m \phi^\dagger_{m+j},
  \qquad d_j^m = a_{j+1}^{(m+j)} \Delta t_{m+j} / \Delta t_m,
\f]
of the adjoint scalar just solved and the next two, and is added without
extrapolation. This column starts one level lower than the EXT column, so it
does not vanish at the last level.

This is the default, `case.adjoint_fluid.time_transpose` set to `"exact"`.
With `"reverse"`, the adjoint instead takes the BDF and EXT coefficients of
its own history of steps, started from equal steps of \f$\Delta t_N\f$, and
keeps every explicit term in the extrapolation. The coupling of
\f$\mathbf{u}_n\f$ with \f$\mathbf{u}_{n+1}^{\dagger}\f$ is weighted by
\f$\Delta t_{n+1}\f$ at time order 1, where forward step \f$n+1\f$ alone
applies \f$\chi\f$ to \f$\mathbf{u}_n\f$, and by \f$\Delta t_n\f$ at time
order 2 and 3, where no single weight is exact and \f$\Delta t_n\f$ is the
closer one. At a constant time step this is the exact discrete adjoint too,
of the fluid. Under a variable time step it is not the exact transpose, and
its error in the gradient does not converge as the time step is refined: a
time-step controller that ramps the step by a fixed factor changes it more
often on a finer grid. `"reverse"` is therefore rejected with a variable time
step, and is for a fixed time step only. At a constant time step its
adjoint scalar is advected with the same velocity and coupled to the adjoint
fluid through the same scalar as in the exact transpose, and both are the
discrete adjoint of the forward scheme, fluid and scalar alike, at time orders 1
to 3. What separates their results is the tolerances of the adjoint
solves, which the adjoint shares with the forward run: the adjoint pressure
solve, for one, stops at `case.fluid.pressure_solver.absolute_tolerance`.
The two carry the adjoint at different scales, a factor of about 3 apart at
time order 3, so an absolute tolerance truncates them at different relative
accuracies. On a scalar case of 80 steps at time order 3 the two
sensitivities differ by `3.5e-9` relative with a pressure tolerance of
`1e-12`, and by `6.5e-12` with `1e-15`.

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
