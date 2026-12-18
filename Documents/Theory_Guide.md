# [**CFD Toolkit Theory Guide**](https://github.com/AmirAsgharniaME/cfd-toolkit)

CFD Toolkit is a modular finite-volume framework intended to support transport problems in one, two, and three dimensions. Its intended mesh framework uses structured meshes, which may be uniform or non-uniform; the grid is colocated, with primary solution variables stored at cell centers; and equation assembly is face-based, with each internal-face contribution assembled into the Owner and Neighbor cell equations. This guide explains the mathematical ideas, conventions, and discretization choices behind CFD Toolkit, connecting the governing equations to their numerical representation and implementation.

The guide begins with the general transport equation and develops its terms and discretization step by step. Each topic is introduced as it becomes relevant to CFD Toolkit's conventions and, where applicable, its current implementations.

# 1. Eulerian and Lagrangian Views in Fluid Mechanics

Fluid motion can be described by following individual material particles or by observing what happens at locations in space. These are the **Lagrangian** and **Eulerian** viewpoints, respectively. They describe the same flow but use different ways to identify where and when a property is observed.

## 1.1 Lagrangian description

In solid mechanics, it is common to identify a material point in an undeformed reference configuration and follow its displacement as the body deforms. The Lagrangian description of a fluid starts with the same idea: label a fluid particle and follow it as it moves. A fluid particle here means a small material parcel, not necessarily a molecule or a suspended solid particle.

Let $\mathbf{X}$ label a particle by its position at a reference time $`t_0`$. Its position at a later time is given by the motion or trajectory

$$
\mathbf{x}=\boldsymbol{\chi}(\mathbf{X},t)  \qquad (1)
$$


In Eq. (1), $`\boldsymbol{\chi}(\mathbf{X},t_0)=\mathbf{X}`$. Keeping $\mathbf{X}$ fixed follows the same particle. Its velocity is the time derivative of its position,

$$
\mathbf{v}(\mathbf{X},t)=\frac{\partial\boldsymbol{\chi}}{\partial t}(\mathbf{X},t)  \qquad (2)
$$


In Eq. (2), $\mathbf{v}$ is the particle velocity. A property such as temperature can similarly be recorded as a particle history $`\phi_L(\mathbf{X},t)`$. Its time derivative at fixed $\mathbf{X}$ describes the change experienced by that particle. A material volume contains the same fluid particles as it moves and deforms, so no advective mass crosses its boundary. Heat or other quantities can still cross the boundary by non-advective processes, and sources can act within the volume.

This viewpoint is useful when particle histories matter, for example, in particle tracking, droplet motion, and fluid-particle interaction. Four related flow-visualization curves answer different questions:

- **Streamline:** What direction does the velocity field point in at this instant? A streamline is a curve everywhere tangent to the instantaneous velocity field. It is a snapshot of the field, so in an unsteady flow it is not generally the trajectory of any one particle.
- **Pathline:** Where has this particular particle traveled? A pathline is the actual trajectory traced over time by one identified fluid particle, found by following that particle as it moves.
- **Streakline:** Where are the particles that passed through this fixed point now? At a specified instant, a streakline is the locus of all particles that previously passed through the same fixed point in space. Continuous dye or smoke injection from a fixed source produces a streakline and records particles released at different times.
- **Timeline:** Where are the particles that were marked along this line earlier now? A timeline is formed by marking a set of particles that lie on the same line at one instant. The marked particles then move and deform that line; this is distinct from tracking one particle or continuously injecting a tracer at one fixed point.

In steady flow, streamlines, pathlines, and streaklines coincide as curves when they pass through the same point and the velocity field admits unique trajectories. In unsteady flow, they generally differ. A timeline does not generally coincide with any of these three; its shape depends on how the marked particles move after the marking.

## 1.2 From following particles to observing locations

Fluids can undergo large, continuous motion and deformation. Instead of keeping track of every particle, we can place a probe at a fixed position and record the properties of whichever particles pass it. This change of bookkeeping leads to the Eulerian description: label the observation by its current position $\mathbf{x}$ and time $t$, rather than by the particle's reference position $\mathbf{X}$.

For example, the Eulerian velocity field assigns a velocity to each position and time,

$$
\mathbf{u}=\mathbf{u}(\mathbf{x},t)  \qquad (3)
$$


In Eq. (3), $\mathbf{u}$ is the Eulerian velocity. Density, pressure, temperature, and a transported scalar are likewise fields such as $`\rho(\mathbf{x},t)`$, $`p(\mathbf{x},t)`$, $`T(\mathbf{x},t)`$, and $`\phi(\mathbf{x},t)`$. The value $`\phi(\mathbf{x}_0,t_0)`$ is observed at the fixed location $`\mathbf{x}_0`$ at the instant $`t_0`$; it is the property of whichever particle is there at that instant.

The two descriptions meet at the particle's current position. Evaluating the Eulerian velocity and scalar fields along its trajectory gives the same velocity and property recorded in its Lagrangian history

$$
\mathbf{v}(\mathbf{X},t)=\mathbf{u}(\boldsymbol{\chi}(\mathbf{X},t),t)  \qquad (4)
$$


Similarly,

$$
\phi_L(\mathbf{X},t)=\phi(\boldsymbol{\chi}(\mathbf{X},t),t)  \qquad (5)
$$


Eq. (4) relates the velocity descriptions, and Eq. (5) relates the scalar descriptions. A fixed probe generally observes different particles over time. Thus $\partial\phi/\partial t$, the **local** or **Eulerian time derivative**, measures the change at a fixed position; the change experienced by one moving particle also depends on how the field varies along its path. The material derivative below makes that connection precise.

Fixed control volumes and stationary meshes also use the Eulerian viewpoint. Fluid crosses the faces of a finite-volume cell while the cell remains associated with the same region of space. Its conservation balance therefore accounts for accumulation inside the cell and fluxes through its boundary. The conservative scalar transport equation developed later expresses this balance in differential form; its derivation and assumptions are discussed there.

## 1.3 Connecting the two descriptions: the material derivative

The Eulerian and Lagrangian descriptions are connected by the chain rule. Let $\phi(\mathbf{x},t)$ be any differentiable scalar field and let a particle follow $\mathbf{x}(t)$. Along that particle,

$$
\frac{\mathrm{d}}{\mathrm{d}t}\phi(\mathbf{x}(t),t) =\frac{\partial\phi}{\partial t} +\frac{\mathrm{d}\mathbf{x}}{\mathrm{d}t}\cdot\nabla\phi =\frac{\partial\phi}{\partial t}+\mathbf{u}\cdot\nabla\phi  \qquad (6)
$$


In Eq. (6), the derivative follows the particle. The operator

$$
\boxed{\frac{D}{Dt} =\frac{\partial}{\partial t}+\mathbf{u}\cdot\nabla}  \qquad (7)
$$


in Eq. (7) is the **material derivative**, also called the **substantial derivative**. It gives the rate of change experienced by a fluid particle while the fields are represented in Eulerian coordinates.

Here, $\mathbf{u}\cdot\nabla$ is a single directional (or convective) derivative operator, not an ordinary product whose factors can be freely rearranged. It acts on the quantity written after it. For a two-dimensional velocity $\mathbf{u}=(u,v)$, $\mathbf{u}\cdot\nabla = u\frac{\partial}{\partial x}+v\frac{\partial}{\partial y}$. Thus, for a scalar $\phi$, $\mathbf{u}\cdot\nabla\phi = u\frac{\partial\phi}{\partial x}+v\frac{\partial\phi}{\partial y}$, which is a scalar. For a vector $`\mathbf{a}=(a_1,a_2)`$, the same operator acts componentwise: $`\mathbf{u}\cdot\nabla\mathbf{a}=(\mathbf{u}\cdot\nabla a_1,\mathbf{u}\cdot\nabla a_2)`$, which is a vector. The type of the operand determines the type of the result; in particular, $\mathbf{u}\cdot\nabla\mathbf{u}$ means that the operator acts on each component of the velocity vector. This is distinct from $\nabla\cdot\mathbf{u}$, which is the divergence of the velocity field. When learning the notation, it is helpful to read $\mathbf{u}\cdot\nabla\phi$ as “the operator $\mathbf{u}\cdot\nabla$ acting on $\phi$.”

The two terms have distinct meanings:

- $\partial\phi/\partial t$ is the local change observed at a fixed position.
- $\mathbf{u}\cdot\nabla\phi$ is the change caused by the particle moving through spatial variations of $\phi$; it is the advective or convective contribution.

For a one-dimensional flow with velocity $u(x,t)$,

$$
\frac{D\phi}{Dt}=\frac{\partial\phi}{\partial t}+u\frac{\partial\phi}{\partial x}  \qquad (8)
$$


Eq. (8) gives this derivative in one dimension. For a vector field, the same idea applies component by component. In particular, the material acceleration is

$$
\frac{D\mathbf{u}}{Dt} =\frac{\partial\mathbf{u}}{\partial t}+\left(\mathbf{u}\cdot\nabla\right)\mathbf{u}  \qquad (9)
$$


In Eq. (9), the first term is the local acceleration at a fixed point. The second is convective acceleration. A particle can accelerate even in a steady Eulerian flow if it moves into a region with a different velocity. For example, fluid moving through a converging channel can have $\partial\mathbf{u}/\partial t=0$ while $D\mathbf{u}/Dt\ne0$.

## 1.4 Comparison of the viewpoints

| Feature | Eulerian view | Lagrangian view |
|---|---|---|
| Object being followed | A fixed location, control volume, or mesh cell | A fluid particle or material volume |
| Independent description | Fields $f(\mathbf{x},t)$ over space and time | Particle histories $f(t;\mathbf{X})$ along trajectories |
| Motion across the boundary | Fluid generally crosses a fixed boundary | No advective mass crosses a material boundary |
| Natural derivative | Local derivative $\partial/\partial t$ | Ordinary derivative along a particle path |
| Combined rate of change | Material derivative $`D/Dt=\partial_t+\mathbf{u}\cdot\nabla`$ | Direct time derivative of the particle property |
| Typical applications | CFD on fixed or moving meshes, probes, control-volume balances | Particle tracking, sprays, droplets, trajectories, fluid histories |

The choice concerns modeling and computation rather than the underlying physics. A flow solver may use Eulerian fields for pressure and velocity while also integrating Lagrangian particles through those fields. Conversely, particle measurements can be converted into Eulerian estimates by averaging observations over spatial cells. In CFD Toolkit, the finite-volume mesh and its cell-centered fields use the Eulerian viewpoint: each cell stores field values for a spatial region, and transport between cells is represented by face fluxes. The material derivative remains essential for interpreting the equations and for relating the balance over a fixed cell to the change experienced by the moving fluid.

# 2. The Divergence Theorem

The divergence theorem, also known as Gauss's theorem, relates the behavior of a vector field inside a volume to its flux through the volume's boundary. For a vector field $\mathbf{F}$ defined on a volume $V$ with closed boundary $\partial V$, it states that

$$
\int_V \nabla \cdot \mathbf{F}\mkern3mu\mathrm{d}V = \oint_{\partial V} \mathbf{F} \cdot \mathbf{n}\mkern3mu\mathrm{d}A  \qquad (10)
$$


In Eq. (10), $\mathbf{n}$ is the **outward unit normal to the boundary being considered**, and $\mathbf{F} \cdot \mathbf{n}$ is the signed outward flux per unit area. The theorem applies, for example, when $V$ has a piecewise smooth boundary and $\mathbf{F}$ has continuous first derivatives on a region containing $V$. Flux leaving the volume is positive; flux entering it is negative. The surface integral therefore measures the **net outward flux**, accounting for both inflow and outflow.

In Cartesian coordinates, the divergence is

$$
\nabla \cdot \mathbf{F} = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y} + \frac{\partial F_z}{\partial z}  \qquad (11)
$$


The divergence in Eq. (11) measures the local net outward flux per unit volume. The terms on the right use the Cartesian components of the vector field and their corresponding coordinates. A positive divergence indicates a local excess of outward flux, while a negative divergence indicates a local excess of inward flux. Eq. (10) says that integrating this local imbalance over the volume gives the net flux across its boundary. For example, if $\mathbf{F}=\rho\mathbf{u}$ is mass flux, where $\rho$ is the fluid density and $\mathbf{u}$ is the fluid velocity, the surface integral is the net mass flow rate out of $V$, and $\nabla\cdot(\rho\mathbf{u})$ has units of mass per unit volume per unit time.

In one dimension, the theorem reduces to the fundamental theorem of calculus. For an interval $[a,b]$ with $a<b$ and a scalar flux component $F_x$,

$$
\int_a^b \frac{\mathrm{d}F_x}{\mathrm{d}x}\mkern3mu\mathrm{d}x = F_x(b)-F_x(a)  \qquad (12)
$$


The signs in Eq. (12) follow from the outward normals: $n(a)=-1$ and $n(b)=+1$. With a constant cross-sectional area $A$, the corresponding volume integral is $A[F_x(b)-F_x(a)]$.


# 3. Derivation of the Conservative Scalar Transport Equation

A scalar transport equation describes the balance of an extensive property carried by a fluid. Denote the total extensive property of a fluid volume by uppercase $\Phi$ and its fluid mass by $m$. The corresponding specific property is lowercase $\phi=\frac{\Phi}{m}$: it is the intensive property per unit mass. For a nonuniform fluid volume, this ratio is the mass-averaged specific property; the field $\phi$ gives its local value. Let $\rho$ be the fluid density and $\mathbf{u}$ the fluid velocity. The product $\rho\phi$ is the transported amount per unit volume. In terms of units, if $M$ and $L$ denote dimensions of mass and length, and $Q$ denotes the unit dimension of the transported quantity itself (for example, energy in joules or amount of substance in moles), then $[\rho]=M/L^3$, $[\phi]=Q/M$, and $[\rho\phi]=Q/L^3$. The unit symbol $Q$ is distinct from the extensive property symbol $\Phi$. This volumetric density is used because, in a **fixed control volume** $V$, the total extensive property $\Phi$ is obtained by integrating $\rho\phi$ over volume, while transport through its boundary $\partial V$ is expressed using the same amount per unit volume. The boundary has outward unit normal $\mathbf{n}$. The volume need not coincide with a fluid parcel: fluid and the quantity it carries may cross its boundary.

## 3.1 Balance over a control volume

The scalar transport equation expresses a physical balance law for the property $\phi$ per unit mass. For the fixed control volume, the rate of accumulation in $V$ equals the net rate entering through $\partial V$ plus the net rate generated within $V$.

Let $`\mathbf{j}_\phi`$ denote the non-advective flux of the transported quantity, measured relative to the mass-averaged fluid motion, and let $`S_\phi`$ denote its net volumetric source in the conservative balance. It includes all volumetric production or consumption of the transported quantity, including the amount carried by any volumetric mass injection or removal. The following terms use an outward-flux convention:

- **Accumulation:** the rate of change of the transported quantity stored inside the fixed control volume.

  $$
  \frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\mkern3mu\mathrm{d}V  \qquad (13)
  $$

- **Advection:** the net outward transport carried by the bulk fluid motion; inflow contributes negatively under the outward-normal convention.

  $$
  \oint_{\partial V}\rho\phi\mkern3mu\mathbf{u}\cdot\mathbf{n}\mkern3mu\mathrm{d}A  \qquad (14)
  $$

- **Non-advective transport:** the net outward transport relative to the mass-averaged fluid motion, such as molecular diffusion or heat conduction.

  $$
  \oint_{\partial V}\mathbf{j}_\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A  \qquad (15)
  $$

- **Volumetric production:** the net amount generated inside the volume per unit time; it is positive for net generation and negative for net consumption.

  $$
  \int_V S_\phi\mkern3mu\mathrm{d}V  \qquad (16)
  $$

Since outward flux removes the quantity from $V$, the balance is

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\mkern3mu\mathrm{d}V + \oint_{\partial V}(\rho\phi\mathbf{u}+\mathbf{j}_\phi)\cdot\mathbf{n}\mkern3mu\mathrm{d}A = \int_V S_\phi\mkern3mu\mathrm{d}V  \qquad (17)
$$


Thus, $`S_\phi`$ includes the transported quantity carried by volumetric mass injection or removal once in the conservative balance. Inflow and outflow across the control-volume boundary remain represented by the surface fluxes, not by $`S_\phi`$.

## 3.2 Differential conservation law

For a fixed control volume, with sufficient regularity to interchange differentiation and integration, the time derivative in Eq. (17) can be taken inside the integral. Applying the **divergence theorem** to the surface flux gives

$$
\int_V \left[\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\phi\mathbf{u}) + \nabla\cdot\mathbf{j}_\phi - S_\phi\right]\mkern3mu\mathrm{d}V = 0  \qquad (18)
$$


Because the balance in Eq. (18) holds for every fixed control volume, the integrand vanishes locally wherever the fields are sufficiently smooth:

$$
\boxed{\frac{\partial}{\partial t}(\rho\phi) + \nabla\cdot(\rho\mathbf{u}\phi) = -\nabla\cdot\mathbf{j}_\phi + S_\phi}  \qquad (19)
$$


Eq. (19) is the conservative scalar transport law before specifying a constitutive model for the non-advective flux. Its defining feature is that storage and transport are written in terms of the conserved density $\rho\phi$ and its fluxes. The fixed-volume balance and its derivation here do not require the Reynolds transport theorem. Eq. (17) remains the appropriate balance across discontinuities, where the pointwise differential form requires additional care.

## 3.3 Material and fixed-volume viewpoints

The same physical law can be applied to a material volume $V(t)$, which follows the same fluid particles as it moves and deforms. Its boundary moves with the local fluid velocity, so the advective flux relative to that boundary is zero, although non-advective transport can still cross it. With the same outward-normal and source conventions as Eq. (17), its balance is

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_{V(t)}\rho\phi\mkern3mu\mathrm{d}V = -\oint_{\partial V(t)}\mathbf{j}_\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A + \int_{V(t)}S_\phi\mkern3mu\mathrm{d}V  \qquad (20)
$$


The derivative on the left of Eq. (20) already includes the motion and deformation of $V(t)$. To rewrite it using spatial fields, the **Reynolds transport theorem** gives

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_{V(t)}\rho\phi\mkern3mu\mathrm{d}V = \int_{V(t)}\left[\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\phi\mathbf{u})\right]\mkern3mu\mathrm{d}V  \qquad (21)
$$


Eq. (21) is a mathematical identity for differentiating an integral over a moving domain, not another transport or conservation law. Applied to Eq. (20), it gives the same time derivative and advective divergence expression found in Eq. (19). The divergence term accounts for the moving boundary when expressing the rate in spatial coordinates; it does not mean fluid crosses the material boundary. Fluid motion and its advective effect have not disappeared.

For sufficiently smooth fields, the product rule gives

$$
\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\mathbf{u}\phi) = \rho\frac{D\phi}{Dt} + \phi\left[\frac{\partial\rho}{\partial t}+\nabla\cdot(\rho\mathbf{u})\right]  \qquad (22)
$$


In Eq. (22), $D\phi/Dt=\partial\phi/\partial t+\mathbf{u}\cdot\nabla\phi$ follows a fluid particle, and $\mathbf{u}\cdot\nabla\phi$ is the advective or convective change caused by motion through spatial variations of $\phi$. The bracketed quantity is the continuity-equation residual, which vanishes for source-free mass conservation. If the mass equation contains a volumetric mass source $`S_m`$, the bracketed quantity equals $`S_m`$, producing the term $`-\phi S_m`$ on the right-hand side when the conservative equation is converted to material-derivative form. This conversion does not add the property carried by injected or removed mass to $`S_\phi`$ again; that contribution is already included once in the conservative source defined in Eq. (17). Applying the divergence theorem to the non-advective flux in Eq. (20) and localizing the balance gives the following material-derivative form when the fields are sufficiently smooth and mass has no volumetric source:

$$
\boxed{\rho\frac{D\phi}{Dt} = -\nabla\cdot\mathbf{j}_\phi + S_\phi}  \qquad (23)
$$


The roles are distinct: the divergence theorem converts surface fluxes to volume divergences; the Reynolds transport theorem rewrites the rate of an integral over a moving volume; the product rule gives Eq. (22); and the continuity equation removes its residual when mass has no volumetric source. Under that assumption and sufficient smoothness, Eq. (23) is an equivalent rewriting of the Eulerian conservative law, Eq. (19). The name **non-conservative form** describes its algebraic form, not a physical failure of conservation.

The fixed-volume integral balance, Eq. (17), remains the preferred starting point for the finite-volume method: fluxes through a shared face enter neighboring cells with opposite signs and cancel in their combined balance. The integral conservation law also applies in situations with discontinuities, where the pointwise smooth-field manipulations above may not be valid.

# 4. Gradient-diffusion model

For an isotropic medium, a common constitutive approximation is

$$
\mathbf{j}_\phi = -\Gamma_\phi\nabla\phi, \qquad \Gamma_\phi \geq 0  \qquad (24)
$$


In Eq. (24), $`\Gamma_\phi`$ is the effective diffusion coefficient for the chosen scalar. The minus sign makes the diffusive flux point down the scalar gradient. Substitution into Eq. (19) gives the conservative scalar transport equation

$$
\boxed{\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\mathbf{u}\phi) = \nabla\cdot(\Gamma_\phi\nabla\phi) + S_\phi}  \qquad (25)
$$


The terms in Eq. (25) are, from left to right, transient accumulation, net outward advective transport, diffusion, and volumetric production. The diffusion term is a **net diffusive influx per unit volume** because the diffusive flux vector is $`-\Gamma_\phi\nabla\phi`$, whose dot product with the outward normal gives the signed outward flux. The coefficient may vary in space or time; it must remain inside the divergence in general. Eq. (24) is a model, not a consequence of conservation, and more general transport can require a tensor coefficient or additional flux terms.

Using $Q$ for the unit dimension of the transported quantity, $\rho\phi$ has units $Q/\mathrm{m}^3$, each flux has units $Q/(\mathrm{m}^2\mkern3mu\mathrm{s})$, and every term in Eq. (25), including $`S_\phi`$, has units $Q/(\mathrm{m}^3\mkern3mu\mathrm{s})$. The units of $`\Gamma_\phi`$ depend on the definition of $\phi$. For a species mass fraction, for example, $Q$ denotes the dimension of species mass and a common model is $`\Gamma_\phi=\rho D`$, where $D$ is a mass diffusivity.

If mass has a volumetric source $`S_m`$, so that $`\partial\rho/\partial t+\nabla\cdot(\rho\mathbf{u})=S_m`$, Eq. (22) instead converts Eq. (25) to

$$
\rho\frac{D\phi}{Dt} = \nabla\cdot(\Gamma_\phi\nabla\phi)+S_\phi-\phi S_m  \qquad (26)
$$


The term $`-\phi S_m`$ is the correction from expanding the conservative accumulation and advection terms using Eq. (22); it is distinct from the volumetric transported-quantity source $`S_\phi`$, which already includes any property carried by the mass source. For example, if injected mass carries a specific transported quantity, its contribution is included in $`S_\phi`$ once, while conversion to material-derivative form still contributes $`-\phi S_m`$. The term vanishes when $`S_m=0`$. For constant density and source-free mass conservation, $\nabla\cdot\mathbf{u}=0$ and accumulation and advection reduce to $\rho(\partial\phi/\partial t+\mathbf{u}\cdot\nabla\phi)$. Constant density alone does not justify discarding a mass source.

# 5. Integral Form of the Scalar Transport Equation

Rearranging the general scalar transport equation in Eq. (19) places the non-advective flux divergence on the left:

$$
\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\mathbf{u}\phi) + \nabla\cdot\mathbf{j}_\phi = S_\phi  \qquad (27)
$$


Integrating Eq. (27) over an arbitrary fixed three-dimensional control volume $`V_P`$ gives

$$
\int_{V_P}\frac{\partial(\rho\phi)}{\partial t}\mkern3mu\mathrm{d}V + \int_{V_P}\nabla\cdot(\rho\mathbf{u}\phi)\mkern3mu\mathrm{d}V + \int_{V_P}\nabla\cdot\mathbf{j}_\phi\mkern3mu\mathrm{d}V = \int_{V_P}S_\phi\mkern3mu\mathrm{d}V  \qquad (28)
$$


Let $`\partial V_P`$ be the closed boundary of $`V_P`$ and $\mathbf{n}$ its outward unit normal. Applying the Gauss divergence theorem to both divergence terms in Eq. (28), and interchanging the time derivative and volume integral for sufficiently smooth fields, gives

$$
\boxed{\frac{\mathrm{d}}{\mathrm{d}t}\int_{V_P}\rho\phi\mkern3mu\mathrm{d}V + \oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\mkern3mu\mathrm{d}A + \oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A = \int_{V_P}S_\phi\mkern3mu\mathrm{d}V}  \qquad (29)
$$


Eq. (29) is the conservation law in its **integral form** and the starting point for the finite-volume method (FVM). Its left-hand side contains accumulation and net outward advective and non-advective fluxes; its right-hand side is the integrated source. The quantity $`\mathbf{j}_\phi\cdot\mathbf{n}`$ is the outward non-advective flux, so fluxes through a shared face enter neighboring cells with opposite signs.

The gradient-diffusion model in Eq. (24) defines $`\mathbf{j}_\phi=-\Gamma_\phi\nabla\phi`$, where $`\Gamma_\phi`$ is the effective diffusion coefficient for the scalar $\phi$. Substituting Eq. (24) into the non-advective surface integral in Eq. (29) gives $`+\oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A=-\oint_{\partial V_P}\Gamma_\phi\nabla\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A`$. The minus sign comes from the constitutive law for the diffusive flux; it is not a separate sign convention for outward flux.

To numerically evaluate these surface integrals, it is essential first to establish consistent definitions of mesh connectivity and face orientation, as addressed in the following sections.

# 6. Owner and Neighbor Cells

An internal face is shared by two cells. In the mesh's face-connectivity convention, one adjacent cell is designated the **Owner** and the other the **Neighbor**. These names identify the cells adjacent to that face; they do not indicate which cell is physically upstream or imply a particular flow direction. Their identities do not change when writing the balance for the other cell.

When a face orientation is needed, the global face area vector is chosen to point from Owner to Neighbor. At the shared face, the Owner cell's outward normal points along this orientation, while the Neighbor cell's outward normal points in the opposite direction. Their outward face area vectors are therefore opposite, so the dot product of the same physical flux vector with each gives equal and opposite contributions to the two cells' outward-flux balances.

A boundary face has an Owner cell but no Neighbor cell inside the computational domain.

# 7. Cell-Based and Face-Based Viewpoints

CFD Toolkit's intended grid is **colocated**, as is OpenFOAM's: primary solution variables such as $\phi$ are stored at cell centers, rather than on faces. Face values and fluxes can be calculated or stored as auxiliary quantities; their presence does not make the grid staggered. On a staggered grid, by contrast, different primary variables are stored at different locations.

The terms **cell-based** and **face-based** describe how the code iterates and organizes assembly of the global system of equations, not where the primary variables are stored. Either approach can be used with a colocated grid.

In a **cell-based** or **cell-centric** approach, the code loops over cells and, for each cell, visits its surrounding faces to collect their contributions to that cell's equation. The flux contributions are taken with each face's outward normal. For a steady balance, the net outward flux equals the integrated source; in an unsteady balance, accumulation is included as well.

In a **face-based** approach, the code loops over faces. For each internal face, it calculates the shared flux contribution using one chosen face orientation and adds the corresponding contributions to both the Owner and Neighbor equations. The cells' outward normals at the shared face point in opposite directions, so the outward flux contributions have opposite signs. Boundary faces contribute to their Owner equation according to the boundary condition.

Using one shared flux makes these equal-and-opposite contributions explicit and supports conservation across the face. This applies to both diffusive and advective fluxes. The two approaches organize the same finite-volume balance; they do not represent different physical laws. CFD Toolkit's current 1D Laplacian implementation assembles internal-face contributions in a face-based loop, and OpenFOAM likewise uses shared face fluxes in neighboring cell balances.


# 8. Computational Domain in the CFD Toolkit

Before discretization, the computational domain specifies the region on which the problem is defined. The CFD Toolkit represents this region using one, two, or three independent coordinate intervals. The domain defines the geometry of the region without subdividing it into mesh cells.

## 8.1 Domain Geometry

### 8.1.1 One-Dimensional Domain

> **C++ implementation References**
>   - `Domain1D Class` — [README](/Documents/Domain_CPP/Domain1D_CPP.md) · [domain1d.hpp](/include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](/src/geometry/domain/domain1d.cpp)


In one dimension, the domain is specified by a single closed coordinate interval:

$$
\Omega_1=[x_0,x_1],\qquad -\infty<x_0<x_1<+\infty.
$$

The endpoints have dimensions of length, and their geometric separation is $x_1-x_0>0$.

### 8.1.2 Two-Dimensional Domain

> **C++ implementation References**
>   - `Domain2D Class` — [README](/Documents/Domain_CPP/Domain2D_CPP.md) · [domain2d.hpp](/include/cfd/geometry/domain/domain2d.hpp) · [domain2d.cpp](/src/geometry/domain/domain2d.cpp)


In two dimensions, the domain is a Cartesian product of closed coordinate intervals:

$$
\Omega_2=[x_0,x_1]\times[y_0,y_1].
$$

In a Cartesian coordinate frame, this region is an axis-aligned rectangle with geometric area

$$
A=(x_1-x_0)(y_1-y_0).
$$

The two-dimensional domain is constructed from independent one-dimensional domains along each axis. Each axis domain retains its own validation and floating-point representation contracts. The 2D domain queries and mutations operate through these axis-domain components.

### 8.1.3 Three-Dimensional Domain

> **C++ implementation References**
>   - `Domain3D Class` — [README](/Documents/Domain_CPP/Domain3D_CPP.md) · [domain3d.hpp](/include/cfd/geometry/domain/domain3d.hpp) · [domain3d.cpp](/src/geometry/domain/domain3d.cpp)

In three dimensions, the domain is a Cartesian product of closed coordinate intervals:

$$
\Omega_3=[x_0,x_1]\times[y_0,y_1]\times[z_0,z_1].
$$

In a Cartesian coordinate frame, this region is an axis-aligned cuboid with geometric volume

$$
V=(x_1-x_0)(y_1-y_0)(z_1-z_0).
$$

As in two dimensions, the three-dimensional domain is constructed from independent one-dimensional domains along each axis. Each axis domain independently validates and represents its coordinate interval.

These formulas describe the geometry implied by the bounds in a Cartesian frame. The domain classes themselves do not compute or store these products; the formulas serve as geometric interpretation of the coordinate intervals. Applications requiring area or volume must compute them separately from the domain bounds. The interval bounds themselves specify neither a metric tensor nor a coordinate transformation.

## 8.2 Represented Bounds and Extents

An axis interval can be specified by its two endpoints or by a starting coordinate and a requested length. When only a length is supplied, the starting coordinate is zero. Given a starting coordinate $x_0$ and a requested length $L_{\mathrm{req}}$, the stored endpoint and the represented extent are

$$
x_1=\operatorname{fl}(x_0+L_{\mathrm{req}}),
\qquad
L_{\mathrm{rep}}=\operatorname{fl}(x_1-x_0),
$$

where $\operatorname{fl}$ denotes the floating-point result of the enclosed operation. Because the endpoint is rounded before the extent is computed, $L_{\mathrm{rep}}$ can differ from $L_{\mathrm{req}}$.

For each axis, both endpoints and their floating-point difference must be finite, and the upper endpoint must be strictly greater than the lower endpoint. A requested length must also be finite and strictly positive. These conditions reject reversed bounds, non-finite endpoints or extents, and intervals that collapse when the computed endpoint rounds back to the starting coordinate. Such collapse can occur when the starting coordinate magnitude is much larger than the requested length ($|x_0| \gg L_{\mathrm{req}}$), causing the addition to lose precision and produce an endpoint indistinguishable from the start in floating-point representation.

## 8.3 Membership and Boundary

A coordinate $x$ belongs to $\Omega_1$ if and only if $x_0\le x\le x_1$. Non-finite values (NaN, $\pm\infty$) never belong to the domain. In two and three dimensions, a point belongs to the domain if and only if every coordinate satisfies the corresponding closed-interval comparison. No geometric tolerance is applied.

The entire geometric boundary $\partial\Omega$ is therefore included in the domain: the endpoints in one dimension, the edges in two dimensions, and the faces in three dimensions, including their edges and corners. Membership classifies a point relative to the domain as a whole; it does not determine which finite-volume cell contains the point. Likewise, including the boundary does not prescribe a boundary value or flux.

## 8.4 Domain Mutation

Domain bounds can be updated after construction. Each update validates the new bounds independently using the same constraints described in Section 8.2. Invalid configurations are rejected, leaving the domain unchanged. For updates that specify a new length while preserving a fixed starting coordinate, the endpoint is recomputed and validated using the same floating-point rounding and finite-extent contracts as initial construction.

Domain mutations operate on the domain object itself. These mutations do not propagate to previously constructed meshes or other objects that captured the domain bounds at an earlier time. Applications that need to use updated domain bounds must explicitly construct new mesh or solver objects with the mutated domain.

## 8.5 Relationship to Mesh Construction

The domain bounds define the region available for meshing. They do not specify a mesh, a governing equation, or a discrete finite-volume system. When a mesh is constructed from a domain, the mesh captures an independent snapshot of the domain bounds at that moment. Later changes to the original domain object neither synchronize with nor invalidate the existing mesh. To use updated domain bounds, construct a new mesh from the mutated domain.

# 9. Computational Mesh in the CFD Toolkit

The computational domain defines the region to be discretized. This section describes how the CFD Toolkit constructs a mesh over that region, how the mesh entities are organized and connected, and which mesh quantities are stored or derived.

The CFD Toolkit provides structured meshes in one, two, and three dimensions, with line-segment cells in 1D, rectangular cells in 2D, and rectangular boxes in 3D. Each mesh supports both uniform and non-uniform spacing.

Along a given coordinate direction, the grading type determines how the cell widths are distributed. `Uniform` uses equal cell widths. The non-uniform patterns place smaller cells near the start boundary (`Forward`), near the end boundary (`Backward`), near both boundaries (`BothEnds`), or near the midpoint (`Center`). The `BothEnds` and `Center` patterns are symmetric about the midpoint in that direction.

## 9.1 One-Dimensional Mesh

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](/include/cfd/mesh/grading_type.hpp)

>   - `Grading1D Function` — [grading1d.hpp](/include/cfd/mesh/mesh1d/grading1d.hpp) . [grading1d.cpp](/src/mesh/mesh1d/grading1d.cpp)

>   - `mesh1D Class` — [fv_mesh1d.hpp](/include/cfd/mesh/mesh1d/fv_mesh1d.hpp) . [fv_mesh1d.cpp](/src/mesh/mesh1d/fv_mesh1d.cpp) 

Let $x$ be a Cartesian coordinate along the axis of a fixed domain $\Omega=[a,b]$, with finite endpoints and finite length $L=b-a>0$. The one-dimensional model uses a constant unit cross-sectional area $A_0$ (one square unit of length). Each face is represented by its axial coordinate; its area is the area of the cross section at that coordinate.

### 9.1.1 Cells and Faces: Indexing, Widths, and Distances

A one-dimensional mesh partitions the computational interval into cells. Each cell is a segment bounded by two consecutive faces, and each face is a point. The mesh implementation derives cell geometry from the face coordinates in the same way for uniform and graded meshes.

#### Cell and Face Indexing

For a mesh with $N\geq 1$ cells, there are $N+1$ faces. Faces are indexed by $f=0,\ldots,N$ and cells by $p=0,\ldots,N-1$, both in order of increasing coordinate. Here $f$ is a face index and $p$ is a cell index; $x_f^{\mathrm{f}}$ and $x_p^{\mathrm{c}}$ are the corresponding face and cell center coordinates. Cell $p$ lies between faces $p$ and $p+1$; faces $0$ and $N$ are the start and end boundary faces.

The face orientation points from owner to neighbour at internal faces and outward at boundary faces:

| Face | Owner cell | Neighbour cell | Orientation |
| --- | --- | --- | --- |
| Start, $f=0$ | $0$ | None | $-x$ |
| Internal, $1\leq f<N$ | $f-1$ | $f$ | $+x$ |
| End, $f=N$ | $N-1$ | None | $+x$ |

For $N=1$, cell $0$ owns both boundary faces and there are no internal faces.

Let $\mathbf{e}_x$ be the unit vector in the direction of increasing $x$. The canonical face unit normal is $\mathbf{n}_0=-\mathbf{e}_x$ at the start and $\mathbf{n}_f=\mathbf{e}_x$ for $1\leq f\leq N$. For an incident cell, define $s_{p,f}$ as the dot product of its outward unit normal with this canonical normal. Thus $s_{p,f}=+1$ for the owner and $s_{p,f}=-1$ for an internal neighbour. The canonical area vector is $\mathbf{S}_f=A_0\mathbf{n}_f$, and the outward area vector of cell $p$ is $\mathbf{S}_{p,f}=s_{p,f}\mathbf{S}_f$. The owner-to-neighbour unit vector $\mathbf{e}_{ON}=\mathbf{e}_x$ exists only at internal faces; in subscripts $O$ and $N$ denote the owner and neighbour, respectively.

#### Cell Widths, Centers, and Volumes

For cell $p$, the bounding face indices are $f=p$ and $f=p+1$, in order of increasing coordinate. The cell width is the distance between those faces:

$$
\Delta x_p = x_{p+1}^{\mathrm{f}} - x_p^{\mathrm{f}},
\qquad p=0,\ldots,N-1.
$$

The cell center is the midpoint of the interval bounded by those faces. In exact arithmetic, its coordinate is

$$
x_p^{\mathrm{c}} = \frac{x_p^{\mathrm{f}} + x_{p+1}^{\mathrm{f}}}{2}.
$$

The physical cell volume is $V_p=A_0\Delta x_p$, with dimensions of length cubed. Its numerical value in the unit-area convention is the cell width, which is also the volume per unit cross-sectional area. The partition gives $\sum_{p=0}^{N-1}V_p=A_0 L$. Face coordinates, center coordinates, widths and distances all have dimensions of length.

Construction requires finite, strictly increasing face coordinates, finite positive widths, and a representable midpoint strictly inside each cell. The stored centers must also increase strictly.

#### Cell-to-Face and Center-to-Center Distances

The mesh computes the distance from cell $p$ to either of its bounding faces by subtracting the stored coordinates in increasing order:

$$
d_{p,p}=x_p^{\mathrm{c}}-x_p^{\mathrm{f}},
\qquad
d_{p,p+1}=x_{p+1}^{\mathrm{f}}-x_p^{\mathrm{c}}.
$$

In $d_{p,f}$, the first index identifies the cell and the second identifies the face. Internal face $f$ lies between the centers of owner cell $f-1$ and neighbour cell $f$:

$$
d_{O,f}=x_f^{\mathrm{f}}-x_{f-1}^{\mathrm{c}},
\qquad
d_{N,f}=x_f^{\mathrm{c}}-x_f^{\mathrm{f}}.
$$

The mesh computes the distance between the owner and neighbour centers by adding these two distances. In exact arithmetic,

$$
d_{ON}=d_{O,f}+d_{N,f}
=x_f^{\mathrm{c}}-x_{f-1}^{\mathrm{c}}
=\frac{\Delta x_{f-1}+\Delta x_f}{2},
\qquad 1\leq f<N.
$$

At face $0$, the owner distance is $x_0^{\mathrm{c}}-x_0^{\mathrm{f}}$; at face $N$, it is $x_N^{\mathrm{f}}-x_{N-1}^{\mathrm{c}}$. The neighbour and owner-to-neighbour distances apply only to internal faces.

In exact arithmetic, each cell center is half a cell width from either bounding face. With stored floating-point coordinates, rounding can make the two distances differ slightly, even on a uniform mesh.


### 9.1.2 Building the Mesh from Face Coordinates

The endpoints are fixed at $x_0^{\mathrm{f}}=a$ and $x_N^{\mathrm{f}}=b$. For uniform spacing, the intended interior face positions are

$$
x_f^{\mathrm{f}}=a+\frac{fL}{N},\qquad 1\leq f<N.
$$

For graded spacing, let $r\geq 1$ be the dimensionless growth factor per exponent step, and define dimensionless weights $w_p=r^{e_p}$. The exponent $e_p$ selects the refined region:

| Distribution | Exponent $e_p$, $0\leq p<N$ | Smallest cells |
| --- | --- | --- |
| Uniform | $0$ | All cells have equal intended width |
| Forward | $p$ | Start boundary |
| Backward | $N-1-p$ | End boundary |
| Both ends | $\min(p,N-1-p)$ | Both boundaries |
| Center | $\max(\lfloor(N-1)/2\rfloor-p,\;p-\lfloor N/2\rfloor,\;0)$ | Center |

The normalized weights give the intended cell widths and interior face positions:

$$
\Delta x_p^{*}=L\frac{w_p}{\sum_{j=0}^{N-1}w_j},
\qquad
x_f^{\mathrm{f}}=a+L\frac{\sum_{j=0}^{f-1}w_j}{\sum_{j=0}^{N-1}w_j},
\qquad 1\leq f<N.
$$

These expressions hold in exact arithmetic; actual widths are differences of the stored face coordinates. The ratio $\Delta x_{p+1}^{*}/\Delta x_p^{*}=r^{e_{p+1}-e_p}$ can be $r$, $1/r$, or $1$, depending on the direction of grading. In the symmetric patterns $e_{N-1-p}=e_p$, so the intended face positions reflect about $(a+b)/2$ and the two central cells have equal intended widths when $N$ is even. All distributions reduce to uniform spacing for $r=1$, and one cell spans the interval for $N=1$. A supplied growth factor must be finite and at least one for a graded distribution. The uniform distribution accepts any finite positive factor, which has no effect because all exponents are zero.

The dimensionless overall ratio $R$ is the largest intended width divided by the smallest. If $m=\max_p e_p-\min_p e_p$ is positive, then

$$
R=r^m,\qquad r=R^{1/m},\qquad
m=\begin{cases}
N-1, & \text{forward or backward},\\
\lfloor(N-1)/2\rfloor, & \text{both ends or center}.
\end{cases}
$$

The conversion requires finite $R\geq1$. Uniform spacing and any pattern with $m=0$ can realize only $R=1$, for which the conversion yields $r=1$. In particular, the symmetric patterns have zero exponent span for fewer than three cells. The overall ratio does not depend on whether the width increases or decreases with $x$.

For numerical evaluation, the normalized widths are computed using the scaled weights

$$
\widetilde w_p=\exp(e_p\log r-\ell_{\max}),
\qquad \ell_{\max}=\max_{0\leq j<N}(e_j\log r).
$$

The common scale cancels in normalization and bounds each scaled weight by one. The cumulative weights and coordinate fractions are evaluated in extended precision before rounding the interior faces to their stored precision; the endpoints retain the supplied bounds. Rounding can perturb the realized width ratios or mirror symmetry. A candidate mesh is rejected if its faces, widths, or centers fail the geometric requirements in Section 9.1.1, so strongly graded cells can be inadmissible even when their intended widths are strictly positive.

### 9.1.3 Geometric Form of a Conservation Balance

For a conserved amount, let $q$ be its density per unit volume, $F_x$ its flux per unit area and time in the positive $x$ direction, and $\sigma$ its production rate per unit volume. In a one-dimensional continuum with no transverse contribution to the balance, the local law is $\partial_t q+\partial_x F_x=\sigma$, where $t$ is time. Integration over the stationary cell with cross section $A_0$ gives

$$
\frac{\mathrm{d}}{\mathrm{d}t}
\left(A_0\int_{x_p^{\mathrm{f}}}^{x_{p+1}^{\mathrm{f}}}q(x,t)\,\mathrm{d}x\right)
+\sum_{f\in\{p,p+1\}}s_{p,f}\mathcal F_f
= A_0\int_{x_p^{\mathrm{f}}}^{x_{p+1}^{\mathrm{f}}}\sigma(x,t)\,\mathrm{d}x,
\qquad
\mathcal F_f=\bigl(F_x(x_f^{\mathrm{f}},t)\mathbf e_x\bigr)\cdot\mathbf S_f.
$$

The canonical face flux $\mathcal F_f$ has dimensions of conserved amount per unit time. With a single numerical value for each shared face flux, the owner receives $+\mathcal F_f$ and the neighbour receives $-\mathcal F_f$ in their outward flux sums. Summing the cell balances therefore cancels all internal fluxes and leaves only the two outward boundary fluxes, $\mathcal F_0+\mathcal F_N$, regardless of grading. The endpoint geometry specifies the location and outward orientation for applying boundary data. The physical boundary conditions and the rule for evaluating the face flux belong to the transport problem posed on the mesh.

# 10. Discretization of Surface Integrals

This framework establishes a shared face-based representation for both convective and diffusive surface integrals. Detailed numerical schemes for approximating the face values of these fluxes will be developed step by step in subsequent sections.

The **face-based approach** connects the continuous surface integrals in Eq. (29) to face contributions in CFD Toolkit. For a vector flux $\mathbf{F}$, the closed surface integral over the boundary of cell $P$ is approximated by

$$
\oint_{\partial V_P}\mathbf{F}\cdot\mathbf{n}\mkern3mu\mathrm{d}A \approx \sum_{f\in\mathrm{faces}(P)}\mathbf{F}_f\cdot\mathbf{S}_{P,f}  \qquad (30)
$$


In Eq. (30), $`\mathbf{F}_f`$ is the representative flux vector at face $f$, and $`\mathbf{S}_{P,f}`$ is the face area vector directed outward from cell $P$. Their dot product is the signed flux through the face, positive when the transported quantity leaves cell $P$. These outward contributions appear on the left of the balance in Eq. (29). The **face area vector** for cell $P$ is defined by

$$
\mathbf{S}_{P,f} = A_f\mathbf{n}_{P,f}  \qquad (31)
$$


In Eq. (31), $`A_f`$ is the face area and $`\mathbf{n}_{P,f}`$ is the outward unit normal from cell $P$ through face $f$. For an internal face, CFD Toolkit's global face orientation is from the Owner to the Neighbor: $`\mathbf{S}_{P,f}=\mathbf{S}_f`$ for the Owner cell and $`\mathbf{S}_{P,f}=-\mathbf{S}_f`$ for the Neighbor cell. The cells therefore use opposite outward face area vectors, and the same face flux vector gives equal and opposite contributions to their balances. At a boundary face, $`\mathbf{S}_{P,f}`$ points outward from its Owner.

Using outward face vectors for cell $P$, the advective flux is discretized as

$$
\oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\mkern3mu\mathrm{d}A \approx \sum_{f\in\mathrm{faces}(P)}(\rho\phi\mathbf{u})_f\cdot\mathbf{S}_{P,f}  \qquad (32)
$$


In Eq. (32), $`(\rho\phi\mathbf{u})_f`$ denotes the representative advective flux at face $`f`$. Its evaluation is determined by the numerical discretization scheme, which is specified separately.

The non-advective flux is likewise approximated using outward face vectors:

$$
\oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A \approx \sum_{f\in\mathrm{faces}(P)}(\mathbf{j}_\phi)_f\cdot\mathbf{S}_{P,f}  \qquad (33)
$$


Substituting the gradient-diffusion model $`\mathbf{j}_\phi=-\Gamma_\phi\nabla\phi`$ from Eq. (24) into the discrete face contributions in Eq. (33) gives

$$
{}-\oint_{\partial V_P}\Gamma_\phi\nabla\phi\cdot\mathbf{n}\mkern3mu\mathrm{d}A \approx -\sum_{f\in\mathrm{faces}(P)}(\Gamma_\phi\nabla\phi)_f\cdot\mathbf{S}_{P,f}  \qquad (34)
$$


The minus sign in Eq. (34) arises from the constitutive diffusion law in Eq. (24), rather than a separate outward-normal sign convention. These discrete face contributions, once combined with accumulation and source terms, form the core of the algebraic system for cell $P$. However, these expressions remain abstract until the face-centered values are defined. The following section discusses interpolation of the diffusion coefficient and the face gradient.

# 10. Discretization of the Diffusion Term

Following the face-based framework established in Section 9, the discrete contribution of the diffusion term for control volume $P$ is evaluated by summing over its bounding faces. In this section, $\Gamma$ denotes $\Gamma_\phi$ for the chosen scalar:

$$
-\int_{\partial V_P} \Gamma \nabla \phi \cdot \mathbf{n} \, \mathrm{d}A \approx -\sum_{f \in \text{faces}(P)} (\Gamma \nabla \phi)_f \cdot \mathbf{S}_{P,f}
\qquad (35)
$$

As established by the constitutive diffusion law in Eq. (24), the diffusive flux density $\mathbf{j}_\phi$ is directed down the gradient, so the minus sign in Eq. (35) stems from this law.

To compute the face-centered flux vector in Eq. (35), two distinct quantities must be evaluated at the face center ($f$):
1. **The Diffusion Coefficient ($\Gamma_f$):** Evaluated using appropriate interpolation schemes (such as harmonic or arithmetic means) based on the thermophysical properties of the adjacent cells.
2. **The Gradient Vector ($(\nabla\phi)_f$):** Evaluated using dedicated gradient reconstruction schemes (such as central difference or Gauss-Green methods) across the face connecting the Owner ($O$) and Neighbor ($N$) cells.

For an internal face oriented globally from Owner ($O$) to Neighbor ($N$), a shared discrete diffusive flux gives equal and opposite contributions to the two cell balances.

## 10.1 Selection of Numerical Schemes for Diffusion

In general finite-volume frameworks, numerical schemes are categorized based on the terms they discretize:
- **Gradient Schemes:** Approximate spatial derivatives at cell faces or cell centers.
- **Interpolation Schemes:** Reconstruct face-centered values of transported fields or material properties from adjacent cell-center data.
- **Convection Schemes:** Discretize advective transport, potentially using upwinding based on the flow direction.

For pure diffusion, advective schemes are not involved. Evaluating the discrete diffusive flux in Eq. (35) requires an **Interpolation Scheme** for the face diffusion coefficient $\Gamma_f$ and a **Gradient Scheme** for the face gradient $(\nabla \phi)_f$.

## 10.2 Face Diffusion Coefficient: Interpolation Schemes

For a one-dimensional internal face between the Owner ($O$) and Neighbor ($N$) cells, define the face-to-cell geometric weighting factor $f_x$ by

$$
f_x = \frac{\|\mathbf{x}_f - \mathbf{x}_O\|}{\|\mathbf{x}_N - \mathbf{x}_O\|}
\qquad (36)
$$

### 1. Weighted Arithmetic Mean (Linear Interpolation)
Let $\Gamma_O$ and $\Gamma_N$ be finite values at the owner and neighbor cell centers, and let $d_O$ and $d_N$ be their finite, positive distances to the face. First, scale both distances by their maximum:

$$
d_{\max} = \max(d_O, d_N),
\qquad \widehat{d}_O = \frac{d_O}{d_{\max}},
\qquad \widehat{d}_N = \frac{d_N}{d_{\max}}.
$$

The owner weight is the fraction of the scaled distance sum contributed by the neighbor distance. The neighbor weight is its complement:

$$
w_O = \frac{\widehat{d}_N}{\widehat{d}_O + \widehat{d}_N},
\qquad w_N = 1 - w_O.
$$

The interpolated face value is the weighted sum

$$
\Gamma_f = w_O \Gamma_O + w_N \Gamma_N
\qquad (37)
$$

The common distance scale cancels algebraically, giving $w_O = d_N / (d_O + d_N)$ and $w_N = d_O / (d_O + d_N)$. Thus, the closer center receives the larger weight. The values may be negative, and the resulting face value must be representable as a finite value.

When the face lies symmetrically between the cell centers, $d_O = d_N$ and both weights are $0.5$. The expression then simplifies to the standard arithmetic mean:

$$
\Gamma_f = \frac{\Gamma_O + \Gamma_N}{2}
\qquad (38)
$$

### 2. Weighted Harmonic Mean
For piecewise constant positive diffusion coefficients with an interface at the face, a series-resistance model gives a distance-weighted harmonic mean. The following expression reverses the distance weights defined by Eq. (36):

$$
\frac{1}{\Gamma_f} = \frac{1 - f_x}{\Gamma_O} + \frac{f_x}{\Gamma_N} \quad \implies \quad \Gamma_f = \frac{\Gamma_O \Gamma_N}{(1 - f_x)\Gamma_N + f_x \Gamma_O}
\qquad (39)
$$

With the definition in Eq. (36), the correct expression is $`1/\Gamma_f=f_x/\Gamma_O+(1-f_x)/\Gamma_N`$. CFD Toolkit's 1D Laplacian uses this distance-weighted harmonic mean, with zero face diffusivity if either adjacent coefficient is zero. For a symmetric interface ($f_x = 0.5$), Eq. (39) and the corrected expression both reduce to the classical harmonic mean:

$$
\Gamma_f = \frac{2 \Gamma_O \Gamma_N}{\Gamma_O + \Gamma_N}
\qquad (40)
$$

Under the series-resistance assumptions, the harmonic mean represents a continuous face flux and accounts for the limiting effect of a low-diffusivity layer.


## Acknowledgements

This document was prepared and technically reviewed by Amir Mahmoud Asgharnia as part of the CFD Toolkit project. AI-assisted tools were used for drafting, language refinement, formatting, and iterative clarification of selected explanations. The technical direction, numerical conventions, implementation decisions, and final review remain the responsibility of the author.
