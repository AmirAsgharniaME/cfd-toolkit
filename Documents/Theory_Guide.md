# [**CFD Toolkit Theory Guide**](https://github.com/AmirAsgharniaME/cfd-toolkit)

## Introduction

**CFD Toolkit** is a modular, C++-based finite-volume framework designed to solve transport problems in one, two, and three dimensions. The framework employs structured meshes—both uniform and non-uniform with configurable grading strategies—on a colocated grid where primary solution variables are stored at cell centers. Equation assembly follows a face-based approach, where each internal-face contribution is explicitly assembled into both the Owner and Neighbor cell equations, following conventions similar to OpenFOAM.

This guide explains the mathematical foundations, design conventions, and discretization choices underlying CFD Toolkit, connecting governing equations to their numerical representation and implementation. The toolkit is built as a collection of independent, modular C++ classes—from domain specification and mesh generation through equation discretization—allowing each component to be used standalone or composed into larger applications.

We begin by establishing the two fundamental viewpoints in fluid mechanics—Eulerian and Lagrangian—then derive the conservation equations that form the basis for all CFD simulations, and finally discretize them for numerical computation on structured meshes.

---

# 1. Eulerian and Lagrangian Views in Fluid Mechanics

Fluid motion can be described by following individual material particles or by observing what happens at locations in space. These are the **Lagrangian** and **Eulerian** viewpoints, respectively. They describe the same flow but use different ways to identify where and when a property is observed.

## 1.1 Lagrangian description

In solid mechanics, it is common to identify a material point in an undeformed reference configuration and follow its displacement as the body deforms. The Lagrangian description of a fluid starts with the same idea: label a fluid particle and follow it as it moves. A fluid particle here means a small material parcel, not necessarily a molecule or a suspended solid particle.

Let $\mathbf{X}$ label a particle by its position at a reference time $t_0$. Its position at a later time is given by the motion or trajectory

$$
\mathbf{x}=\boldsymbol{\chi}(\mathbf{X},t)  \qquad (1)
$$

In Eq. (1), $\boldsymbol{\chi}(\mathbf{X},t_0)=\mathbf{X}$. Keeping $\mathbf{X}$ fixed follows the same particle. Its velocity is the time derivative of its position,

$$
\mathbf{v}(\mathbf{X},t)=\frac{\partial\boldsymbol{\chi}}{\partial t}(\mathbf{X},t)  \qquad (2)
$$

In Eq. (2), $\mathbf{v}$ is the particle velocity. A property such as temperature can similarly be recorded as a particle history $\phi_L(\mathbf{X},t)$. Its time derivative at fixed $\mathbf{X}$ describes the change experienced by that particle. A material volume contains the same fluid particles as it moves and deforms, so no advective mass crosses its boundary. Heat or other quantities can still cross the boundary by non-advective processes, and sources can act within the volume.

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

In Eq. (3), $\mathbf{u}$ is the Eulerian velocity. Density, pressure, temperature, and a transported scalar are likewise fields such as $\rho(\mathbf{x},t)$, $p(\mathbf{x},t)$, $T(\mathbf{x},t)$, and $\phi(\mathbf{x},t)$. The value $\phi(\mathbf{x}_0,t_0)$ is observed at the fixed location $\mathbf{x}_0$ at the instant $t_0$; it is the property of whichever particle is there at that instant.

The two descriptions meet at the particle's current position. Evaluating the Eulerian velocity and scalar fields along its trajectory gives the same velocity and property recorded in its Lagrangian history

$$
\mathbf{v}(\mathbf{X},t)=\mathbf{u}(\boldsymbol{\chi}(\mathbf{X},t),t)  \qquad (4)
$$

Similarly,

$$
\phi_L(\mathbf{X},t)=\phi(\boldsymbol{\chi}(\mathbf{X},t),t)  \qquad (5)
$$

Eq. (4) relates the velocity descriptions, and Eq. (5) relates the scalar descriptions. A fixed probe generally observes different particles over time. Thus $\partial\phi/\partial t$, the **local** or **Eulerian time derivative**, measures the change at a fixed position; the change experienced by one moving particle also depends on how the field varies along its path. The material derivative below makes that connection precise.

Fixed control volumes and stationary meshes also use the Eulerian viewpoint. Fluid crosses the faces of a finite-volume cell while the cell remains associated with the same region of space. Its conservation balance therefore accounts for accumulation inside the cell and fluxes through its boundary. This distinction is fundamental to conservation laws: a material volume allows us to focus on sources and non-advective (diffusive, radiative) fluxes without worrying about which particles are where. This balance—accumulation plus boundary fluxes—will be formalized as the scalar transport equation, which is derived in the following section.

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

Here, $\mathbf{u}\cdot\nabla$ is a single directional (or convective) derivative operator, not an ordinary product whose factors can be freely rearranged. It acts on the quantity written after it. For a two-dimensional velocity $\mathbf{u}=(u,v)$, $\mathbf{u}\cdot\nabla = u\frac{\partial}{\partial x}+v\frac{\partial}{\partial y}$. Thus, for a scalar $\phi$, $\mathbf{u}\cdot\nabla\phi = u\frac{\partial\phi}{\partial x}+v\frac{\partial\phi}{\partial y}$, which is a scalar. For a vector $\mathbf{a}=(a_1,a_2)$, the same operator acts componentwise: $\mathbf{u}\cdot\nabla\mathbf{a}=(\mathbf{u}\cdot\nabla a_1,\mathbf{u}\cdot\nabla a_2)$, which is a vector. The type of the operand determines the type of the result; in particular, $\mathbf{u}\cdot\nabla\mathbf{u}$ means that the operator acts on each component of the velocity vector. This is distinct from $\nabla\cdot\mathbf{u}$, which is the divergence of the velocity field. When learning the notation, it is helpful to read $\mathbf{u}\cdot\nabla\phi$ as "the operator $\mathbf{u}\cdot\nabla$ acting on $\phi$."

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
| Combined rate of change | Material derivative $D/Dt=\partial_t+\mathbf{u}\cdot\nabla$ | Direct time derivative of the particle property |
| Typical applications | CFD on fixed or moving meshes, probes, control-volume balances | Particle tracking, sprays, droplets, trajectories, fluid histories |

The choice concerns modeling and computation rather than the underlying physics. A flow solver may use Eulerian fields for pressure and velocity while also integrating Lagrangian particles through those fields. Conversely, particle measurements can be converted into Eulerian estimates by averaging observations over spatial cells. In CFD Toolkit, the finite-volume mesh and its cell-centered fields use the Eulerian viewpoint: each cell stores field values for a spatial region, and transport between cells is represented by face fluxes. The material derivative remains essential for interpreting the equations and for relating the balance over a fixed cell to the change experienced by the moving fluid.

To build conservation equations for a fixed finite-volume cell, we need a tool to convert between local spatial derivatives and boundary fluxes. The **divergence theorem** provides exactly this connection: it relates the integral of a divergence over a volume to the flux of a vector field through the volume's boundary. This theorem is the mathematical foundation for finite-volume formulation and is introduced in the next section.



## 2. The Divergence Theorem

The divergence theorem, also known as Gauss's theorem, relates the behavior of a vector field inside a volume to its flux through the volume's boundary. For a vector field $\mathbf{F}$ defined on a volume $V$ with closed boundary $\partial V$, it states that

$$
\int_V \nabla \cdot \mathbf{F}\mkern3mu\mathrm{d}V = \oint_{\partial V} \mathbf{F} \cdot \mathbf{n}\mkern3mu\mathrm{d}A  \qquad (10)
$$

In Eq. (10), $\mathbf{n}$ is the **outward unit normal** to the boundary, and $\mathbf{F} \cdot \mathbf{n}$ is the outward flux per unit area. The theorem applies when $V$ has a piecewise smooth boundary and $\mathbf{F}$ has continuous first derivatives in a region containing $V$. Flux leaving the volume is positive; flux entering it is negative. The surface integral therefore measures the **net outward flux**, accounting for both inflow and outflow.

**Divergence in Cartesian coordinates** is computed as

$$
\nabla \cdot \mathbf{F} = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y} + \frac{\partial F_z}{\partial z}  \qquad (11)
$$

The divergence measures the local net outward flux per unit volume. A positive divergence indicates excess outward flux; a negative divergence indicates excess inward flux. Equation (10) states that integrating this local imbalance over the entire volume equals the net flux crossing its boundary. For example, if $\mathbf{F}=\rho\mathbf{u}$ is mass flux (density times velocity), then $\nabla\cdot(\rho\mathbf{u})$ has units of mass per unit volume per unit time, and the surface integral is the net mass flow rate out of $V$.

**One-dimensional form** reduces the theorem to the fundamental theorem of calculus. For an interval $[a,b]$ with $a<b$ and a flux component $F_x$,

$$
\int_a^b \frac{\mathrm{d}F_x}{\mathrm{d}x}\mkern3mu\mathrm{d}x = F_x(b)-F_x(a)  \qquad (12)
$$

The signs in Eq. (12) follow from outward normals: $n(a)=-1$ (pointing left) and $n(b)=+1$ (pointing right). With a constant cross-sectional area $A$, the corresponding volume integral is $A[F_x(b)-F_x(a)]$, expressing the net flow out of the interval.

## 3. Derivation of the Conservative Scalar Transport Equation

### 3.1 What is "scalar transport"? A conceptual overview

Imagine a river carrying sediment or pollution. The amount of sediment at any location depends on two things:

1. **How much sediment is locally accumulating or depleting?** This is the temporal change.
2. **How much sediment flows in and out through the boundaries?** This is the spatial transport.

A **scalar transport equation** formalizes this idea. It balances the rate of change of some quantity inside a region against the fluxes of that quantity crossing the region's boundary. The "scalar" means we are tracking a single quantity—not a vector like velocity, but a simple number like temperature, concentration, or energy density.

In a **fixed control volume** (a spatial region that doesn't move or deform), the fluid and its carried quantities flow in and out. We ask: *How does the total amount of a transported quantity inside this volume change over time?* The answer is: by accumulation or depletion inside the volume, and by net inflow or outflow across its surface.

This balance is fundamental. It applies to:
- **Temperature** in a heated or cooled region
- **Species concentration** in a reacting or mixing flow  
- **Suspended particles** drifting in a current
- **Kinetic energy** carried by moving fluid

A scalar transport equation gives us the mathematical language to describe all of these.

### 3.2 Setting up the balance: defining intensive and extensive properties

To write a transport equation, we need to distinguish between two related quantities:

- **Extensive property** $\Phi$ (uppercase): the total amount of something in a volume. For example, the total thermal energy in a cell, or the total mass of a pollutant.
- **Intensive property** $\phi$ (lowercase): the amount *per unit mass* of fluid. For example, specific thermal energy (joules per kilogram), or mass fraction of a pollutant (kilograms of pollutant per kilogram of fluid).

The intensive property is what we usually call the "scalar field" and what a simulation stores at each grid point. If a fluid parcel of mass $m$ contains total energy $\Phi$, then its specific energy is

$$
\phi = \frac{\Phi}{m}
$$

Similarly, if the fluid has density $\rho(\mathbf{x},t)$ at a location, then the amount of that quantity per unit *volume* at that location is

$$
\rho(\mathbf{x},t)\,\phi(\mathbf{x},t)
$$

This volumetric density $\rho\phi$ is what appears in conservation equations. The total extensive property inside a control volume $V$ is then

$$
\Phi_{\text{total}} = \int_V \rho(\mathbf{x},t)\,\phi(\mathbf{x},t)\,\mathrm{d}V
$$

### 3.3 The transport balance over a fixed control volume

Consider a fixed (non-moving) control volume $V$ bounded by a closed surface $\partial V$ with outward unit normal $\mathbf{n}$. The fluid carrying the scalar $\phi$ flows through this volume. We ask: **How does the total amount $\Phi_{\text{total}}$ inside the volume change?**

The answer has three parts:

1. **Local sources or sinks inside the volume**: Chemical reactions, phase changes, or external heating can create or destroy the quantity. We denote the source term per unit volume as $S_\phi(\mathbf{x},t)$.

2. **Net flux across the boundary**: The scalar $\phi$ can cross the boundary $\partial V$ by two distinct mechanisms:

   **a) Convective transport**: Fluid carrying $\phi$ flows in and out through $\partial V$. The convective flux (amount crossing per unit area per unit time) is $\rho\phi\mathbf{u}$. The net convective outflow is
   
   $$
   \text{Convective outflow} = \oint_{\partial V} \rho\phi(\mathbf{u}\cdot\mathbf{n})\,\mathrm{d}A
   $$

   **b) Diffusive transport**: Even in stationary fluid, $\phi$ can diffuse from regions of high concentration to low concentration (or high temperature to low, etc.). We denote the diffusive flux vector by $\mathbf{j}_\phi$. The net diffusive outflow is
   
   $$
   \text{Diffusive outflow} = \oint_{\partial V} \mathbf{j}_\phi \cdot\mathbf{n}\,\mathrm{d}A
   $$
   
   The specific form of $\mathbf{j}_\phi$ depends on the transport mechanism and will be discussed later. For now, we treat it as a general flux vector.

   The **total flux** is the sum of convection and diffusion. If this sum is positive, more quantity leaves than enters; if negative, more enters than leaves.

The **conservation balance** states that the rate of change of the total quantity inside equals minus the net outflow (convection + diffusion) plus the sources:

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V = -\oint_{\partial V} \rho\phi(\mathbf{u}\cdot\mathbf{n})\,\mathrm{d}A - \oint_{\partial V} \mathbf{j}_\phi \cdot\mathbf{n}\,\mathrm{d}A + \int_V S_\phi\,\mathrm{d}V  \qquad (13)
$$

or more compactly,

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V = -\oint_{\partial V} \left[\rho\phi\mathbf{u} + \mathbf{j}_\phi\right] \cdot\mathbf{n}\,\mathrm{d}A + \int_V S_\phi\,\mathrm{d}V  \qquad (14)
$$

This is the **integral form** of the scalar transport equation. The first surface integral accounts for convective transport with the bulk flow; the second accounts for diffusive transport. The minus signs indicate that outflow (positive flux dotted with outward normal) reduces the amount inside the volume. The next sections will convert this integral form into a local differential equation using the divergence theorem, and then specify the constitutive model for $\mathbf{j}_\phi$.



## 4. Modeling diffusive flux: the gradient-diffusion hypothesis

We ended Section 3 with the balance equation in terms of a general diffusive flux vector $\mathbf{j}_\phi$. Now we must specify what $\mathbf{j}_\phi$ is. The choice is not dictated by conservation alone—it is a **constitutive model**, an assumption about the material property.

### 4.1 Why does diffusion point down the gradient?

The fundamental observation is that substances diffuse from regions of high concentration to low concentration, or heat flows from hot to cold. Mathematically, this means the diffusive flux should be **opposite** to $\nabla\phi$. If $\nabla\phi$ points toward increasing $\phi$ (uphill), then the flux should point downhill.

The **gradient-diffusion hypothesis** (or Fick's law, Fourier's law, or Newton's law of viscosity, depending on the application) models this behavior as a linear relationship:

$$
\mathbf{j}_\phi = -\Gamma_\phi\nabla\phi, \qquad \Gamma_\phi \geq 0  \qquad (15)
$$

In Eq. (15), $\Gamma_\phi$ is the **effective diffusion coefficient** (or diffusivity, conductivity, or viscosity, depending on context). The coefficient is non-negative: $\Gamma_\phi \geq 0$. The minus sign is *part of the definition* of this model—it ensures that flux flows down the gradient.

**Why the minus sign matters:**

Consider a one-dimensional example. If $\phi$ increases in the $+x$ direction, then $\frac{\partial\phi}{\partial x} > 0$. The gradient $\nabla\phi$ points in the $+x$ direction (uphill). But physically, diffusion should carry $\phi$ from high to low, i.e., in the $-x$ direction. The minus sign in Eq. (15) achieves this: $j_{\phi,x} = -\Gamma_\phi\frac{\partial\phi}{\partial x} < 0$, pointing downhill.

This minus sign is **intrinsic to the physics**, not a sign that appears later in the conservation equation. It prevents us from confusing two distinct things:
- The minus sign in Fick's law (the diffusive flux is opposite to the gradient)
- The minus sign that appears because we are computing net *outflow* (which reduces the amount inside)

### 4.2 From integral form to differential form

Substituting Eq. (15) into the integral balance from Section 3, Eq. (14):

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V = -\oint_{\partial V} \rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A - \oint_{\partial V} (-\Gamma_\phi\nabla\phi) \cdot\mathbf{n}\,\mathrm{d}A + \int_V S_\phi\,\mathrm{d}V
$$

Notice: the diffusive flux is $-\Gamma_\phi\nabla\phi$, so its outward flux through the boundary is $(-\Gamma_\phi\nabla\phi) \cdot\mathbf{n}$. Using the divergence theorem on each surface integral and converting to a volume integral over an arbitrary control volume, we obtain the **local differential form**:

$$
\boxed{\frac{\partial(\rho\phi)}{\partial t} + \nabla\cdot(\rho\phi\mathbf{u}) = \nabla\cdot(\Gamma_\phi\nabla\phi) + S_\phi}  \qquad (16)
$$

This is the **conservative scalar transport equation**.

### 4.3 Interpreting the terms

Each term in Eq. (16) has a physical meaning:

- $\frac{\partial(\rho\phi)}{\partial t}$: **Transient accumulation**—the rate of increase of $\rho\phi$ at a fixed point.
- $\nabla\cdot(\rho\phi\mathbf{u})$: **Advective (convective) transport**—net outward flux of $\rho\phi$ carried by the flowing fluid.
- $\nabla\cdot(\Gamma_\phi\nabla\phi)$: **Diffusive transport**—net inward flux due to diffusion down the concentration gradient. (The double divergence can be expanded as $\nabla\cdot(\Gamma_\phi\nabla\phi) = \Gamma_\phi\nabla^2\phi + \nabla\Gamma_\phi\cdot\nabla\phi$ if the coefficient is spatially varying.)
- $S_\phi$: **Volumetric source or sink**—creation or destruction of the quantity per unit volume per unit time.

The minus sign that appeared in the diffusive flux, Eq. (15), is now *incorporated* into the divergence operator: $\nabla\cdot(-\Gamma_\phi\nabla\phi)$ becomes a positive contribution to the right-hand side, representing a net influx where the gradient is positive.

### 4.4 Units and coefficient interpretation

Using $Q$ to denote the unit dimension of the transported quantity, the units of each term are consistent:

- $[\rho\phi] = Q/\mathrm{m}^3$ (amount per unit volume)
- $[\rho\phi\mathbf{u}] = Q/(\mathrm{m}^2\,\mathrm{s})$ (flux)
- $[\Gamma_\phi\nabla\phi] = Q/(\mathrm{m}^2\,\mathrm{s})$ (flux)
- Every term in Eq. (16): $Q/(\mathrm{m}^3\,\mathrm{s})$ (rate per unit volume)

The units of $\Gamma_\phi$ depend on the definition of $\phi$:

- **For heat conduction** (with $\phi = T$, temperature): $\Gamma_\phi = k/\rho c_p$, where $k$ is thermal conductivity, $c_p$ is specific heat. Units: $\mathrm{m}^2/\mathrm{s}$.
- **For species transport** (with $\phi$ = mass fraction): $\Gamma_\phi = \rho D$, where $D$ is mass diffusivity. Units: $\mathrm{kg}/(\mathrm{m}\,\mathrm{s})$.
- **For momentum** (with $\phi = u_i$, a velocity component): $\Gamma_\phi = \mu + \mu_t$, where $\mu$ is dynamic viscosity and $\mu_t$ is eddy viscosity. Units: $\mathrm{kg}/(\mathrm{m}\,\mathrm{s})$.

The coefficient may vary in space or time. It must remain *inside* the divergence operator when spatially varying, to preserve conservation.

### 4.5 Remark on the constitutive assumption

Equation (15), the gradient-diffusion model, is a **constitutive assumption**, not a consequence of conservation laws. It is a phenomenological law that works well for many flows, but it is not universal. Some flows exhibit non-Fickian or anisotropic diffusion, requiring more complex models (e.g., tensor diffusivity, non-local effects). For the purposes of this introduction, the linear gradient-diffusion model is sufficient and standard.





