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


# 5. The Integral Form of the Scalar Transport Equation

The differential form of the scalar transport equation, Eq. (16), is local: it describes how $\phi$ changes at a single point in space. To build a numerical method, we need a form that is **global**—describing how $\phi$ changes over a finite region. This is the integral form, obtained by integrating the differential equation over a fixed control volume.

## 5.1 Integration over a fixed control volume

Consider a fixed, non-moving control volume $V_P$ with closed boundary $\partial V_P$ and outward unit normal $\mathbf{n}$. Integrating the differential scalar transport equation, Eq. (16), over this volume:

$$
\int_{V_P}\frac{\partial(\rho\phi)}{\partial t}\,\mathrm{d}V + \int_{V_P}\nabla\cdot(\rho\phi\mathbf{u})\,\mathrm{d}V + \int_{V_P}\nabla\cdot\mathbf{j}_\phi\,\mathrm{d}V = \int_{V_P}S_\phi\,\mathrm{d}V  \qquad (17)
$$

Notice: we have deliberately kept $\mathbf{j}_\phi$ in its general form (not yet substituting the gradient-diffusion model). This will be important when we discretize later.

## 5.2 Applying the divergence theorem

The divergence theorem (Section 2) allows us to convert volume integrals of divergences into surface integrals of fluxes. For the first divergence term (accumulation):

$$
\int_{V_P}\frac{\partial(\rho\phi)}{\partial t}\,\mathrm{d}V = \frac{\mathrm{d}}{\mathrm{d}t}\int_{V_P}\rho\phi\,\mathrm{d}V  \qquad \text{(assuming smooth fields)}
$$

For the second term (advective flux):

$$
\int_{V_P}\nabla\cdot(\rho\phi\mathbf{u})\,\mathrm{d}V = \oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A
$$

For the third term (non-advective or diffusive flux):

$$
\int_{V_P}\nabla\cdot\mathbf{j}_\phi\,\mathrm{d}V = \oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A
$$

Substituting these into Eq. (17) gives the **integral (global) form** of the scalar transport equation:

$$
\boxed{\frac{\mathrm{d}}{\mathrm{d}t}\int_{V_P}\rho\phi\,\mathrm{d}V + \oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A + \oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A = \int_{V_P}S_\phi\,\mathrm{d}V}  \qquad (18)
$$

This equation is the **foundation of the finite-volume method**.

## 5.3 Physical interpretation of the integral form

Equation (18) expresses the balance for a finite volume in the clearest possible way:

$$
\text{Rate of accumulation} + \text{Advective outflow} + \text{Diffusive outflow} = \text{Source}
$$

- $\frac{\mathrm{d}}{\mathrm{d}t}\int_{V_P}\rho\phi\,\mathrm{d}V$: **Accumulation**—how fast the total amount of $\phi$ (weighted by density) inside the volume is changing.

- $\oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A$: **Advective (convective) outflow**—how much $\phi$ is carried out by the flowing fluid. When this is positive, more $\phi$ leaves than enters; when negative, more enters than leaves.

- $\oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A$: **Non-advective (diffusive) outflow**—how much $\phi$ diffuses or conducts through the boundary. This is a flux independent of fluid motion.

- $\int_{V_P}S_\phi\,\mathrm{d}V$: **Integrated source**—the total amount of $\phi$ created or destroyed inside the volume per unit time (by reaction, heat generation, etc.).

## 5.4 Role of the general flux $\mathbf{j}_\phi$

In Eq. (18), we have deliberately written the diffusive flux in its general form $\mathbf{j}_\phi$ rather than substituting $\mathbf{j}_\phi = -\Gamma_\phi\nabla\phi$ (the gradient-diffusion model from Section 4). Why?

1. **Separation of concerns**: The integral form captures the universal principle of conservation. It applies regardless of *how* we model diffusion.

2. **Numerical flexibility**: When we discretize in later sections, it will be convenient to work with $\mathbf{j}_\phi$ as an abstract flux. Only then do we specify how to compute it at mesh faces.

3. **Clarity**: Keeping $\mathbf{j}_\phi$ general makes it obvious that we are dealing with a balance equation, not a specific material model.

The substitution $\mathbf{j}_\phi = -\Gamma_\phi\nabla\phi$ can always be made *after* discretization if needed, but starting with the general form keeps the derivation transparent.


---

# 6. Introduction to the Finite-Volume Method

## 6.1 What is the finite-volume method, and why do we use it?

The differential form of the transport equation (Eq. 16) is a *local* equation: it holds at every point in the domain. To solve it numerically, we could try to approximate derivatives directly at each grid point (finite-difference method) or expand the solution in basis functions (finite-element or spectral methods). 

The **finite-volume method** (FVM) takes a different approach: it integrates the transport equation over a large number of small, non-overlapping volumes that tile the domain. Within each volume, the integral equation (Eq. 18) becomes a statement about the fluxes crossing the volume's boundaries and any sources within it. By assembling these volume-wise balances, we construct a system of equations for the volume-averaged values of $\phi$.

**Why choose FVM?**

- **Physical fidelity**: The integral form (Eq. 18) is a direct statement of conservation—no approximation is needed to arrive at it. Mass, momentum, energy, and species are automatically conserved within each volume.

- **Geometric flexibility**: FVM works naturally on unstructured meshes, making it suitable for complex geometries.

- **Intuitive discretization**: At each volume, we ask: "How much $\phi$ flows in, flows out, and is created or destroyed?" This is straightforward to implement.

- **Robustness**: The method is stable and converges reliably on coarse meshes.

## 6.2 Mesh partitioning and cell-centered storage

To apply FVM, we partition the domain into $N_{\text{cell}}$ non-overlapping control volumes (cells). We store the value of $\phi$ at the center of each cell. This is called a **colocated grid** or **cell-centered arrangement**. 

For a one-dimensional mesh, imagine dividing a line segment into $N$ cells. For a three-dimensional mesh, we partition the volume into hexahedra (or tetrahedra, prisms, pyramids, etc.). Each cell $P$ has:

- A cell center (the location where $\phi_P$ is stored)
- A set of **faces**: the geometric boundaries it shares with neighboring cells
- Cell neighbors $N$: cells that share a face with cell $P$

For each face shared between cells $P$ and $N$:
- An outward normal from $P$'s perspective (pointing toward $N$)
- A face area $A_f$
- An outward normal from $N$'s perspective (pointing toward $P$)

This connectivity information—which cells neighbor which, and the geometry of shared faces—is essential to FVM and is managed by the mesh data structure.

## 6.3 Discretizing Eq. (18): the basic idea (without details)

Equation (18) holds for any volume $V_P$. When we apply it to a single mesh cell, we obtain a balance equation for that cell. The key steps (which we will develop in detail in later sections) are:

1. **Approximate the volume integral of accumulation**: Replace $\frac{\mathrm{d}}{\mathrm{d}t}\int_{V_P}\rho\phi\,\mathrm{d}V$ with an expression involving the time derivative of $\phi_P$ and cell volume.

2. **Approximate the surface integrals over cell faces**: The integral $\oint_{\partial V_P}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A$ is a sum over the cell's faces. On each face, the integrand is approximated as a function of $\phi$ at that face and cell volumes on either side.

3. **Approximate the source integral**: Replace $\int_{V_P}S_\phi\,\mathrm{d}V$ with an approximation based on $S_\phi$ evaluated at the cell center.

Carrying out these approximations yields a system of **ordinary differential equations (ODEs)** in time:

$$
V_P \frac{\mathrm{d}}{\mathrm{d}t}(\rho\phi)_P + \sum_{\text{faces of } P} \left[\text{Advective flux} + \text{Diffusive flux}\right] = \text{Source}
$$

where the sum is over all faces bounding cell $P$. This ODE can then be integrated forward in time using standard time-stepping schemes (Euler, Runge-Kutta, implicit methods, etc.).

## 6.4 Why we keep $\mathbf{j}_\phi$ general during discretization

When we discretize the diffusive flux term $\oint_{\partial V_P}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A$, we need to evaluate $\mathbf{j}_\phi$ at the cell face. 

If we had already substituted the gradient-diffusion model $\mathbf{j}_\phi = -\Gamma_\phi\nabla\phi$, the discretization would become cumbersome: we would need to compute gradients at faces, requiring interpolation from cell centers. 

By keeping $\mathbf{j}_\phi$ as a placeholder, the discretization is cleaner:

1. We first develop the structure: how to compute advective flux, how to sum over faces, etc.
2. Only then do we specify *how* to compute the diffusive flux at a face.

When we need to assemble code or documentation for specific applications (heat conduction, species transport, momentum), we substitute the appropriate constitutive model.


# 7. Computational Domain in the CFD Toolkit

Before discretization, the computational domain specifies the region on which the physics is defined. Unlike the mesh , which subdivides this region into cells, the domain specifies only the bounds and validates geometric consistency. The CFD Toolkit represents domains as Cartesian products of one-dimensional intervals, enabling unified handling in 1D, 2D, and 3D cases. Each axis interval is validated independently, ensuring finite extents and strictly increasing bounds.

## 7.1 Domain Geometry

### 7.1.1 One-Dimensional Domain

> **C++ Implementation References**
>   - `Domain1D Class` — [README](/Documents/Domain_CPP/Domain1D_CPP.md) · [domain1d.hpp](/include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](/src/geometry/domain/domain1d.cpp)

In one dimension, the domain is specified by a single closed coordinate interval:

$$
\Omega_1=[x_0,x_1],\qquad -\infty<x_0<x_1<+\infty.
$$

The endpoints have dimensions of length, and their geometric separation is $x_1-x_0>0$. A one-dimensional domain can be constructed in three ways:

1. **From a length alone**, with the starting coordinate taken as zero:
   $$
   \Omega_1 = [0, L].
   $$

2. **From explicit start and end coordinates**:
   $$
   \Omega_1 = [x_0, x_1].
   $$

3. **From a starting coordinate and a requested length**:
   $$
   x_1 = \operatorname{fl}(x_0 + L_{\mathrm{req}}),
   $$
   where $\operatorname{fl}$ denotes the floating-point result. This construction is detailed in Section 7.2.

### 7.1.2 Two-Dimensional Domain

> **C++ Implementation References**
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

### 7.1.3 Three-Dimensional Domain

> **C++ Implementation References**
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

## 7.2 Represented Bounds and Extents

An axis interval can be specified by its two endpoints or by a starting coordinate and a requested length. When only a length is supplied, the starting coordinate is zero. Given a starting coordinate $x_0$ and a requested length $L_{\mathrm{req}}$, the stored endpoint and the represented extent are

$$
x_1=\operatorname{fl}(x_0+L_{\mathrm{req}}),
\qquad
L_{\mathrm{rep}}=\operatorname{fl}(x_1-x_0),
$$

where $\operatorname{fl}$ denotes the floating-point result of the enclosed operation. Because the endpoint is rounded before the extent is computed, $L_{\mathrm{rep}}$ can differ from $L_{\mathrm{req}}$.

For each axis, both endpoints and their floating-point difference must be finite, and the upper endpoint must be strictly greater than the lower endpoint. A requested length must also be finite and strictly positive. These conditions reject reversed bounds, non-finite endpoints or extents, and intervals that collapse when the computed endpoint rounds back to the starting coordinate. Such collapse can occur when the starting coordinate magnitude is much larger than the requested length ($|x_0| \gg L_{\mathrm{req}}$), causing the addition to lose precision and produce an endpoint indistinguishable from the start in floating-point representation.

**Example:** Suppose $x_0 = 10^{10}$ and $L_{\mathrm{req}} = 1.0$ (a very small length relative to the starting coordinate magnitude). In IEEE 754 double precision, the representable spacing near $10^{10}$ is approximately $2^{-43} \times 10^{10} \approx 1.14$. Therefore:

$$
x_1 = \operatorname{fl}(10^{10} + 1.0) = 10^{10},
$$

because the increment of $1.0$ is smaller than the spacing between representable values at that magnitude. The represented extent is then

$$
L_{\mathrm{rep}} = \operatorname{fl}(10^{10} - 10^{10}) = 0,
$$

which violates the constraint $L_{\mathrm{rep}} > 0$. The domain construction is therefore rejected with a validation error. This behavior protects downstream mesh generation from collapsing intervals that would produce zero-width cells or division by zero.

## 7.3 Domain Bounds, Membership, and Boundary Inclusion

A coordinate $x$ belongs to the one-dimensional domain $\Omega_1 = [x_0, x_1]$ if and only if

$$
x_0 \le x \le x_1.
$$

Non-finite values (NaN, $\pm\infty$) never belong to the domain. In two and three dimensions, a point belongs to the domain if and only if every coordinate satisfies the corresponding closed-interval comparison:

$$
\begin{aligned}
(x, y) &\in \Omega_2 \quad\Longleftrightarrow\quad x \in [x_0, x_1] \;\land\; y \in [y_0, y_1], \\
(x, y, z) &\in \Omega_3 \quad\Longleftrightarrow\quad x \in [x_0, x_1] \;\land\; y \in [y_0, y_1] \;\land\; z \in [z_0, z_1].
\end{aligned}
$$

No geometric tolerance is applied to these comparisons. Membership is determined by exact floating-point inequality tests.

The entire geometric boundary $\partial\Omega$ is therefore included in the domain: the endpoints in one dimension, the edges in two dimensions, and the faces in three dimensions, including their edges and corners. Membership classifies a point relative to the domain as a whole; it does not determine which finite-volume cell contains the point. Likewise, including the boundary does not prescribe a boundary condition, boundary value, or flux. Boundary conditions and their implementation are deferred to the discretized system.

## 7.4 Relationship to Mesh Construction

The domain bounds define the region available for meshing. They do not specify a mesh, a governing equation, or a discrete finite-volume system. When a mesh is constructed from a domain, the mesh captures an independent snapshot of the domain bounds at that moment. Later changes to the original domain object neither synchronize with nor invalidate the existing mesh. To use updated domain bounds, construct a new mesh from the mutated domain.

This snapshot design decouples domain specification from mesh lifecycle. Applications that iterate over different domain configurations can construct and discard multiple meshes without reference-counting or invalidation tracking. The domain object itself remains lightweight and stateless beyond its coordinate intervals.

## 7.5 Domain Mutation

Domain bounds can be updated after construction. Each update validates the new bounds independently using the same constraints described in Section 7.2. Invalid configurations are rejected, leaving the domain unchanged. For updates that specify a new length while preserving a fixed starting coordinate, the endpoint is recomputed and validated using the same floating-point rounding and finite-extent contracts as initial construction.

Domain mutations operate on the domain object itself. As noted in Section 7.4, these mutations do not propagate to previously constructed meshes or other objects that captured the domain bounds at an earlier time. Applications that need to use updated domain bounds must explicitly construct new mesh or solver objects with the mutated domain.

One-dimensional domains support all mutation operations: updating both bounds, updating a single bound, or updating the length while preserving the starting coordinate. Two- and three-dimensional domains support updates to individual axis domains or to all axes simultaneously. All mutation methods re-validate the resulting configuration before committing any changes. If validation fails, the entire mutation is rejected and the domain remains in its prior state.

---

# Section 8: Computational Mesh

## 8.1 Finite-Volume Mesh: Discretizing the Continuum

In Section 7, we introduced the **computational domain**—a bounded spatial region $[x_0, x_1]$ representing the physical extent of our problem. The domain is a continuous geometric object; it contains infinitely many points and admits no notion of discrete storage or computation.

To solve the integral form of the transport equation numerically, we must **discretize** this continuum into a finite collection of **control volumes** (cells), each representing a small but finite region of the domain. This discrete structure is called the **computational mesh**.

### Mesh as a Partitioning

A finite-volume mesh partitions the domain into $N$ non-overlapping cells:

$$
[x_0, x_1] = \bigcup_{p=0}^{N-1} \Omega_p
$$

where:
- $\Omega_p$ is the **cell** (control volume) with index $p$
- Cells do not overlap: $\Omega_p \cap \Omega_q = \emptyset$ for $p \neq q$ (except at shared boundaries of measure zero)
- Cell interiors cover the entire domain

Each cell $\Omega_p$ is bounded by **faces**—geometric surfaces where fluxes are computed. In one dimension, a face is simply a point; in higher dimensions, faces are line segments (2D) or polygons (3D).

### Cell-Centered Storage

Field variables (temperature, velocity, concentration) are stored at the **cell center** $\mathbf{x}_p$, a representative point within $\Omega_p$. The value $\phi_p$ represents the average or point value of $\phi$ over the cell:

$$
\phi_p \approx \frac{1}{|\Omega_p|} \int_{\Omega_p} \phi \, dV
$$

This **cell-centered** approach differs from node-based methods (finite elements, finite differences), where values are stored at vertices or grid points. Cell-centered storage is natural for conservative finite-volume methods because:
- Cells are the fundamental integration volumes in the integral transport equation
- Conservation is enforced directly on each cell
- Fluxes between cells are well-defined without interpolation ambiguity

---

## 8.2 Why Face-Based Discretization?

Before detailing the mesh structure, we address a fundamental design choice: should flux computations iterate over **cells** or over **faces**?

### Cell-Based Approach (Traditional)

In a cell-based formulation:
1. Loop over all cells $p = 0, 1, \ldots, N-1$
2. For each cell, identify its bounding faces
3. For each face, compute the flux contribution to cell $p$
4. Accumulate flux contributions into the cell's balance equation

**Problem:** When two adjacent cells share a face, the flux across that face is computed **twice**—once for each cell. This doubles the computational cost and introduces potential inconsistencies:
- If the flux computation involves interpolation or gradient reconstruction, slight differences in the two evaluations can violate conservation
- Maintaining sign consistency (flux out of one cell = flux into the neighbor) requires careful bookkeeping

### Face-Based Approach (Modern FVM)

In a face-based formulation:
1. Loop over all **internal faces** $f = 1, 2, \ldots, N-1$ (faces shared by two cells)
2. For each face, compute the flux **once**
3. Add the flux contribution to both adjacent cells with appropriate signs
4. Treat boundary faces separately (loop over $f = 0$ and $f = N$)

**Advantages:**
- **Flux computed once per face:** Factor-of-two speedup for flux-intensive operations (gradient reconstruction, limiter evaluation)
- **Automatic conservation:** Since the same flux value is added to both cells (with opposite signs), conservation is guaranteed by construction
- **Unambiguous orientation:** Each face has a designated **normal direction** independent of which cell we are currently processing
- **Natural boundary treatment:** Boundary faces (with only one adjacent cell) are handled separately, making boundary conditions explicit
- **Extension to unstructured meshes:** In 2D/3D, faces are irregular polygons, and cell-based iteration becomes unwieldy

The face-based approach is used by OpenFOAM, SU2, and most modern CFD codes. It is the foundation of our toolkit's discretization strategy.

---

## 8.3 One-Dimensional Mesh Structure

### Face and Cell Numbering

Consider a one-dimensional domain $[x_0, x_1]$ discretized into $N$ cells. The mesh consists of:
- **$N+1$ faces**: $f = 0, 1, 2, \ldots, N$
- **$N$ cells**: $p = 0, 1, 2, \ldots, N-1$

Each cell $p$ occupies the interval $[x_f^p, x_f^{p+1}]$, bounded by faces $f = p$ (left face) and $f = p+1$ (right face):

```
Domain: [x₀, x₁]

Faces:     f=0        f=1        f=2        f=3              f=N
           |          |          |          |                |
           x₀                                                 x₁
           
Cells:        [  p=0  |  p=1   |   p=2   | ··· |  p=N-1  ]
```

**Key observations:**
1. Face $f=0$ is the **lower boundary** (left endpoint $x_0$)
2. Face $f=N$ is the **upper boundary** (right endpoint $x_1$)
3. Faces $f=1, 2, \ldots, N-1$ are **internal faces** (shared by two cells)
4. Cell $p$ is bounded by faces $p$ and $p+1$

### Internal vs. Boundary Faces

The distinction between internal and boundary faces is fundamental:

**Internal face** $f \in \{1, 2, \ldots, N-1\}$:
- Shared by two cells: cell $p=f-1$ (lower-indexed) and cell $p=f$ (higher-indexed)
- Flux across this face contributes to both cells' balance equations
- Flux is computed from interior field values using gradient approximation

**Boundary face** $f \in \{0, N\}$:
- Adjacent to only one cell: cell $p=0$ (for $f=0$) or cell $p=N-1$ (for $f=N$)
- Flux is determined by the **boundary condition** (Dirichlet, Neumann, Robin, or mixed)
- May involve prescribed values, external gradients, or coupled physics at the boundary

This classification enables the face-based loop structure:
```
for f = 1 to N-1:  // Internal faces
    compute flux from adjacent cells
    add to cell[f-1] and cell[f]

for f in {0, N}:   // Boundary faces
    apply boundary condition
    add to cell[0] or cell[N-1]
```

---

## 8.4 Owner and Neighbour Convention

To implement face-based discretization, we must designate **which cell is on which side** of each face. This is encoded in the **owner-neighbour relationship**.

### Definitions

For an internal face $f \in \{1, 2, \ldots, N-1\}$:

- **Owner cell**: The cell with the **lower index**, $O(f) = f - 1$
- **Neighbour cell**: The cell with the **higher index**, $N(f) = f$

For example:
- Face $f=1$: owner = cell 0, neighbour = cell 1
- Face $f=2$: owner = cell 1, neighbour = cell 2
- Face $f=k$: owner = cell $k-1$, neighbour = cell $k$

**Why this choice?** 
- In a structured 1D mesh with cells numbered left-to-right, the owner is naturally the cell to the left (lower $x$-coordinate) and the neighbour is to the right (higher $x$-coordinate)
- This convention generalizes to unstructured meshes (2D/3D) where "left" and "right" have no geometric meaning, but "lower index" and "higher index" remain well-defined

### Role in Flux Computation

The owner-neighbour relationship determines:

1. **Flux direction convention**: The face normal vector points **from owner to neighbour**
2. **Upwinding**: For advection schemes, the upwind direction is determined by the velocity sign relative to the owner → neighbour direction
3. **Gradient evaluation**: The gradient at the face is approximated as:
   $$
   \left. \frac{\partial \phi}{\partial x} \right|_f \approx \frac{\phi_N - \phi_O}{d_{ON}}
   $$
   where $d_{ON}$ is the distance between the owner and neighbour cell centers

**Example:**

Consider three cells with temperature distribution:

```
Cell 0: T₀ = 300 K  |  Cell 1: T₁ = 400 K  |  Cell 2: T₂ = 350 K
        Face 0            Face 1                   Face 2            Face 3
     (boundary)         (internal)               (internal)       (boundary)
```

**At face $f=1$:**
- Owner = cell 0 ($T_O = 300$ K)
- Neighbour = cell 1 ($T_N = 400$ K)
- Gradient: $(T_N - T_O) / d_{01} = (400 - 300) / d_{01} > 0$ (temperature increases from owner to neighbour)
- Diffusive flux (from Fourier's law): $q = -k \nabla T$ points from high to low temperature, i.e., **from neighbour to owner** (into cell 0, out of cell 1)

**At face $f=2$:**
- Owner = cell 1 ($T_O = 400$ K)
- Neighbour = cell 2 ($T_N = 350$ K)
- Gradient: $(T_N - T_O) / d_{12} = (350 - 400) / d_{12} < 0$
- Diffusive flux points **from owner to neighbour** (out of cell 1, into cell 2)

The owner-neighbour convention provides an **unambiguous reference frame** for all flux calculations, independent of the physical direction of the flux.

---

## 8.5 Face Orientation and Surface Vectors

### Normal Vector Convention

Each face $f$ has an associated **surface normal vector** $\mathbf{S}_f$ that:
1. Points **from the owner cell to the neighbour cell**
2. Has magnitude equal to the face area

In one dimension:
- Direction: Always $+\hat{x}$ (since owner is lower-indexed, hence spatially to the left)
- Magnitude: Face area $A_f$ (typically 1.0 for unit cross-sectional area)
- Result: $\mathbf{S}_f = A_f \, \hat{x} = 1.0 \, \hat{x}$ for 1D meshes with unit cross-section

**Why encode both direction and magnitude?**
- In 2D/3D, the face area and orientation are both geometric properties that vary between faces
- Combining them into a single vector $\mathbf{S}_f$ simplifies flux formulas: $\text{flux} = \mathbf{j} \cdot \mathbf{S}_f$ automatically includes the area factor

### Owner and Neighbour Perspectives

A single face connects two cells, but each cell perceives the face differently:

- **From the owner's perspective**: The face is an **outflow boundary** (normal points **outward**)
  - $\mathbf{S}_f^{\text{owner}} = \mathbf{S}_f$ (points away from owner, toward neighbour)

- **From the neighbour's perspective**: The face is an **inflow boundary** (normal points **inward**)
  - $\mathbf{S}_f^{\text{neighbour}} = -\mathbf{S}_f$ (points into neighbour, away from owner)

This sign flip is **automatic** when assembling the system matrix: a flux term $\mathbf{j} \cdot \mathbf{S}_f$ appears with a **positive sign** in the owner's balance equation (flux leaving the cell) and a **negative sign** in the neighbour's equation (flux entering the cell).

**Flux conservation identity:**

$$
\text{Flux out of owner} = -(\text{Flux into neighbour})
$$

This guarantees that the total flux across the face sums to zero when both cells are considered—an exact conservation property.

### Distance Metrics

For gradient and flux computations, we need geometric distances:

1. **$d_{ON}$**: Distance between owner and neighbour cell centers
   $$
   d_{ON} = |\mathbf{x}_N - \mathbf{x}_O|
   $$

2. **$\mathbf{e}_{ON}$**: Unit vector from owner to neighbour
   $$
   \mathbf{e}_{ON} = \frac{\mathbf{x}_N - \mathbf{x}_O}{d_{ON}}
   $$
   In 1D: $\mathbf{e}_{ON} = +1$ (always points in $+\hat{x}$ direction)

3. **$d_f^O$**: Distance from owner center to face $f$
4. **$d_f^N$**: Distance from neighbour center to face $f$

These distances appear in gradient approximations and interpolation weights. For uniform meshes, $d_f^O = d_f^N = \Delta x / 2$, but for graded meshes, they differ.

**Example: Gradient at a face**

Using central differencing:
$$
\left. \frac{\partial \phi}{\partial x} \right|_f = \frac{\phi_N - \phi_O}{d_{ON}}
$$

This approximation is second-order accurate for smooth fields: truncation error $\mathcal{O}(\Delta x^2)$.

---

## 8.6 Mesh Geometry: Centers, Volumes, and Areas

### Cell Center

The **cell center** $\mathbf{x}_p$ is the representative point where field values are stored. For a one-dimensional cell $[x_f^p, x_f^{p+1}]$, the center is typically the geometric midpoint:

$$
x_p = \frac{x_f^p + x_f^{p+1}}{2}
$$

**Why the midpoint?**
- Minimizes truncation error for central-difference gradient approximations
- Symmetric placement ensures that interpolation from cell centers to faces has balanced weights
- For arbitrary non-uniform cells, the midpoint is well-defined and stable under IEEE 754 arithmetic (via `std::midpoint()`)

**Alternative definitions** (not used in this toolkit):
- Volume-weighted centroid (identical to midpoint in 1D)
- Area-weighted centroid (relevant in 2D/3D for irregular cells)

### Cell Volume

The **cell volume** $V_p$ is the integral measure of the cell:

$$
V_p = \int_{\Omega_p} dV
$$

In one dimension with unit cross-sectional area:

$$
V_p = x_f^{p+1} - x_f^p = \Delta x_p
$$

This is simply the **cell width**. For a mesh with $N$ cells spanning $[x_0, x_1]$:

$$
\sum_{p=0}^{N-1} V_p = x_1 - x_0 = L \quad \text{(total domain length)}
$$

### Face Area

The **face area** $A_f$ is the surface measure of face $f$. In one dimension:

$$
A_f = 1.0 \quad \text{(unit cross-sectional area)}
$$

This assumes that the domain has uniform cross-section in the transverse directions (like a uniform pipe or channel). For variable cross-sections (e.g., a conical nozzle), $A_f$ would vary with position.

### Storage and Reuse

The mesh stores cell centers, volumes, and face areas in parallel arrays:

```
face_coords[f]        : x-coordinate of face f       (N+1 values)
cell_centers[p]       : x-coordinate of cell p       (N values)
cell_volumes[p]       : Volume (width) of cell p     (N values)
face_areas[f]         : Area of face f               (N+1 values)
```

**Why precompute?**
- Geometric queries are frequent: every flux evaluation, every residual computation
- Precomputed values are **exact** (computed once using high-precision arithmetic) and **consistent** (same value every query)
- Avoids recomputation overhead in tight loops

---

## 8.7 Mesh Grading: Adapting to Physical Scales

### Motivation: Non-Uniform Meshes

In many CFD problems, the solution exhibits **disparate length scales**:

- **Boundary layers** near walls: Steep velocity gradients confined to thin regions
- **Shear layers**: Narrow zones of rapid mixing between streams with different velocities
- **Shock waves**: Abrupt changes in flow properties over distances much smaller than the domain size
- **Far-field regions**: Smooth, slowly-varying flow that does not require fine resolution

A **uniform mesh** (all cells equal width) is inefficient:
- Wastes computational resources by over-resolving the far-field
- Under-resolves critical regions, leading to poor accuracy or non-convergence

A **graded mesh** (variable cell width) concentrates resolution where it is needed. This is achieved through a **geometric progression** of cell widths.

### Geometric Progression

A graded mesh follows a pattern where consecutive cell widths are related by a constant ratio $r$:

$$
\Delta x_{p+1} = r \cdot \Delta x_p
$$

Starting from an initial cell width $\Delta x_0$, this produces:

$$
\Delta x_0, \, r \Delta x_0, \, r^2 \Delta x_0, \, \ldots, \, r^{N-1} \Delta x_0
$$

The **growth factor** $r$ controls the transition rate:
- $r = 1$: Uniform mesh (all cells equal)
- $r > 1$: Cells grow in size (refined at the start, coarse at the end)
- $r < 1$: Cells shrink in size (coarse at the start, refined at the end)

**Total expansion ratio** $R$:

Instead of specifying $r$ directly, users typically specify the **total ratio** $R$—the ratio of the largest cell width to the smallest:

$$
R = \frac{\Delta x_{\max}}{\Delta x_{\min}}
$$

For a simple progression (e.g., Forward grading), $R = r^{N-1}$.

**Example:**

Domain $[0, 1]$, $N = 5$ cells, $R = 10$ (Forward grading):

```
Cell widths:  0.0416, 0.0738, 0.1312, 0.2334, 0.5200
Ratio:        0.5200 / 0.0416 ≈ 12.5 ≈ 10  (within floating-point precision)
```

### Grading Patterns

The toolkit supports five grading strategies, each tailored to specific physical scenarios:

1. **Uniform**: All cells equal width ($R = 1$)
   - Use: Baseline problems, convergence studies, uniform flow

2. **Forward**: Cells grow from start to end ($r > 1$)
   ```
   |--|----|----|------|  (fine → coarse)
   ```
   - Use: Boundary layer at inlet, flow entering from lower boundary

3. **Backward**: Cells shrink from start to end ($r < 1$)
   ```
   |------|----|----|--|  (coarse → fine)
   ```
   - Use: Boundary layer at outlet, flow exiting at upper boundary

4. **BothEnds**: Refined at both boundaries, coarse in the middle
   ```
   |--|----|----|--|  (symmetric V-shape)
   ```
   - Use: Channel flow with walls at both ends, boundary layers at both surfaces

5. **Center**: Refined at the center, coarse at boundaries
   ```
   |------|----|----|--|  (symmetric Λ-shape)
   ```
   - Use: Interior shear layer, shock wave, flame front at domain center

Each pattern is defined by an **exponent sequence** that determines the relative weight of each cell. The mathematical details are beyond the scope of this theory guide (see `GRADING1D_MATHEMATICS.md` for derivations).

**Physical guidance:**
- Choose the pattern based on **where gradients are expected**
- Use $R = 2$ to $5$ for mild refinement, $R = 10$ to $100$ for strong refinement
- Avoid extreme ratios ($R > 1000$) unless absolutely necessary—they can introduce numerical errors

---

## 8.8 Mesh Construction and Immutability

### Two Construction Modes

The `FvMesh1D` class provides two constructors corresponding to the most common use cases:

**1. Uniform mesh:**
```cpp
FvMesh1D(const Domain1D& domain, std::size_t n_cells)
```
- All cells have equal width $\Delta x = L / N$
- Simplest and most efficient for homogeneous problems

**2. Graded mesh:**
```cpp
FvMesh1D(const Domain1D& domain, std::size_t n_cells,
         GradingType type, double grading_ratio)
```
- Cell widths follow a geometric progression
- `type` selects the refinement pattern (Uniform, Forward, Backward, BothEnds, Center)
- `grading_ratio` is the total expansion ratio $R$

**Example:**
```cpp
Domain1D channel(0.0, 10.0);  // [0, 10] meters

// Uniform mesh: 100 cells of equal width 0.1 m
FvMesh1D mesh_uniform(channel, 100);

// Graded mesh: 50 cells, boundary layers at both ends
FvMesh1D mesh_graded(channel, 50, GradingType::BothEnds, 20.0);
//                                    └─ R = 20: boundary cells are 20× finer than center
```

### Mesh as a Snapshot

The mesh captures a **snapshot** of the domain geometry at construction time:
- Face coordinates are computed and stored
- Cell centers, volumes, and areas are derived from these faces
- The mesh **does not** track the original domain object

**Implications:**
1. **Immutability**: After construction, the mesh geometry cannot change. This eliminates bugs from partially-updated or inconsistent states.

2. **Domain independence**: Modifying the domain after mesh construction does not affect the mesh. If the domain changes, construct a new mesh.

3. **Mesh-domain decoupling**: Multiple meshes can reference the same conceptual domain, or different domains, without interference.

This design follows the principle: **construct once, query many times**. Geometric data is precomputed at construction and reused throughout the simulation.

### Internal Representation

The mesh stores four parallel vectors:

```
face_coords[f]      : Position of face f                  (N+1 values)
cell_centers[p]     : Position of cell center p           (N values)
cell_volumes[p]     : Volume (width) of cell p            (N values)
face_areas[f]       : Area of face f (1.0 in 1D)          (N+1 values)
```

**Why vectors?**
- Contiguous memory layout → cache-friendly access during flux loops
- Random access by index → $O(1)$ query time
- Parallel arrays → consistent indexing (cell $p$ is bounded by faces $p$ and $p+1$)

---

## 8.9 Mesh API: Querying Geometry and Topology

The mesh provides a comprehensive API for discretization algorithms. Here we summarize the key categories (detailed signatures are in the C++ implementation documentation):

### Size Queries
- `N_Cells()`: Number of cells ($N$)
- `N_Internal_Faces()`: Number of internal faces ($N - 1$)
- `N_Boundary_Faces()`: Number of boundary faces (always 2 in 1D)

### Coordinate Queries
- `Face_Coord(f)`: Position of face $f$
- `Cell_Center_Coord(p)`: Position of cell center $p$

### Geometric Queries
- `Cell_Volume(p)`: Volume (width) of cell $p$
- `Face_Area(f)`: Area of face $f$

### Topological Queries
- `Owner(f)`: Owner cell of face $f$
- `Neighbour(f)`: Neighbour cell of face $f$ (returns `std::optional` for boundary faces)
- `Is_Boundary_Face(f)`: Check if face $f$ is on the domain boundary
- `Is_Internal_Face(f)`: Check if face $f$ connects two cells

### Distance and Orientation Queries
- `d_ON(f)`: Distance between owner and neighbour centers
- `e_ON(f)`: Unit vector from owner to neighbour
- `Sf(f)`: Surface vector (direction and area)
- `Sf_Owner(f)`, `Sf_Neighbour(f)`: Signed surface vectors for each cell's perspective
- `Distance_Owner_face(f)`, `Distance_Neighbour_face(f)`: Distances from cell centers to face

These queries form the building blocks for discretization schemes (Section 9) and boundary condition implementations (Section 10).

---

## 8.10 Summary and Forward Look

### Key Concepts Introduced

1. **Finite-volume mesh**: Partitioning of the domain into control volumes (cells)
2. **Face-based discretization**: Fluxes computed once per face, not twice per cell pair
3. **Owner-neighbour relationship**: Unambiguous orientation for flux computation
4. **Face orientation**: Normal vector points from owner to neighbour; flux sign convention
5. **Mesh geometry**: Precomputed cell centers, volumes, and face areas
6. **Mesh grading**: Geometric progression of cell widths to match physical scales
7. **Mesh immutability**: Geometry fixed at construction; snapshot design

### Pedagogical Flow

We have now completed the geometric foundations:

- **Section 7 (Domain)**: Specified the continuous spatial extent $[x_0, x_1]$
- **Section 8 (Mesh)**: Partitioned the domain into discrete cells and faces

The next sections will use this mesh to discretize the governing equations:

- **Section 9**: Spatial discretization schemes (gradients, interpolation, face fluxes)
- **Section 10**: Boundary conditions (Dirichlet, Neumann, Robin)
- **Section 11**: Time integration methods (explicit and implicit)
- **Section 12**: Worked examples (heat diffusion, species transport)

### Implementation References

Detailed implementation documentation is provided in separate files:

- **FvMesh1D Class**: `Mesh1D_CPP.md` — API reference, construction details, internal data layout
- **Grading Mathematics**: `GRADING1D_MATHEMATICS.md` — Derivation of geometric progressions, ratio conversion formulas, numerical stability analysis
- **Grading API**: `Grading1D_CPP.md` — `Convert_R_To_r()` and `Make_Faces()` function documentation
- **Grading Patterns**: `Grading_Type_CPP.md` — Physical motivation and decision matrix for each pattern

---

**Next: Section 9 — Spatial Discretization Schemes**