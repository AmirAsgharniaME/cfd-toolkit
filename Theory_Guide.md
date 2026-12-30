# [**CFD Toolkit Theory Guide**](https://github.com/AmirAsgharniaME/cfd-toolkit)

## Introduction

**CFD Toolkit** is a modular C++ finite-volume project. Its implemented numerical path assembles steady 1D diffusion on uniform or graded meshes with cell-centred unknowns. Each internal-face diffusion contribution is assembled into both owner and neighbour equations. Higher-dimensional transport and meshes discussed here are background or future work.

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
- $\nabla\cdot(\Gamma_\phi\nabla\phi)$: **Diffusive transport**—the negative divergence of the physical diffusive flux. It can be expanded as $\nabla\cdot(\Gamma_\phi\nabla\phi) = \Gamma_\phi\nabla^2\phi + \nabla\Gamma_\phi\cdot\nabla\phi$ for a differentiable spatially varying coefficient.
- $S_\phi$: **Volumetric source or sink**—creation or destruction of the quantity per unit volume per unit time.

Moving the divergence of the diffusive flux to the right-hand side gives $\nabla\cdot(\Gamma_\phi\nabla\phi)$. Its sign depends on the divergence of the flux, not merely on the sign of a gradient component.

### 4.4 Units and coefficient interpretation

Using $Q$ to denote the unit dimension of the transported quantity, the units of each term are consistent:

- $[\rho\phi] = Q/\mathrm{m}^3$ (amount per unit volume)
- $[\rho\phi\mathbf{u}] = Q/(\mathrm{m}^2\,\mathrm{s})$ (flux)
- $[\Gamma_\phi\nabla\phi] = Q/(\mathrm{m}^2\,\mathrm{s})$ (flux)
- Every term in Eq. (16): $Q/(\mathrm{m}^3\,\mathrm{s})$ (rate per unit volume)

The units of $\Gamma_\phi$ depend on the definition of $\phi$:

- **For heat conduction** with constant $c_p$ and $\phi=T$, dividing the energy equation by $c_p$ gives $\Gamma_\phi=k/c_p$ in this density-weighted equation. Thermal diffusivity $k/(\rho c_p)$ instead appears in the temperature equation after division by $\rho c_p$ when that operation is valid.
- **For species transport** (with $\phi$ = mass fraction): $\Gamma_\phi = \rho D$, where $D$ is mass diffusivity. Units: $\mathrm{kg}/(\mathrm{m}\,\mathrm{s})$.
- **For momentum** (with $\phi = u_i$, a velocity component): $\Gamma_\phi = \mu + \mu_t$, where $\mu$ is dynamic viscosity and $\mu_t$ is eddy viscosity. Units: $\mathrm{kg}/(\mathrm{m}\,\mathrm{s})$.

The coefficient may vary in space or time. It must remain *inside* the divergence operator when spatially varying, to preserve conservation.

### 4.5 Remark on the constitutive assumption

Equation (15), the gradient-diffusion model, is a **constitutive assumption**, not a consequence of conservation laws. It is a phenomenological law that works well for many flows, but it is not universal. Some flows exhibit non-Fickian or anisotropic diffusion, requiring more complex models (e.g., tensor diffusivity, non-local effects). For the purposes of this introduction, the linear gradient-diffusion model is sufficient and standard.


# 5. The Integral Form of the Scalar Transport Equation

The differential form of the scalar transport equation, Eq. (16), is local: it describes how $\phi$ changes at a single point in space. To build a numerical method, we need a form that is **global**—describing how $\phi$ changes over a finite region. This is the integral form, obtained by integrating the differential equation over a fixed control volume.

## 5.1 Integration over a fixed control volume

Consider a fixed, non-moving cell region $\Omega_c$, with measure $V_c$, closed boundary $\partial\Omega_c$ and outward unit normal $\mathbf{n}$. The [registry](Documents/CFD_Symbol_Registry.md#mesh-geometry) defines the cell notation. Integrating the differential scalar transport equation, Eq. (16), over this region:

$$
\int_{\Omega_c}\frac{\partial(\rho\phi)}{\partial t}\,\mathrm{d}V + \int_{\Omega_c}\nabla\cdot(\rho\phi\mathbf{u})\,\mathrm{d}V + \int_{\Omega_c}\nabla\cdot\mathbf{j}_\phi\,\mathrm{d}V = \int_{\Omega_c}S_\phi\,\mathrm{d}V  \qquad (17)
$$

Notice: we have deliberately kept $\mathbf{j}_\phi$ in its general form (not yet substituting the gradient-diffusion model). This will be important when we discretize later.

## 5.2 Applying the divergence theorem

For a fixed control volume, the time derivative can be moved outside the accumulation integral:

$$
\int_{\Omega_c}\frac{\partial(\rho\phi)}{\partial t}\,\mathrm{d}V = \frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_c}\rho\phi\,\mathrm{d}V  \qquad \text{(assuming smooth fields)}
$$

For the second term (advective flux):

$$
\int_{\Omega_c}\nabla\cdot(\rho\phi\mathbf{u})\,\mathrm{d}V = \oint_{\partial\Omega_c}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A
$$

For the third term (non-advective or diffusive flux):

$$
\int_{\Omega_c}\nabla\cdot\mathbf{j}_\phi\,\mathrm{d}V = \oint_{\partial\Omega_c}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A
$$

Substituting these into Eq. (17) gives the **integral (global) form** of the scalar transport equation:

$$
\boxed{\frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_c}\rho\phi\,\mathrm{d}V + \oint_{\partial\Omega_c}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A + \oint_{\partial\Omega_c}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A = \int_{\Omega_c}S_\phi\,\mathrm{d}V}  \qquad (18)
$$

This equation is the **foundation of the finite-volume method**.

## 5.3 Physical interpretation of the integral form

Equation (18) expresses the balance for a finite volume in the clearest possible way:

$$
\text{Rate of accumulation} + \text{Advective outflow} + \text{Diffusive outflow} = \text{Source}
$$

- $\frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_c}\rho\phi\,\mathrm{d}V$: **Accumulation**—how fast the total amount of $\phi$ (weighted by density) inside the volume is changing.

- $\oint_{\partial\Omega_c}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A$: **Advective (convective) outflow**—how much $\phi$ is carried out by the flowing fluid. When this is positive, more $\phi$ leaves than enters; when negative, more enters than leaves.

- $\oint_{\partial\Omega_c}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A$: **Non-advective (diffusive) outflow**—how much $\phi$ diffuses or conducts through the boundary. This is a flux independent of fluid motion.

- $\int_{\Omega_c}S_\phi\,\mathrm{d}V$: **Integrated source**—the total amount of $\phi$ created or destroyed inside the volume per unit time (by reaction, heat generation, etc.).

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

To apply FVM, we partition the domain into $N_c$ non-overlapping control volumes (cells). We store the value of $\phi$ at the center of each cell. This is called a **colocated grid** or **cell-centered arrangement**.

For a one-dimensional mesh, imagine dividing a line segment into $N_c$ cells. For a three-dimensional mesh, we partition the volume into hexahedra (or tetrahedra, prisms, pyramids, etc.). Each cell $c$ has:

- A cell center (the location where $\phi_c$ is stored)
- A set of **faces**: its geometric boundary, including internal faces shared with neighbouring cells and physical boundary faces
- Cell neighbors $\mathcal N(c)$: cells that share a face with cell $c$

For each face $f$ shared between owner $O(f)$ and neighbour $N(f)$:
- An outward normal from the owner's perspective
- A face area $A_f$
- The opposite outward normal from the neighbour's perspective

This connectivity information—which cells neighbor which, and the geometry of shared faces—is essential to FVM and is managed by the mesh data structure.

## 6.3 Discretizing Eq. (18): the basic idea (without details)

Equation (18) holds for any cell region $\Omega_c$. Applying it to a mesh cell gives its balance equation. The key steps (which we will develop in detail in later sections) are:

1. **Approximate the volume integral of accumulation**: Replace $\frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_c}\rho\phi\,\mathrm{d}V$ with an expression involving the time derivative of $\phi_c$ and cell volume.

2. **Approximate the surface integrals over cell faces**: The integral $\oint_{\partial\Omega_c}\rho\phi\mathbf{u}\cdot\mathbf{n}\,\mathrm{d}A$ is a sum over the cell's faces. A numerical treatment supplies the face value and transfer using the available incident-cell data; physical boundaries use their boundary treatment and have no internal neighbour.

3. **Approximate the source integral**: Replace $\int_{\Omega_c}S_\phi\,\mathrm{d}V$ with an approximation based on $S_\phi$ evaluated at the cell center.

Carrying out these approximations yields a system of **ordinary differential equations (ODEs)** in time:

$$
V_c \frac{\mathrm{d}}{\mathrm{d}t}(\rho\phi)_c + \sum_{f\in\mathcal F(c)} \left[\text{outward advective transfer} + \text{outward diffusive transfer}\right] = \text{integrated source}
$$

where each transfer is integrated over its face and the sum is over all faces bounding cell $c$. This ODE can then be integrated forward in time using standard time-stepping schemes (Euler, Runge-Kutta, implicit methods, etc.).

## 6.4 Why we keep $\mathbf{j}_\phi$ general during discretization

When we discretize the diffusive flux term $\oint_{\partial\Omega_c}\mathbf{j}_\phi\cdot\mathbf{n}\,\mathrm{d}A$, we need to evaluate $\mathbf{j}_\phi$ at the cell face.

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
>   - `Domain1D Class` — [Domain1D.md](Documents/FVM1D/Domain1D/Domain1D.md) · [domain1d.hpp](include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](src/geometry/domain/domain1d.cpp)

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
>   - `Domain2D Class` — [domain2d.hpp](include/cfd/geometry/domain/domain2d.hpp) · [domain2d.cpp](src/geometry/domain/domain2d.cpp)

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
>   - `Domain3D Class` — [domain3d.hpp](include/cfd/geometry/domain/domain3d.hpp) · [domain3d.cpp](src/geometry/domain/domain3d.cpp)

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

**Example:** Suppose $x_0 = 10^{16}$ and $L_{\mathrm{req}} = 1.0$. In IEEE 754 double precision, the spacing near $10^{16}$ is $2$, so rounding to nearest-even gives:

$$
x_1 = \operatorname{fl}(10^{16} + 1.0) = 10^{16},
$$

because the increment of $1.0$ is smaller than the spacing between representable values at that magnitude. The represented extent is then

$$
L_{\mathrm{rep}} = \operatorname{fl}(10^{16} - 10^{16}) = 0,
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

# 8. Computational Mesh in the CFD Toolkit

## 8.1 Overview of Mesh Construction

The **computational mesh** is the discrete representation of the continuous domain. Where the domain (Section 7) specifies the geometric bounds and properties of the problem region, the mesh partitions that region into a finite collection of **control volumes** (cells) over which the integral transport equation is approximated and solved.

### 8.1.1 What is a Computational Mesh?

A finite-volume mesh achieves three essential functions:

1. **Partitioning**: Divides the domain into $N_c$ cells $\Omega_c$, $c = 0, 1, \ldots, N_c-1$, whose interiors do not overlap
2. **Geometric storage**: Precomputes and stores cell centers, volumes, face positions, and areas
3. **Topological connectivity**: Encodes which cells are neighbors, which faces are boundaries, and the direction conventions for flux computation

### 8.1.2 Cell-Centered Storage

Cell-centred storage associates field variables with cells and their representative centres $\mathbf{x}_c$. Depending on the model, a stored value may represent a centre sample or a cell average, for example:

$$
\bar\phi_c = \frac{1}{V_c} \int_{\Omega_c} \phi(\mathbf{x}) \, dV
$$

This **cell-centered** approach is natural for the integral form of the transport equation, where conservation is enforced on each cell individually.

### 8.1.3 Face-Based Flux Computation

Face transfers express the exchange between cells through their shared faces. One possible assembly loop computes each internal transfer once:

Using an owner-outward signed integrated transfer:

```
for each internal face f:
    compute flux_f once
    add +flux_f to owner cell's balance
    add -flux_f to neighbor cell's balance

for each boundary face f:
    apply boundary condition
    add flux to boundary-adjacent cell
```

The shared transfer has opposite signs in the two outward balances. A cell loop over incident faces is also valid when it uses the same consistently oriented transfer.

### 8.1.4 Mesh Properties

The implemented mesh is 1D. Structured meshes in higher dimensions are background examples, not implemented mesh classes:

- **1D**: Line segments; $N_c$ cells bounded by $N_c+1$ faces
- **2D**: Rectangles; cells arranged in a 2D grid; Cartesian tensor-product of 1D meshes
- **3D**: Rectangular boxes; Cartesian tensor-product of three 1D meshes

Along each coordinate direction, cell spacing can be:

- **Uniform**: All cells equal width
- **Non-uniform (graded)**: Cell widths follow a geometric progression to match physical scales (boundary layers, shear regions, shocks)

### 8.1.5 Snapshot Design

The mesh captures a **snapshot** of the domain geometry at construction time:

- Domain bounds are read once during mesh construction
- Face coordinates, cell centers, volumes, and areas are computed and stored
- The mesh **does not** track the original domain object

**Key consequence:** Mutations to the domain after mesh construction do not affect previously-constructed meshes. This eliminates synchronization bugs and allows multiple independent meshes to coexist.

---

## 8.2 One-Dimensional Mesh (1D)

The simplest and most pedagogically transparent mesh implementation is in one spatial dimension. Many CFD problems—heat conduction, 1D advection-diffusion, pipe flow—are inherently 1D or reduced to 1D for validation and debugging.

### 8.2.1 Introduction to 1D Mesh: Domain to Discrete Cells

#### Reference to Domain1D

In Section 7, we introduced the **Domain1D** object, which specifies:

- Lower bound: $x_0$
- Upper bound: $x_1$
- Domain length: $L = x_1 - x_0$

The domain is a continuous geometric object; it defines which points are "inside" and which are "outside," but contains no discrete information.

To solve the integral transport equation numerically over this domain, we must discretize it. A **one-dimensional finite-volume mesh** partitions the domain into $N_c$ cells, using $x_f$ for face coordinates:

$$
[x_0, x_1] = \bigcup_{c=0}^{N_c-1} \Omega_c, \quad \Omega_c = [x^{\mathrm{face}}_c, x^{\mathrm{face}}_{c+1}]
$$

where:
- $x^{\mathrm{face}}_c$ is the **left face coordinate** of cell $c$
- $x^{\mathrm{face}}_{c+1}$ is its **right face coordinate**
- The face with $f=0$ sits at the lower domain bound; the face with $f=N_c$ sits at the upper bound.

#### Face and Cell Numbering

Faces are indexed $f = 0, 1, 2, \ldots, N_c$, while cells are indexed $c = 0, 1, 2, \ldots, N_c-1$:

```
Domain: [x₀, x₁]

Faces:     f=0        f=1        f=2        f=3              f=N_c
           |          |          |          |                |
         x^face_0   x^face_1   x^face_2   x^face_3       x^face_N_c
           
Cells:        [  c=0  |  c=1   |   c=2   | ··· |  c=N_c-1  ]
```

**Classification:**
- **Boundary faces**: $f = 0$ (lower boundary) and $f = N_c$ (upper boundary)
- **Internal faces**: $1 \le f < N_c$ (shared by two cells)

**Key relationship:**
- Cell $c$ is bounded by faces $f = c$ and $f = c+1$
- Each internal face has owner $O(f)=f-1$ and neighbour $N(f)=f$

#### Cell Center and Volume

For each cell $c$:

**Cell center** (geometric midpoint in exact arithmetic):
$$
x_c = \frac{x^{\mathrm{face}}_c + x^{\mathrm{face}}_{c+1}}{2}
$$

**Cell volume** (1D width):
$$
V_c = x^{\mathrm{face}}_{c+1} - x^{\mathrm{face}}_c = \Delta x_c
$$

**Consistency check:**
$$
\sum_{c=0}^{N_c-1} V_c = x_1 - x_0 = L \quad \text{(total domain length)}
$$

---

### 8.1.2 Mesh Discretization Strategies: Uniform vs. Graded

A one-dimensional mesh can be constructed using two primary strategies:

#### Strategy 1: Uniform Mesh

In exact arithmetic all cells have equal width; represented widths can differ by rounding:

$$
\Delta x_c = \frac{L}{N_c} \quad \text{for all } c
$$

**Advantages:**
- Simplest to construct and understand
- Symmetric treatment of all regions
- Good for smooth solutions or baseline studies

**Disadvantages:**
- Wastes resolution in smooth regions
- Under-resolves regions of rapid variation
- May require excessive cell count for acceptable accuracy

**Use case:** Uniform flow, gradual changes, convergence studies.

#### Strategy 2: Non-Uniform (Graded) Mesh

Cell widths are non-uniform, tailored to the expected solution structure:

$$
\Delta x_0 < \Delta x_1 < \cdots \text{ (or other patterns)}
$$

**Advantages:**
- Concentrates resolution where it is needed (boundary layers, shear zones, shocks)
- Same accuracy with fewer cells → reduced computational cost
- Reflects physical length scales

**Disadvantages:**
- More complex to construct and reason about
- Requires knowledge of where to refine
- Can introduce numerical errors if grading is too aggressive

**Use case:** Boundary layers, shear layers, shock waves, multi-scale phenomena.

---

### 8.1.3 Grading Strategy: Geometric Progression and Face Coordinates

#### Motivation: Physical Scales

Many CFD problems exhibit disparate length scales:

- **Boundary layers** (e.g., viscous flow near a wall): velocity gradients confined to a thin boundary layer of thickness $\delta \ll L$
- **Shear layers** (e.g., mixing layer between two streams): narrow region of rapid property change
- **Shock waves**: abrupt changes in density, pressure, temperature over distances $\Delta x \ll L$
- **Far-field regions**: smooth, slowly-varying flow that does not require fine resolution

A **uniform mesh** is inefficient: it over-resolves the far-field while under-resolving critical regions.

**Example:** Domain $[0, 10]$ with boundary layer of thickness $\delta = 0.1$ at $x = 0$.

- Uniform mesh with $N_c = 1000$ cells: cell width $\Delta x = 0.01$; wastes $\approx 900$ cells in the uniform region
- Graded mesh with $N_c = 100$ cells: cells near $x = 0$ have $\Delta x \sim 0.001$; cells in uniform region have $\Delta x \sim 0.1$; total cost $10\times$ lower for comparable accuracy

#### Geometric Progression: Constant Ratio

A **Forward-graded mesh** follows a geometric progression, where consecutive cell widths differ by a constant factor $r$:

$$
\Delta x_c = r \cdot \Delta x_{c-1} \quad (1\le c<N_c), \qquad \Delta x_c = r^c \Delta x_0
$$

**Parameters:**
- $\Delta x_0$: initial cell width (smallest or largest, depending on direction)
- $r$: growth factor per exponent step; for Forward grading it is also the ratio between consecutive cells
- $N_c$: total number of cells

**Total expansion ratio** $R$:

Practitioners often specify the **total ratio** $R$, the ratio of largest to smallest cell width:

$$
R = \frac{\Delta x_{\max}}{\Delta x_{\min}}
$$

For a simple progression (Forward) with $N_c>1$, $R = r^{N_c-1}$, so:

$$
r = R^{1/(N_c-1)}
$$

**Example:**

Domain $[0, 1]$, $N_c = 5$ cells, Forward grading with $R = 10$:

```
r = 10^(1/4) ≈ 1.7783

Δx₀ = (1 - r) / (1 - r^N_c) ≈ 0.04637
Δx₁ ≈ 0.04637 × 1.7783 ≈ 0.08247
Δx₂ ≈ 0.08247 × 1.7783 ≈ 0.14665
Δx₃ ≈ 0.14665 × 1.7783 ≈ 0.26078
Δx₄ ≈ 0.26078 × 1.7783 ≈ 0.46374

Check: Δx₄ / Δx₀ ≈ 0.46374 / 0.04637 ≈ 10.0 ✓
Check: Σ Δx_c = 1.0 ✓
```

#### Grading Types: Five Patterns

The toolkit provides five grading patterns, each tailored to specific physics:

**1. Uniform** ($R = 1$)
```
|--|--|--|--|  (all equal)
```
- Growth factor: $r = 1$
- Use: baseline problems, convergence studies

**2. Forward** ($r > 1$, monotonic increase)
```
|--|----|----|------|  (fine → coarse, left-to-right)
```
- Cells start small, grow toward the right
- Use: boundary layer at inlet ($x = x_0$), or any left-boundary phenomenon

**3. Backward** ($r > 1$, exponents decrease toward the end)
```
|------|----|----|--|  (coarse → fine, left-to-right)
```
- Cells start large, shrink toward the right
- Use: boundary layer at outlet ($x = x_1$), or any right-boundary phenomenon

**4. BothEnds** (symmetric, V-shaped)
```
|--|---|-----|---|--|  (fine at x₀ and x₁, coarse at center)
```
- Refined at both boundaries, coarse in the middle
- Symmetric about the domain midpoint
- Use: channel flow with walls at both boundaries, boundary layers at both surfaces

**5. Center** (symmetric, Λ-shaped)
```
|-----|---|--|---|-----|  (coarse at x₀ and x₁, fine at center)
```
- Coarse at boundaries, refined in the middle
- Symmetric about the domain midpoint
- Use: interior shear layer, shock wave, flame front at domain center

**Decision matrix:**

| Grading Type | Physics | Example |
|---|---|---|
| Uniform | No preferred length scale | Smooth uniform flow |
| Forward | Boundary layer at $x = x_0$ | Inlet boundary layer |
| Backward | Boundary layer at $x = x_1$ | Outlet refinement |
| BothEnds | Walls at both surfaces | Channel, Couette flow |
| Center | Interior phenomenon | Shear layer, shock |

#### Face Coordinates: The Core Task

The **central task** of mesh grading is to compute face coordinates $\{x_f\}_{f=0}^{N_c}$ from:

1. Domain bounds: $x_0$, $x_1$
2. Number of cells: $N_c$
3. Grading type and expansion ratio: (type, $R$)

Once face coordinates are known, all other mesh properties (cell centers, volumes, areas) follow deterministically.

**Computational workflow:**

```
Input: domain [x₀, x₁], N_c cells, grading type, ratio R
  ↓
Step 1: Convert total ratio R → per-exponent-step factor r
  ↓
Step 2: Generate normalized face coordinates ξ ∈ [0, 1]
  (geometric progression or weighted pattern)
  ↓
Step 3: Map normalized ξ_f to physical coordinates x_f = x₀ + ξ_f(x₁ - x₀)
  ↓
Output: face coordinates [x_0, x_1, ..., x_N_c]
```

This illustrates `grading::Make_Faces_With_Total_Ratio`; the graded mesh constructor instead accepts the local factor directly (Section 8.1.4).

---

### 8.1.4 Grading Mathematics and Implementation Strategy

#### Why Geometric Progression?

The choice of geometric progression is not arbitrary. It arises naturally from the physics and numerics of CFD:

**1. Preserves aspect ratio for anisotropic meshes:**

In multi-dimensional problems, boundary layers have thickness $\delta$ but extent $\ell_\parallel \gg \delta$ in the parallel direction. A gradual wall-normal progression can transition from fine near-wall cells to coarser cells; it does not by itself guarantee a particular cell aspect ratio.

**2. Minimizes interpolation error:**

When reconstructing gradients at cell faces, truncation error depends on the variation in cell spacing. A gradual progression can help control abrupt changes, but the error depends on the scheme and solution.

**3. Relates to physical boundary layers:**

For a familiar flat-plate boundary-layer scaling, $\delta$ grows proportionally to $\sqrt{\nu x/U}$ for free-stream speed $U$. Grading can concentrate cells near the wall; the appropriate distribution depends on the problem.

#### Conversion: Total Ratio $R$ → Per-Exponent-Step Factor $r$

`Make_Faces_With_Total_Ratio` converts a requested largest-to-smallest ratio $R$ to a per-exponent-step factor $r$. The graded mesh constructor instead takes $r$ directly. For example:

For **Forward** grading (monotonic increase from $c=0$ to $c=N_c-1$), when $N_c>1$:

$$
r = R^{1/(N_c-1)}
$$

For **BothEnds** and **Center**, the exponent span is shorter. See [Section 2.4](Documents/FVM1D/Mesh1D/Grading1D.md#24-ratio-conversion-as-a-partial-map) for details.

**Key insight:** For a nonzero exponent span, the conversion specifies the largest-to-smallest width ratio independently of the cell count $N_c$.

#### Generating Normalized Face Coordinates

The mesh generation process creates **normalized** face positions $\xi_f \in [0, 1]$, where $\xi_0 = 0$ and $\xi_{N_c} = 1$.

For **Forward** grading with $r\ne1$, in exact arithmetic:

$$
\xi_f = \sum_{c=0}^{f-1} \frac{\Delta x_c}{L} = \sum_{c=0}^{f-1} r^c (1-r)/(1-r^{N_c})
$$

This is a **geometric series** with closed form:

$$
\xi_f = \frac{1 - r^f}{1 - r^{N_c}} \qquad (r\ne1)
$$

**Mapping to physical coordinates:**

$$
x_f = x_0 + \xi_f (x_1 - x_0)
$$

#### Numerical Stability Considerations

Computing geometric progressions involves:
- Unscaled powers of $r$ can overflow for large $N_c$ and $r > 1$; normalized weights can underflow.
- Geometric series sums (susceptible to cancellation error when $r \approx 1$)

The grading functions use normalized weights and validate the resulting geometry; see [Section 3.9](Documents/FVM1D/Mesh1D/Grading1D.md#39-make_faces-weights-coordinates-validation).

(See [grading1d.hpp](include/cfd/mesh/mesh1d/grading1d.hpp) and [grading1d.cpp](src/mesh/mesh1d/grading1d.cpp) for implementation details.)

---

### 8.1.5 FvMesh1D Implementation: From Faces to Mesh

#### Two Construction Modes

The `FvMesh1D` class provides two constructors:

**Constructor 1: Uniform mesh**
```cpp
FvMesh1D(const Domain1D& domain, std::size_t n_cells);
```

In exact arithmetic all cells have equal width $\Delta x = L / N_c$; represented coordinates and widths are rounded.

**Constructor 2: Graded mesh**
```cpp
FvMesh1D(const Domain1D& domain, std::size_t n_cells,
         GradingType type, double grading_ratio);
```

`type` selects the refinement pattern; `grading_ratio` supplies the per-step factor $r$. See [Section 2.3.2](Documents/FVM1D/Mesh1D/Mesh1D.md#232-graded-construction).

#### Internal Workflow

Upon construction, the mesh performs:

1. **Face coordinate generation**
   - If uniform: $x^{\mathrm{face}}_f = x_0 + f L / N_c$ in exact arithmetic
   - If graded: Call `grading::Make_Faces_With_Local_Ratio()` to generate face coordinates using the specified pattern

2. **Cell geometry computation**
   - Cell centres: $x^{\mathrm{cell}}_c = (x^{\mathrm{face}}_c + x^{\mathrm{face}}_{c+1}) / 2$ in exact arithmetic
   - Cell volumes: $V_c = x^{\mathrm{face}}_{c+1} - x^{\mathrm{face}}_c$

3. **Face property computation**
   - Face areas: $A_f = 1.0$ (unit cross-section in 1D)

4. **Topological setup**
   - For each internal face $f$: owner = $f-1$, neighbor = $f$
   - Boundary faces are $f = 0$ and $f = N_c$; the neighbour is absent

5. **Storage allocation**
   - Parallel arrays: `face_coords`, `cell_centers`, `cell_volumes`, `face_areas`
   - Ownership and boundary status are derived from the 1D numbering; no boundary flags are stored

#### Immutability and Snapshot Design

Once constructed, the mesh is **immutable**:
- Geometry cannot be modified
- Domain mutations do not propagate to the mesh
- Multiple queries always return consistent values

This design eliminates bugs from partially-updated states and allows independent mesh queries from multiple threads.

#### Mesh API: Geometric and Topological Queries

**Size queries:**
```cpp
std::size_t N_Cells() const;              // Number of cells
std::size_t N_Faces() const;              // N_c + 1 for a valid mesh
```

**Coordinate queries:**
```cpp
double Face_Coord(std::size_t f) const;           // x_f
double Cell_Center_Coord(std::size_t p) const;   // x^cell_c; p is the API parameter
```

**Geometric queries:**
```cpp
double Cell_Volume(std::size_t p) const;    // V_c = Δx_c; p is the API parameter
double Face_Area(std::size_t f) const;      // A_f = 1.0
```

**Topological queries:**
```cpp
std::size_t Owner(std::size_t f) const;                        // Owner cell
std::optional<std::size_t> Neighbour(std::size_t f) const;   // Neighbor (if internal)
```

**Distance and orientation:**
```cpp
double d_ON(std::size_t f) const;              // Distance owner → neighbor centers
double Distance_Owner_face(std::size_t f) const;
double Distance_Neighbour_face(std::size_t f) const;
```

---

## 8.2 Two-Dimensional Mesh (2D)

**[To be developed in a future revision]**

An illustrative structured 2D mesh could use a tensor product of two 1D subdivisions in the $x$-$y$ plane, with independent grading in each direction. No 2D mesh is implemented here. Such a design would need:

- Face connectivity: each internal face has an owner and neighbour, while a physical boundary face has only an owner; a rectangular cell has four incident faces
- Face orientation in 2D (normal vector $\mathbf{n}$ varies by face type)
- Mesh quality metrics (aspect ratio, skewness)

---

## 8.3 Three-Dimensional Mesh (3D)

**[To be developed in a future revision]**

An illustrative structured 3D mesh could use a tensor product of three 1D subdivisions. No 3D mesh is implemented here. Such a design would need:

- Face connectivity: each internal face has an owner and neighbour, while a physical boundary face has only an owner; a rectangular cell has six incident faces
- Face classification (x-faces, y-faces, z-faces)
- Volume-averaged properties and face interpolation in 3D

---

## 8.4 Summary and Forward Look

### Key Concepts (1D)

1. **Domain discretization**: Partitioning $[x_0, x_1]$ into $N_c$ cells bounded by $N_c+1$ faces
2. **Face-based flux computation**: One integrated internal-face transfer enters its two cell balances with opposite signs
3. **Cell-centered storage**: Field values may represent cell averages or centre values, depending on the application
4. **Geometric progression**: A constant per-exponent-step factor $r$ produces the selected width pattern; Forward and Backward are monotonic.
5. **Five grading patterns**: Uniform, Forward, Backward, BothEnds, Center—each suited to specific physics
6. **Face coordinates**: Computed from domain bounds, a grading pattern and the selected ratio or width input
7. **Mesh immutability**: Snapshot design; geometry fixed at construction

### Pedagogical Flow

We have now completed the geometric foundations:

- **Section 7 (Domain)**: Defined continuous spatial extent and properties
- **Section 8 (Mesh)**: Partitioned the domain into discrete cells, faces, and topology

Further topics for discretizing the integral transport equation include:

- Spatial discretization schemes (gradients, interpolation, face fluxes)
- Boundary conditions (Dirichlet, Neumann, Robin)
- Time integration (explicit and implicit methods)
- Worked examples (heat diffusion, species transport with C++ code)

### Implementation References

For detailed implementation documentation:

- [Mesh1D.md](Documents/FVM1D/Mesh1D/Mesh1D.md): `FvMesh1D` class API, construction details, internal storage layout; [header](include/cfd/mesh/mesh1d/fv_mesh1d.hpp) and [source](src/mesh/mesh1d/fv_mesh1d.cpp).
- [Section 2](Documents/FVM1D/Mesh1D/Grading1D.md#2-mathematics-geometric-progressions-on-an-interval): Geometric progression derivations, ratio conversion, numerical stability.
- [Grading1D.md](Documents/FVM1D/Mesh1D/Grading1D.md): Five face generators accepting two ratios, two widths, or an anchored minimum width; [header](include/cfd/mesh/mesh1d/grading1d.hpp) and [source](src/mesh/mesh1d/grading1d.cpp).
- [Grading_Type.md](Documents/FVM1D/Mesh1D/Grading_Type.md): Five grading patterns; physical motivation and decision matrix; [header](include/cfd/mesh/grading_type.hpp).

---
