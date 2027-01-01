# Accumulation, Fluxes and Sources

The heated pipe ends the Foundations part with two apparently different observations. The water between the fixed discs stores the same amount of energy throughout steady operation. Yet each kilogram of water gains energy as it travels through the heater. The [Reynolds transport theorem](../01_Foundations/10_Reynolds_Transport_Theorem.md) reconciled those observations: a material rate can be calculated from the change inside a fixed region and the energy carried across its surface.

That theorem tells us how to compare two accounts of the same material. It does not tell us how much heat the heater supplies, whether a reaction produces a dissolved substance, or what force changes the water's motion. To answer such questions we need physical principles as well as the mathematical tools that express them.

We are now ready to build governing equations. Before writing a separate equation for mass, momentum or energy, we will look carefully at the ingredients of a balance: **what is stored, what crosses the boundary, and what is produced or consumed inside**. We will follow a dissolved substance through the pipe, so that a single account can show why each term is needed and what its sign means.

## What are we counting?

Choose the water between two fixed imaginary discs in a pipe. The cylindrical wall and the two discs enclose a control volume $V$; its entire boundary is $\partial V$. Water can cross the discs, and the wall prevents water from passing through it. We count the mass of a dissolved substance, not the mass of the whole solution. The substance might be produced or consumed by reactions within the water.

The [continuum hypothesis](../01_Foundations/02_Continuum_Hypothesis_and_Material_Properties.md) lets us describe the solution by local fields at the scales of interest. Let $\rho$ be the solution mass per unit volume and $\phi$ the mass of the chosen substance per unit mass of solution. The mass fraction $\phi$ is dimensionless when both masses use the same unit. Their product $\rho\phi$ is the mass of substance per unit volume of solution. It can vary with position and time; neither density nor composition needs to be uniform or constant.

As in [Systems and Control Volumes](../01_Foundations/09_Systems_and_Control_Volumes.md), adding the amount in each small volume gives the extensive inventory

$$
\Phi_{\text{total}}(t)=\int_V\rho\phi\,\mathrm{d}V.
$$

Here $\Phi_{\text{total}}$ is measured in kilograms of substance. We will abbreviate it to $\Phi$ when it is clear which region and property we mean. The integral is an inventory **at an instant**. The same symbol used for a material system would count a fixed set of fluid particles instead; we must say which one we are following before taking a time derivative.

Temperature is also an intensive field, but adding temperatures does not give a total amount of energy. To write an energy inventory we would first need an appropriate energy per unit mass. The property chosen determines both what is integrated and what physical balance applies.

## The accumulation term

For our fixed region, **accumulation** means the rate of change of the inventory currently inside it:

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V\rho\phi\,\mathrm{d}V.
$$

It has units of kg/s for the chosen substance. A positive value means the inventory is increasing; a negative value means it is decreasing. Neither sign alone says whether particles already inside are gaining or losing substance. Different fluid can replace them across the control surface.

For example, a fixed section can acquire more dissolved substance because a more concentrated stream enters it, even if each particle retains its own composition. Conversely, in steady operation the inventory can remain unchanged while substance continually enters and leaves. Zero accumulation means the *total in this region* is constant; it does not imply zero flux, and by itself does not prove that the field is steady at every point.

With a fixed region and sufficient regularity to interchange differentiation and integration, we can also write

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V\rho\phi\,\mathrm{d}V
=\int_V\frac{\partial(\rho\phi)}{\partial t}\,\mathrm{d}V.
$$

The partial derivative holds position fixed. It measures the local rate of change of the amount per volume; integrating it gives the rate for the whole fixed region. If the region moves, its changing boundary also changes what is counted, so this fixed-region step cannot be used unchanged.

## What crosses the surface?

Imagine a small patch of the control surface. Its unit normal $\vec{n}$ points **out of** $V$, and $\mathrm{d}A$ is an unsigned area element. A positive normal transfer leaves our region; a negative one enters. Reversing the normal reverses the signed measurement, not the physical direction of transport. The [integral theorems chapter](../01_Foundations/08_Integral_Theorems.md) used the same convention to distinguish a local flux density from the total rate through a surface.

### Carried by the moving solution

At a fixed patch the velocity component through it is $\vec{u}\cdot\vec{n}$. Multiplying this signed speed by the amount of substance per unit volume gives the outward **advective flux density**

$$
\rho\phi(\vec{u}\cdot\vec{n}).
$$

Its units are kg/(m²·s). Multiply by a patch area to obtain kg/s when the flux density is uniform there. If it varies, add the local contributions by integration. The net outward advective rate through the entire surface is

$$
\oint_{\partial V}\rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A.
$$

An inlet has a negative contribution and an outlet has a positive contribution under this convention. Motion tangent to a patch contributes no advective crossing there. At a stationary impermeable pipe wall, solution does not cross, so this advective contribution is zero at the wall.

The mass rate alone is not generally enough to find the substance rate. In the [two-speed example](../01_Foundations/09_Systems_and_Control_Volumes.md#what-else-travels-with-the-water), the faster core and slower layer carry different mass fractions. We multiply the local mass flux density by the local mass fraction *before* adding over the surface. An average composition weighted by the mass inside the pipe is not necessarily the composition of the mixed discharge.

### Transfer relative to the bulk motion

Advection is not the only way the chosen substance can cross a surface. Even in motionless solution, a concentration difference can accompany **diffusion**. Let $\vec{j}_\phi$ denote the diffusive flux density of the chosen substance relative to the bulk solution. Its normal component $\vec{j}_\phi\cdot\vec{n}$ is positive when diffusion transports the substance outward; it has the same units as the advective flux density.

The total outward diffusive rate is

$$
\oint_{\partial V}\vec{j}_\phi\cdot\vec{n}\,\mathrm{d}A.
$$

For this example we include advection and diffusion as the surface transport mechanisms. A fixed surface can have both at once. A material boundary moves with the bulk fluid and has no **advective** crossing relative to that boundary, but a constituent can still diffuse through it. Similarly, a wall that prevents the bulk solution from crossing need not prevent every other transfer: whether this particular substance can cross the wall is a separate physical condition.

Adding the two flux densities is useful because they account for distinct mechanisms of transfer of the *same* substance. Neither the balance nor the transport theorem tells us how to calculate $\vec{j}_\phi$ from the composition field. That requires a constitutive relation and its assumptions, to be studied later. A flux density is not itself an integrated rate: its normal component must be integrated over the relevant surface.

## What happens inside the region?

A reaction can produce or consume the chosen substance inside the solution. Let $S_\phi$ be its net volumetric production rate per unit volume, positive for production and negative for consumption. Its units here are kg/(m³·s), so

$$
\int_V S_\phi\,\mathrm{d}V
$$

is the net rate of production inside the chosen region in kg/s. A positive source at one location can be offset by consumption elsewhere; a zero integral does not require the source to vanish everywhere.

The word **source** always refers to the quantity and model being balanced. A reaction may consume one species and produce another while conserving the total mass of the mixture. Likewise, heat entering the water through the pipe wall is a surface transfer in a three-dimensional water-region balance. It is not a volumetric source there. A reduced one-dimensional description may represent the same wall heating as a distributed input per unit length, as explained in [Physical Domains and Boundaries](../01_Foundations/03_Physical_Domains_and_Boundaries.md#what-becomes-of-a-boundary-in-fewer-dimensions). The region and the model decide where the contribution appears; counting it both ways in the same balance would count it twice.

## Putting the accounts together

The physical statement for our selected substance is: its amount changes because it crosses the chosen boundary and because it is produced or consumed inside. With all surface rates counted positive **outward**, that statement for our fixed region is

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d}t}\int_V\rho\phi\,\mathrm{d}V
&=-\oint_{\partial V}\rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A\\
&\quad-\oint_{\partial V}\vec{j}_\phi\cdot\vec{n}\,\mathrm{d}A
+\int_V S_\phi\,\mathrm{d}V.
\end{aligned}
$$

Each term is a rate of the same extensive amount. An outward transfer reduces the inventory, which accounts for both minus signs. An inward transfer has a negative outward integral and therefore increases it. Positive production increases it as well. We could move both surface integrals to the left and read the same equation as **accumulation plus net outward transfer equals production**.

The equation is a balance for the mechanisms we chose, not a claim that every property has exactly these mechanisms. For example, forces enter a momentum balance, and heat and work enter an energy balance. The applicable physical principle and the terms needed to represent it must be identified for each property.

### Where did the physical law enter?

The last Foundations chapter obtained the same accounting by following material and then changing the description. At an instant when a marked material system occupies $V$, assume its substance can change only by diffusion across its material boundary and by the stated production or consumption. The **physical species balance** is then

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=-\oint_{\partial V}\vec{j}_\phi\cdot\vec{n}\,\mathrm{d}A
+\int_V S_\phi\,\mathrm{d}V.
$$

The derivative follows the marked material. At that instant, the fixed-volume Reynolds transport theorem gives the same material rate as

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=\frac{\mathrm{d}}{\mathrm{d}t}\int_V\rho\phi\,\mathrm{d}V
+\oint_{\partial V}\rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A.
$$

Equating the two expressions and moving the advective integral to the right gives the fixed-region balance above. The theorem contributes the correction for the fluid crossing the fixed surface. The physical statement supplies diffusion and production. **The theorem does not establish the physical statement**, and the advective correction is not an additional mechanism by which a marked particle creates the substance.

The classical derivation assumes a continuum description and sufficiently regular fields and boundaries for the rates and integrals used here. It does not require steady flow, constant density, or uniform composition. For a moving or deforming control volume, the accumulation follows that region and advective crossing uses the fluid's normal velocity relative to the moving surface. The physical diffusion and source contributions must still be included. A material boundary is a special choice whose relative advective crossing vanishes everywhere.

## A pipe section with production and loss

Suppose instruments measure the following rates for a fixed pipe section at one instant. Values are illustrative; each is a rate of the same dissolved substance. The entry and exit figures are positive magnitudes, while the other descriptions state their directions explicitly.

| Contribution | Rate |
|---|---:|
| Advected into the section | 3.0 g/s |
| Advected out of the section | 2.0 g/s |
| Diffuses out through the wall | 0.4 g/s |
| Net production by reaction inside | 0.2 g/s |

Assume all other surface transfers and sources are negligible at that instant. The wall admits diffusive transfer of this substance, although the bulk solution does not cross it. The signed net outward advective rate is $2.0-3.0=-1.0$ g/s. The outward diffusive rate is $+0.4$ g/s. Substitution gives

$$
\text{accumulation}= -(-1.0)-(+0.4)+0.2
=+0.8\;\mathrm{g/s}.
$$

The amount inside is increasing at 0.8 g/s at that instant. As a check without signed integrals, 3.0 g/s enters and 2.4 g/s leaves; adding the 0.2 g/s produced gives the same 0.8 g/s increase. Every term is an amount per time. In SI units the result is 0.0008 kg/s.

If those rates remain constant for ten seconds, the inventory increases by 8 g over that interval. The instantaneous balance alone does not establish that they remain constant. If the source instead vanished and the other rates stayed the same, the accumulation would be 0.6 g/s. If there were no diffusion and no reaction, it would be 1.0 g/s. If the outward advective rate equalled the inward rate and the two other contributions vanished, the inventory would be constant, although substance could still pass through the section continuously.

## One transfer, two neighbouring regions

Now draw an imaginary surface inside the pipe, separating two adjacent portions of the water. Suppose 0.5 g/s of our substance crosses that surface from the first portion to the second. With no storage or production *on the separating surface itself*, it is +0.5 g/s outward from the first portion and −0.5 g/s outward from the second. Adding their balances cancels this shared transfer. Only the combined region's external surface transfers and its internal production remain.

This cancellation is a useful bridge to the finite volume method: a shared internal face represents one transfer, counted with opposite signs in its two incident cell balances. The physical field is not reversed. A boundary face has an owner and a boundary treatment; it does not acquire a neighbouring cell merely to make a cancellation. The continuous balance does not prescribe how a numerical calculation estimates the transfer, and conservation of a shared estimate does not guarantee that the estimate is accurate.

## A question to take forward

We can now explain the pipe account in terms of accumulation, outward surface transfer and internal production. The signs follow from the chosen outward normal, and all terms must measure the same property per unit time. The Reynolds transport theorem connects a material rate to a fixed-region account; the physical balance tells us what changes the property. The example assumes a continuum solution with advection, diffusion and reaction as the relevant mechanisms, and does not specify a diffusion law.

There is still a question hidden in the integral. Suppose the total inventory of substance in a long section is steady. Might the inventory in one smaller part be increasing while that in another decreases? A zero rate for the whole section would not reveal the two changes. To obtain a statement at each point we must ask how a balance over **arbitrary regions** relates to local derivatives, and what smoothness is needed to make that connection. That is the subject of the next chapter, **Integral and Differential Conservation Laws**.
