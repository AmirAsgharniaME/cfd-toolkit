# Reynolds Transport Theorem

The heater delivers 420 J to the water every second. Mark the 100 g of water between the two discs at the instant we start the stopwatch. One second later, gather all the marked water, including the part that has already left the heated section.

**How much of those 420 J did the marked water receive?**

At the start, every joule supplied to the water goes to a marked particle. By the end of the second, some of the heater is warming water that was upstream when we started the clock. A meter at the inlet will tell us how much energy that water brought in. It cannot tell us how much the water has gained since it entered.

Chapter 9 left us with precisely this difficulty. We know how to identify the portions that belong to the material system at the **end** of an observation. Our instruments measure them **as they cross** the control surface. Let us calculate the difference before deciding what to do about it.

## Who received the heat?

Use the uniform-speed experiment of Chapter 9. The heated section is 1 m long, the water moves at 0.20 m/s and the mass flow rate is 0.020 kg/s. Each particle spends five seconds in the heater.

For this experiment, suppose every kilogram of water gains energy at the same constant rate while it is in the heated section. Upstream and downstream it keeps its energy. We neglect axial conduction, mechanical work and changes in kinetic and potential energy. This is an idealised heating model. The measured heater power alone would not tell us how the heating is distributed.

The 420 W is shared by 0.100 kg of water, so the gain per kilogram per second is

$$
\frac{420\;\mathrm{J/s}}{0.100\;\mathrm{kg}}
=4{,}200\;\mathrm{J/(kg\,s)}.
$$

With the specific heat used in Chapter 1, each particle warms at 1 K/s. Water enters at 20 °C and leaves at 25 °C. Every fixed thermometer reads a constant temperature.

### Following the newcomers

During the first second, 20 g of new water enters. The first of it receives almost a full second of heating. The last of it receives almost none. Since equal masses enter in equal times, the mean heating time of this new water is half a second. Its energy gain is

$$
(0.020\;\mathrm{kg})(4{,}200\;\mathrm{J/(kg\,s)})(0.50\;\mathrm{s})
=42\;\mathrm{J}.
$$

The marked water therefore receives **378 J**. We can check the result without looking at the newcomers. Of the original 100 g, 80 g stays in the heater for the whole second and 20 g leaves after an average of half a second. The two portions gain 336 J and 42 J respectively.

Now repeat the experiment with a shorter observation time. Start each run by marking all the water in the section.

| Observation time | Heat to all water | Heat to newcomers | Heat to marked water | Mean power to marked water |
|---|---|---|---|---|
| 1 s | 420 J | 42 J | 378 J | 378 W |
| 0.1 s | 42 J | 0.42 J | 41.58 J | 415.8 W |
| 0.01 s | 4.2 J | 0.0042 J | 4.1958 J | 419.58 W |

Shorten the observation by a factor of ten. We admit a tenth as much new water, and each kilogram of it receives, on average, a tenth as much heating. The energy we would miss by measuring the newcomers only at the inlet falls by a factor of **one hundred**.

To calculate a rate we divide by the observation time. That division removes one factor of ten. The other survives. The error in the rate tends to zero.

The answer to the opening question is 378 J over the first second. The **instantaneous** rate of gain of the marked water at the start is **420 W**. Meanwhile the rate of change of energy stored between the fixed discs is **zero**. How can we recover the 420 W from measurements on that steady flow without knowing which particles the heater warms?

## Recovering a material rate from a fixed region

Choose an instant $t$ and a fixed control volume $V$. Mark the fluid that occupies it at that instant. Let $\phi$ be the amount of a property per unit mass and $\Phi$ the total amount, as in Chapter 9. We will use $\Phi$ for the total belonging to **those marked particles**, wherever they go.

At the instant of marking,

$$
\Phi(t)=\int_V \rho\phi\,\mathrm{d}V.
$$

We cannot simply differentiate this equality with the region held fixed. We know the two amounts agree at one instant. We have just found an example in which their time derivatives differ by 420 W.

### The correction at the end of a short interval

Wait a time $\Delta t$. Divide the fluid into the portions that the two observers count. The marked fluid still inside belongs to both totals. The marked fluid now outside belongs only to the material system. The unmarked fluid now inside belongs only to the control volume.

Subtract the common initial amount from both accounts. The following statement is exact, with both corrections evaluated at the **end** of the interval:

$$
\begin{aligned}
\text{change for marked fluid}
&=\text{change inside }V\\
&\quad+\text{amount on marked fluid now outside}\\
&\quad-\text{amount on unmarked fluid now inside}.
\end{aligned}
$$

The signs are worth checking. If a marked particle leaves carrying energy, the fixed-region account loses sight of it. To keep following that particle, we must **add** its energy back. This is why outward transport will appear with a plus sign in the theorem.

### Replacing the two portions by surface measurements

Look at a small patch of area $\mathrm{d}A$ with outward unit normal $\vec{n}$. Where the fluid moves outwards, the marked fluid just beyond the patch occupies a thin layer. To first order in $\Delta t$ its thickness is the normal distance travelled, $(\vec{u}\cdot\vec{n})\Delta t$. Its contribution to the correction is therefore approximately

$$
\underbrace{\rho\phi}_{\text{amount per volume}}
\underbrace{(\vec{u}\cdot\vec{n})\Delta t}_{\text{signed distance}}
\underbrace{\mathrm{d}A}_{\text{area}}.
$$

At an inlet the new fluid forms a layer *inside* the region. Its amount must be subtracted. The normal component is already negative there, so the same expression accounts for both layers. Fluid sliding tangentially along the patch contributes no thickness.

Why can we use the values at the surface at time $t$? For the classical argument, take a bounded region with a piecewise smooth boundary and smooth fields with bounded first derivatives nearby. The layer thickness shrinks in proportion to $\Delta t$. The variation of $\rho\phi$ across that short distance and time is itself at most proportional to $\Delta t$. Their product gives an error in the amount of order $(\Delta t)^2$. A bounded rate of change of the normal velocity likewise changes the distance travelled only to second order.

The two small factors are the same ones we saw in the heater. In the 0.1 s run the heating of the newcomers fell to 0.42 J, a hundredth of its value in the one-second run. The argument also covers a departing particle that continues to gain or lose energy after crossing. For discontinuous fields, such as those across a shock, this smooth-layer argument needs separate treatment.

### Taking the limit

Add the signed layers over the closed surface, divide the change in each account by $\Delta t$ and let $\Delta t$ tend to zero. The second-order errors disappear after division. The layers leave a finite rate:

$$
\boxed{
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V
+\oint_{\partial V}\rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A
}
$$

This is the **Reynolds transport theorem for a fixed control volume**. At the instant the material system occupies the control volume,

$$
\text{material rate}
=\text{storage rate}+\text{net outward advective rate}.
$$

All three terms have units of the chosen amount per unit time. The storage rate measures change inside the region. The surface term corrects for the change in *whose fluid* we count. Neither term tells us what physical process changes the property of a particle.

We may apply the theorem at any later instant. If we keep the same fixed region, we must then mark the fluid occupying it **at that later instant**. If we keep the original marks instead, we must find the region those particles now occupy.

In the heater, mark the water afresh after one second. The newly selected 100 g is receiving 420 W. Of the original 100 g, only 80 g is still being heated, so the original system is now receiving 336 W. Its power has fallen linearly from 420 W to 336 W because marked water has left at a constant rate. The mean of these two powers is 378 W, exactly the result of our first experiment.

## Reading the heater instruments

Take the inlet state as the zero of specific thermal energy in our heating model. The water leaves with a gain of

$$
(4{,}200\;\mathrm{J/(kg\,K)})(5\;\mathrm{K})
=21{,}000\;\mathrm{J/kg}.
$$

The stored energy is steady. No water crosses the cylindrical wall. At the discs the outward advective rate is the outlet contribution minus the magnitude of the inlet contribution:

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=0+(0.020\;\mathrm{kg/s})(21{,}000-0)\;\mathrm{J/kg}
=420\;\mathrm{W}.
$$

We recovered the instantaneous heating rate without measuring the heat flux at the wall. We could even change the zero of energy. Adding 1,000 J/kg to every reading adds 20 W to the outlet contribution and subtracts 20 W at the inlet. The stored amount increases by a constant 100 J, so its derivative is unchanged.

Where is the heater in this calculation? The surface integral is zero **at the heated wall**, precisely where the heat enters. The integral measures energy carried by crossing water. The heat entering through the wall is a different transfer, which explains physically why the material energy changes. Adding another 420 W to the right of the theorem would count the gain twice.

### What changes when we switch the heater off?

Suppose the heat input to the water stops abruptly. Ignore heat stored in the wall and keep the flow running. For this limiting experiment, retain the uniform speed and neglect conduction, mixing and all other heating or cooling after switch-off. The temperature field at switch-off is the steady profile established by the preceding idealised heater.

Just after switch-off the inlet and outlet still read 20 °C and 25 °C. The net outward advective rate is still 420 W. Yet each particle now keeps its energy, so the material rate is zero. The theorem requires

$$
0=\text{storage rate}+420\;\mathrm{W}.
$$

The fixed section is losing energy at 420 W even though **not a single particle is cooling**. Cooler water is replacing warmer water. As the old temperature profile travels out of the pipe, the outlet temperature falls and the rate of loss decreases. After five seconds the section contains only water at 20 °C.

This is the warm pulse of Chapter 7 seen by an observer who measures an entire volume instead of a single point.

## When the control surface moves

Slide the downstream disc along the pipe while keeping the upstream disc fixed. The region grows. Even if the water is perfectly still and the density uniform, the mass between the discs now increases. A formula that used only the laboratory velocity in the surface term would report a mass gain for the marked water.

Look again at the thin layer. Its thickness is now the distance the fluid travels **beyond the moving patch**. Project both motions onto the same outward normal. Subtract the signed normal velocity of the surface from that of the fluid. The end-of-interval accounting is unchanged.

For a smoothly moving or deforming control volume $V(t)$, the theorem becomes

$$
\begin{aligned}
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
&=\frac{\mathrm{d}}{\mathrm{d}t}\int_{V(t)}\rho\phi\,\mathrm{d}V\\
&\quad+\oint_{\partial V(t)}\rho\phi
\underbrace{\left(\vec{u}\cdot\vec{n}-\text{normal velocity of the surface}\right)}_{\text{relative normal velocity}}
\,\mathrm{d}A.
\end{aligned}
$$

The derivative on the right follows the **chosen region**. It includes the change in the amount caused by the motion of the boundary. For a fixed region we can bring the time derivative inside the integral as a partial derivative. For a growing region that step alone would miss the newly enclosed volume.

In still water, let the disc advance at 0.20 m/s along the pipe of cross-sectional area 0.0001 m². It encloses an additional 0.000020 m³ each second. At 1,000 kg/m³ the storage rate is +0.020 kg/s. With $\phi=1$ the surface contribution at the advancing disc is

$$
(1{,}000\;\mathrm{kg/m^3})(0-0.20)\;\mathrm{m/s}
\,(0.0001\;\mathrm{m^2})=-0.020\;\mathrm{kg/s}.
$$

The sum is zero. No marked water has gained mass. The disc has simply passed over unmarked water.

If instead the boundary moves with the fluid in the normal direction everywhere, the correction vanishes point by point. The volume follows the same matter. It may still expand or contract, and the property inside may still change by heating, diffusion or reaction.

### A disc that passes no net mass but admits salt

Return to the two-speed salt experiment of Chapter 9. Extend the same steady streams downstream. Keep the upstream disc fixed and advance only the downstream disc at 0.20 m/s. The fast core overtakes the moving disc. The disc overtakes the slow outer layer.

| Part of the moving disc | Outward mass rate of solution | Salt per kilogram | Outward salt rate |
|---|---|---|---|
| Fast core | +0.005 kg/s | 1 g/kg | +0.005 g/s |
| Slow layer | −0.005 kg/s | 3 g/kg | −0.015 g/s |
| Whole disc | 0 | — | −0.010 g/s |

The disc admits **10 mg of salt per second** on balance. Multiplying the net mass rate by any single finite mass fraction would give zero. We must multiply each local mass flux by the property carried there **before** adding the contributions.

Can we check the result without using the moving-disc flux? Each metre of the pipe contains 0.200 g of salt. The region grows by 0.20 m each second, so its salt inventory increases at 0.040 g/s. The fixed upstream disc admits 0.030 g/s. The remaining 0.010 g/s is exactly what the moving disc admits.

For the material system instantaneously inside this growing region, the theorem gives

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=(0.040-0.030-0.010)\;\mathrm{g/s}=0.
$$

This is what we expect for the marked solution when we neglect diffusion and reaction. With both discs fixed we would have obtained the same material rate from zero storage and equal inlet and outlet rates. Moving one disc changed both measurements on the right without changing the answer on the left at the instant of coincidence.

## From one particle to all the marked fluid

Chapter 7 gave us the rate $D\phi/Dt$ for a single particle. Can we just add those rates over the particles and obtain the left-hand side of the theorem?

Consider two portions of water, one twice as massive as the other. If both gain the same number of joules per kilogram per second, the larger portion gains twice as many joules per second. We must weight the specific rates by **mass**. In classical fluid mechanics each material portion keeps its mass, so differentiating its amount means multiplying that unchanged mass by the rate of its specific property. Summing at the instant of coincidence gives

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=\int_V \rho\frac{D\phi}{Dt}\,\mathrm{d}V.
$$

We used conservation of the mass of each portion here. The geometric argument with the thin layers did not require us to set any material rate to zero.

For a fixed control volume, bring the storage derivative inside the integral and apply the divergence theorem of Chapter 8 to the advective flux. Comparing the two ways of computing the same material rate gives

$$
\int_V \rho\frac{D\phi}{Dt}\,\mathrm{d}V
=\int_V\left[
\frac{\partial(\rho\phi)}{\partial t}
+\nabla\cdot(\rho\phi\vec{u})
\right]\mathrm{d}V.
$$

There is a useful check on the mass assumption. Expand the expression on the right by the product rule:

$$
\begin{aligned}
\frac{\partial(\rho\phi)}{\partial t}
+\nabla\cdot(\rho\phi\vec{u})
&=\rho\left(\frac{\partial\phi}{\partial t}
+\vec{u}\cdot\nabla\phi\right)\\
&\quad+\phi\left(\frac{\partial\rho}{\partial t}
+\nabla\cdot(\rho\vec{u})\right).
\end{aligned}
$$

The first bracket is the material derivative. The second is the local mass storage rate plus the net outward mass rate per unit volume. To see why it vanishes for a smooth mass-conserving flow, set $\phi=1$ in the integral identity. The left side is zero and the integral of the second bracket is zero for **every** fixed region. If the bracket were positive at a point, continuity would give a small region around it with a positive integral. The same reasoning excludes a negative value.

It is mass conservation that lets us pass between these two forms, even when density varies. We never needed to assume constant density or zero velocity divergence. Later, when we replace the derivatives by numerical approximations, we will need to ask again whether the mass transfers used in the two calculations agree.

## Where the physical balance enters

So far we have calculated a material rate in two ways. To predict a flow, we need a physical statement about that rate. The choice of property determines which statement to use.

| Property of the marked fluid | What is carried per kilogram? | What determines the material rate? |
|---|---|---|
| Mass | 1 | Conservation of mass gives zero. |
| Linear momentum in a fixed direction | Velocity component in that direction | Newton's second law gives the corresponding component of the net external force in an inertial frame. |
| Total energy | Internal, kinetic and potential energy per kilogram | The first law accounts for heat and work, with any work already included through potential energy counted only once. |
| Mass of a dissolved species | Species mass fraction | Diffusion across the material boundary and production or consumption by reactions can change the amount. |

For momentum the theorem applies to each Cartesian component. Water turning a bend can enter and leave at the same speed and carry different momentum per kilogram. The mass rates may cancel while the momentum rates do not.

### Recognising the scalar balance

Consider the dissolved species. A material boundary follows the bulk motion of the solution. Individual species can still diffuse through it. Suppose diffusion and a volumetric source are the only mechanisms changing the species mass of the marked solution. In the notation of Section 3.3 of the original Theory Guide, $\vec{j}_\phi$ is the diffusive flux density relative to the bulk flow and $S_\phi$ is the source per unit volume, positive for production. At the instant of coincidence the physical statement is

$$
\frac{\mathrm{d}\Phi}{\mathrm{d}t}
=-\oint_{\partial V}\vec{j}_\phi\cdot\vec{n}\,\mathrm{d}A
+\int_V S_\phi\,\mathrm{d}V.
$$

Here the source is an amount produced per unit volume per unit time; its volume integral is the production rate, not another source density. The historical diffusive flux is a continuous field, whereas the registry's $\vec{J}_f$ is a value at a face. Neither is the integrated face transfer $Q_f$.

Now replace the material rate by the fixed-volume theorem and solve for the storage rate. We recover the two forms from the original guide:

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V = -\oint_{\partial V} \rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A - \oint_{\partial V} \vec{j}_\phi \cdot\vec{n}\,\mathrm{d}A + \int_V S_\phi\,\mathrm{d}V  \qquad (13)
$$

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_V \rho\phi\,\mathrm{d}V = -\oint_{\partial V} \left[\rho\phi\vec{u} + \vec{j}_\phi\right] \cdot\vec{n}\,\mathrm{d}A + \int_V S_\phi\,\mathrm{d}V  \qquad (14)
$$

Why did the advective term change sign? In the theorem we started with the fixed inventory and **added back** what had left to follow the marked fluid. In Eq. (13) we ask how much remains inside. What leaves must now be **subtracted**. The outward normal has not changed.

Equation (14) combines two outward transfers that a surface measurement might record together. Only the first comes from changing the fluid we count. The second would still be possible in motionless water. Nothing in the transport theorem specifies how to calculate that diffusive flux from the fields.

## A fixed cell and a question about its faces

Take one fixed finite volume cell $\Omega_c$. If $q=\rho\phi$, its storage term is exactly

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_c}q\,\mathrm{d}V
=\frac{\mathrm{d}}{\mathrm{d}t}(V_c\bar q_c).
$$

We can measure the change of the cell average without keeping a list of the particles in the cell. The transport theorem tells us which surface correction replaces that list. The physical law tells us which other transfers and sources belong in the balance. The divergence theorem tells us how the net surface transfer is related to a local field inside.

Return one last time to the moving disc that passed no net mass but admitted salt. Imagine representing that entire disc by a single computational face and storing only its net mass flow rate. Could we recover the salt transfer from that number? The two streams show exactly which information we would have lost.

Before deciding how to approximate a face transfer, we need to know what the exact balance requires of it. We begin the governing equations with the one property for which the material rate is known without a heat-transfer model, a diffusion law or a force calculation: **the mass of the fluid itself**.
