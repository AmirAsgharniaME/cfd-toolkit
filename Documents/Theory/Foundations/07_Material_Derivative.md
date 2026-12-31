# Material Derivative

The fixed thermometer in the pipe reads 24 °C and its reading is falling at 0.60 K/s. At that instant a marked particle passes it, moving downstream at 0.30 m/s. The temperature rises by 3 K for every metre downstream. **Is the marked water warming or cooling?**

Before taking a derivative, let us work out what two thermometers would actually record.

## A third reading that separates two changes

Put the second thermometer 3 cm downstream of the first. For the next 0.10 s suppose the water moves straight downstream at the stated speed, the downstream temperature slope remains constant, and both fixed readings fall at 0.60 K/s. The marked particle takes exactly 0.10 s to reach the second thermometer.

| Time | First station | Second station |
|---|---|---|
| 0.00 s | **24.00 °C** | 24.09 °C |
| 0.10 s | 23.94 °C | **24.03 °C** |

Both columns show cooling. The diagonal shows warming. The particle temperature has risen by 0.03 K in 0.10 s, an average rate of **+0.30 K/s**.

To understand the sign, start at the top left of the table and reach the bottom right in two steps.

1. **Go down.** Stay at the first station and wait 0.10 s. The temperature change is 23.94 − 24.00 = −0.06 K.
2. **Go across.** At the later instant compare the second station with the first. The temperature difference is 24.03 − 23.94 = +0.09 K.

Adding gives −0.06 K + 0.09 K = +0.03 K. The intermediate reading of 23.94 °C enters once with each sign and cancels. We introduced it to separate a change in time at one place from a change in space at one time.

The particle itself never took those two steps. It moved as time passed. In particular, it did not first cool by 0.06 K and then warm by 0.09 K. Under the stated assumptions it warmed continuously.

We could also go across the top row and then down the second column. Either route gives the same total difference. If the spatial slope changes with time, the two routes may assign different amounts to the individual steps over a finite interval. We will see why this ambiguity disappears in the instantaneous rate.

## From the table to the chain rule

Let the velocity and temperature vary again. Imagine placing the second instrument exactly where the particle arrives after a short time. We can still insert a third reading at the original position and the later time. The following split is exact, however far the particle travels:

$$
\begin{aligned}
\text{change along the path}
&=\text{change at the original position}\\
&\quad+\text{difference between positions at the later time}.
\end{aligned}
$$

Divide all three changes by the elapsed time. Now shorten the interval, letting the second position approach the first along the particle's trajectory.

### The change at the original position

The first quotient compares values at the same position. Its limit is the **local time derivative**, also called the Eulerian time derivative. It is the slope of the record from a fixed probe. In our example it is −0.60 K/s.

### The change between positions

In straight downstream motion we can write the second quotient as a product whenever the particle has moved:

$$
\frac{\text{temperature difference}}{\text{elapsed time}} =
\frac{\text{temperature difference}}{\text{downstream displacement}}
\frac{\text{downstream displacement}}{\text{elapsed time}}.
$$

Both temperatures in the numerator on the left are measured at the **same later instant**. In the limit, the first factor on the right becomes the downstream temperature slope and the second becomes the downstream velocity. Their product is the rate contributed by motion through the field:

$$
3\;\mathrm{K/m}\times 0.30\;\mathrm{m/s}=0.90\;\mathrm{K/s}.
$$

In more than one dimension we use the gradient from the chapter on differential operators. To first order, the change between nearby positions at one instant is the gradient dotted with the displacement. Dividing by the elapsed time turns the displacement into an average velocity. As the interval shrinks, this approaches the particle velocity.

For a continuously differentiable field and a smooth trajectory, both routes through the table now use the same limiting position and time. The local time derivative and the gradient are evaluated at the event where the particle passes the probe. No assumption of a constant slope over a finite distance is needed for the instantaneous result.

### The change along the path

Adding the two limits gives the **material derivative**, also called the **substantial derivative**. For a scalar field $\phi$ it is the rate at which that scalar changes for a particular fluid particle:

$$
\text{material rate of }\phi =
\text{local rate of }\phi
+
\text{fluid velocity}\cdot\nabla\phi.
$$

The second term is the **advective** or **convective contribution**. For temperature, both terms have units of K/s. In the pipe they give

$$
-0.60\;\mathrm{K/s}+0.90\;\mathrm{K/s}=+0.30\;\mathrm{K/s}.
$$

The rates and velocity at the instant of passage are enough to tell us that the marked water is warming then. They do not, by themselves, tell us how much warmer it will be a second later.

## Reading the material derivative as an operator

We arrived at the result by taking differences of thermometer readings. The mathematical rule behind the calculation is the multivariable **chain rule**. Recall the last equation of the previous chapter: the particle history is the Eulerian field evaluated at the changing particle position and the current time. Time enters that expression twice, once through the position and once directly.

Here is the chain rule in the notation of Section 1.3 of *Eulerian and Lagrangian Views in Fluid Mechanics*. The position in this equation is the trajectory of one chosen particle, so we no longer need to display its label.

$$
\frac{\mathrm{d}}{\mathrm{d}t}\phi(\vec{r}(t),t) =\frac{\partial\phi}{\partial t} +\frac{\mathrm{d}\vec{r}}{\mathrm{d}t}\cdot\nabla\phi =\frac{\partial\phi}{\partial t}+\vec{u}\cdot\nabla\phi  \qquad (6)
$$

Read the three expressions in order:

- On the left, we have already selected one particle. Its temperature history is a function of time alone, so we take an ordinary derivative.
- In the middle, we differentiate the field with respect to time at fixed position and add the contribution from the changing position. This step applies to any differentiable probe trajectory.
- On the right, we have used the fact that the particle moves with the local fluid velocity. All field values and derivatives on this side are evaluated at the particle's current position and time.

The last step is what makes the derivative **material**. If we pull a thermometer upstream on a wire, the middle expression still gives the rate it records, using the velocity of the thermometer. Replacing that velocity by the fluid velocity would predict a different experiment.

Leaving the field to be differentiated unspecified gives the operator:

$$
\boxed{\frac{D}{Dt} =\frac{\partial}{\partial t}+\vec{u}\cdot\nabla}  \qquad (7)
$$

The capital D tells us to follow the material. The right-hand side shows how to do so using only Eulerian fields. In particular, we can calculate the instantaneous material rate at every point of a flow without first reconstructing the entire trajectory of every particle.

### What does the dot multiply?

The expression $\vec{u}\cdot\nabla$ in (7) is an instruction that still needs a field to act on. Read $\vec{u}\cdot\nabla\phi$ as “apply the operator $\vec{u}\cdot\nabla$ to the scalar $\phi$.” In two fixed perpendicular directions, take the spatial derivative along each direction, multiply by the corresponding velocity component and add.

For a nonzero velocity, this is the directional derivative along the direction of motion **multiplied by the speed**. The directional derivative alone gives a change per metre. The speed converts it into a change per second. At zero velocity the advective contribution is zero without our having to choose a direction.

Return to the temperature gradient of the heated pipe. Its components are 3 K/m downstream, 4 K/m towards the wall and zero sideways. Imagine three possible local velocities at the same point in this field.

| Downstream velocity | Velocity towards wall | Advective contribution | Material rate with local rate −0.60 K/s |
|---|---|---|---|
| 0.30 m/s | 0 | 0.90 K/s | +0.30 K/s |
| 0.20 m/s | 0 | 0.60 K/s | 0 |
| 0.20 m/s | −0.15 m/s | 0 | −0.60 K/s |

In the second row the water moves into warmer surroundings just fast enough to offset the falling temperature at fixed positions. In the third row the water moves away from the wall. The two spatial contributions are equal and opposite:

$$
(0.20)(3)+(-0.15)(4)=0.
$$

The particle moves tangent to an instantaneous isothermal surface. Its temperature still falls because that surface need not stay in place. Moving tangent to an isotherm at an instant and remaining at constant temperature are different conditions in an unsteady field.

For motion and variation in only one direction, the same operator reduces to the familiar one-dimensional expression from the thermometer calculation:

$$
\frac{D\phi}{Dt}=\frac{\partial\phi}{\partial t}+u\frac{\partial\phi}{\partial x}  \qquad (8)
$$

The velocity in (8) is signed. Reversing the direction of travel through the same spatial profile reverses the advective contribution. It does not reverse the local time derivative.

## Can a steady flow accelerate a particle?

A fixed velocity probe compares the velocities of successive particles as they pass. In a steady flow the probe reports no change. Would we also find zero acceleration if we measured the velocity of one particle at successive points along its path?

Velocity is a vector. In a fixed Cartesian basis we can take the material derivative of each component just as we did for temperature. Putting the components back together gives the **material acceleration**:

$$
\frac{D\vec{u}}{Dt} =\frac{\partial\vec{u}}{\partial t}+\left(\vec{u}\cdot\nabla\right)\vec{u}  \qquad (9)
$$

The first term on the right is the **local acceleration**. The second is the **convective acceleration**. The velocity appears twice in the second term, in two different roles. Inside the parentheses it tells us how the particle moves through space. Outside them it is the field whose change we want to calculate.

### A narrowing channel

Consider steady flow along the straight centreline of a symmetric contraction. At one point the centreline velocity is 3 m/s downstream. Nearby centreline measurements show that the downstream velocity increases at a local rate of 2 m/s per metre downstream. By symmetry there is no transverse velocity on the centreline.

Over a very short time the particle moves downstream at approximately 3 metres per second. For each metre of travel the local slope gives a gain of 2 metres per second in downstream velocity. Its instantaneous downstream acceleration is therefore

$$
0+(3\;\mathrm{m/s})(2\;\mathrm{s}^{-1})=6\;\mathrm{m/s^2}.
$$

Every fixed probe can give the same reading all day while each passing particle accelerates. The flow is steady, but it is not spatially uniform.

We used only the centreline values to calculate the acceleration **on the centreline**. We have not assumed that the entire flow is one-dimensional. Away from the centreline, water can move inwards as the channel narrows. That inward motion matters if we want to know whether the fluid is changing volume.

### The shear flow between plates

Now take the steady flow between parallel plates from the previous two chapters. The rightward velocity increases by 0.08 m/s for every millimetre upwards, a gradient of 80 s⁻¹. The upward velocity is zero. Each particle moves horizontally at a fixed height.

The rightward velocity has a large vertical derivative. Yet the particle has no vertical velocity with which to sample it. The horizontal derivative is zero, so the convective acceleration vanishes. The local acceleration also vanishes. Two neighbouring particles at different heights can move farther and farther apart horizontally without either one accelerating.

There is a useful way to see both examples in the velocity-gradient table from the chapter on differential operators. Each column gives the derivative of the velocity vector along one spatial direction. Multiply each column by the particle velocity component in that direction and add the resulting vectors. In the shear flow the only nonzero column gets multiplied by zero.

For example, the rightward acceleration component is the local time rate of rightward velocity plus the rightward velocity times its rightward derivative plus the upward velocity times its upward derivative, with an additional out-of-page contribution in three dimensions. The derivative acts on the velocity field; it does not differentiate the velocity used to select the direction. The row-by-component, column-by-direction convention is the one used in Chapter 5.

### A bend at constant speed

Suppose instead that a particle follows a circular arc at a constant speed of 2 m/s. The radius of its path is 0.50 m. Its velocity vector turns even though its length stays constant.

Over a short arc the direction of the velocity turns through the same angle as the radius. The turning rate is the speed divided by the radius, or 4 radians per second. Multiplying this angular rate by the speed gives an inward acceleration of 8 m/s². If the flow is steady, the entire acceleration is convective.

Differentiating the speed alone would give zero. This is why we apply the material derivative to the **velocity vector** when we want the acceleration that enters the momentum balance.

## Why reversing the order changes the question

Compare the two expressions $\vec{u}\cdot\nabla$ and $\nabla\cdot\vec{u}$. They contain the same marks, but the differentiation acts on different things.

| Expression | What is differentiated? | Result |
|---|---|---|
| $\vec{u}\cdot\nabla\phi$ | The scalar field along the motion | A scalar rate, in K/s for temperature |
| $(\vec{u}\cdot\nabla)\vec{u}$ | Each velocity component along the motion | A vector acceleration, in m/s² |
| $\nabla\cdot\vec{u}$ | The matching velocity component along each coordinate direction, then summed | A scalar expansion rate, in s⁻¹ |

Take a small patch of a steady planar contraction. At its centre the downstream velocity is 3 m/s and the transverse velocity is zero. Suppose the downstream velocity increases downstream at 2 s⁻¹ while the transverse velocity decreases in the transverse direction at 2 s⁻¹. The velocity divergence is then

$$
2\;\mathrm{s}^{-1}-2\;\mathrm{s}^{-1}=0.
$$

The patch stretches along the flow and narrows across it at equal fractional rates. Its area is instantaneously preserved, yet the downstream acceleration of the particle at its centre is still 6 m/s². Zero divergence does not imply zero convective acceleration.

## What the derivative tells us about heating

In the changing pipe experiment we calculated a particle warming rate of 0.30 K/s. We found it from measurements of the temperature and velocity fields. Did the advective term supply the energy that warmed the water?

Imagine an idealised stream carrying a warm pulse of water downstream without mixing, heat exchange or any other process that changes a particle's temperature. Each marked particle keeps its temperature. As the leading edge of the pulse passes a station, the fixed thermometer warms. At that instant water farther downstream is cooler, so the advective contribution is negative. The two terms cancel exactly wherever the profile is smooth.

Advection can change the reading at a station simply by bringing different water to it. The material derivative tells us how the temperature of the **same water** changes. To explain a nonzero material rate we need an energy balance and a model of the relevant physical processes. The chain rule itself supplies neither heat nor a law for heat transfer.

## From a particle to a fixed region

Consider the fixed section between the two thermometers. Its water can be replaced many times during an experiment. Even if we knew the temperature history of every particle initially inside, some of those particles would later be outside the section. To account for the energy in the fixed section we must also know how much energy crosses its ends and its wall.

We have already met two ways of measuring such a transfer. At a point, the divergence of a flux density gives the net outward transfer per unit volume in the limit of a shrinking box. On the surface of a finite region, we can measure the outward transfer directly by adding contributions from patches of the boundary.

**If we add up the local divergences throughout the region, do we recover exactly the transfer through its outer surface?** The divergence theorem, the first integral connection we need for finite volumes, answers that question.
