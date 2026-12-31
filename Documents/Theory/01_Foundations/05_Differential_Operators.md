# Differential Operators

Two experiments give exactly the same pair of velocity readings. In both, the water touching the stationary wall of the pipe is at rest. One millimetre into the water, the downstream velocity is 0.08 m/s. The water has the same viscosity in both experiments.

Yet the force sensor from the previous chapter registers twice as much tangential force in one experiment as in the other. **Could both the velocity probes and the force sensor be right?**

## What happens as we move the probe closer?

Keep one reading at the wall and move the other probe progressively closer to it. At each position, divide the change in downstream velocity by the distance from the wall. For example, our first pair of readings gives 0.08 m/s divided by 0.001 m, or 80 s⁻¹.

Here are the results for two idealised velocity profiles. We measure distance perpendicular to the wall, heading into the water.

| Distance from wall | Velocity in A | Velocity in B | Average slope from wall in A | Average slope from wall in B |
|---|---|---|---|---|
| 1 mm | 0.080 m/s | 0.080 m/s | 80 s⁻¹ | 80 s⁻¹ |
| 0.5 mm | 0.040 m/s | 0.060 m/s | 80 s⁻¹ | 120 s⁻¹ |
| 0.25 mm | 0.020 m/s | 0.035 m/s | 80 s⁻¹ | 140 s⁻¹ |
| 0.125 mm | 0.010 m/s | 0.01875 m/s | 80 s⁻¹ | 150 s⁻¹ |

In A the velocity profile is a straight line. In B it is a parabola that starts steeply and flattens as we move away from the wall. For this particular parabola, each time we halve the distance we halve the gap between the average slope and 160 s⁻¹. The four readings illustrate this behaviour. We know it continues because we have specified the shape of the profile.

To reproduce profile B, square the distance from the wall, multiply it by 80,000 m⁻¹s⁻¹, and subtract the result from 160 s⁻¹ times the distance. For example, at 0.0005 m this gives 0.080 m/s − 0.020 m/s = 0.060 m/s. Its derivative at the wall is 160 s⁻¹. The readings alone would not uniquely determine that derivative without the specified profile.

The limiting slope as the distance tends to zero is the **derivative at the wall**, taken from the water side. It is 80 s⁻¹ in A and 160 s⁻¹ in B. For this parallel flow of a Newtonian liquid, the wall shear stress magnitude is the dynamic viscosity times the absolute value of the slope at the wall. If the stress is uniform over the same sensor area, the force in B is indeed twice the force in A.

Notice the two directions involved. We measured the velocity **along** the pipe while moving the probe **across** the pipe. Had we moved the probe along the wall instead, we would have measured zero velocity everywhere on it and learned nothing about this shear stress.

A **differential operator** is a rule that uses derivatives of a field to produce another field. The choice of operator tells us which changes to measure and how to combine them. We will keep time fixed throughout these spatial measurements.

## Gradient: which way does the temperature rise fastest?

Move the probe to a point inside the water and replace it with a thermometer. Choose three mutually perpendicular directions there: downstream, towards the nearest wall and sideways around the pipe. Imagine three straight lines through the point along these directions. For each line, measure the local slope of the temperature profile along it.

Suppose we obtain the following results.

| Direction of travel | Local rate of temperature change with distance |
|---|---|
| Downstream | 3 K/m |
| Towards the wall | 4 K/m |
| Sideways | 0 K/m |

Each entry is a **partial derivative**: we vary one spatial coordinate while holding the other two and time fixed. Together, the three entries are the components of a vector, the **temperature gradient**.

For a scalar field $\phi$, we write its gradient as $\nabla\phi$. The symbol $\nabla$, read as *nabla* or *del*, instructs us to take spatial derivatives. Here we take $\phi$ to be temperature. In the order of the axes just chosen, our result at the probe is

$$
\nabla\phi=(3,\,4,\,0)\;\mathrm{K/m}.
$$

Which way should we move the thermometer to get the greatest rise per metre? Towards the wall seems a reasonable guess. But we can also gain temperature by moving downstream.

### A direction we did not measure

Consider a displacement of 0.6 mm downstream and 0.8 mm towards the wall. The straight-line distance travelled is 1 mm. Over a sufficiently short distance we can estimate the temperature change by adding the contributions from the two components of the displacement:

- Downstream: 3 K/m × 0.0006 m = 0.0018 K.
- Towards the wall: 4 K/m × 0.0008 m = 0.0032 K.

The estimated rise is 0.005 K over 1 mm. Moving the same distance straight towards the wall would give only 0.004 K.

To find the local rate in any chosen direction, take the dot product of the gradient with a unit vector pointing that way. This gives the **directional derivative**. For our diagonal direction,

$$
(3,\,4,\,0)\cdot(0.6,\,0.8,\,0)=5.
$$

The result is 5 K/m. This is the full magnitude of the gradient. No projection onto a unit direction can be larger. Wherever the gradient is nonzero, it points in the direction of steepest increase, and its magnitude gives that rate of increase.

Try the direction given by 0.8 downstream and 0.6 **away** from the wall. The two contributions are now 2.4 K/m and −2.4 K/m. The directional derivative vanishes. We have found a direction tangent to a surface of constant temperature, called an **isothermal surface**. A straight step in that direction need not keep us on the surface if it curves away from us.

The distinction between the two calculations matters. The directional derivative is exact at the point for the given gradient. The temperature rise over a finite step is an estimate unless the slope stays constant along that step.

## What is the gradient of a velocity field?

For a thermometer, moving in one direction produces one rate of change. For a velocity probe, the same move can change all three velocity components. We therefore need three rates of change for each of three directions of travel.

Return to the water between parallel plates. Take the first axis to point right, along the moving upper plate, the second to point up and the third to point out of the page. Suppose the velocity is entirely rightwards and increases linearly by 0.08 m/s for every millimetre upwards.

The table describes the **velocity gradient**. Each row tells us which component we measure. Each column tells us which way we move the probe. All entries are in s⁻¹.

| Velocity component measured | Move right | Move up | Move out of the page |
|---|---|---|---|
| Rightward | 0 | 80 | 0 |
| Upward | 0 | 0 | 0 |
| Out of the page | 0 | 0 | 0 |

Read down the second column. Moving upwards changes the rightward velocity but neither of the other two components. As in the stress example of the previous chapter, we have a linear rule that takes a direction and returns a vector. Here the output is the rate of change of velocity in that direction. The velocity gradient is a **second-order tensor**.

Two particularly useful questions can be answered by combining selected entries of this table. Does a small piece of fluid change volume? Does it have a local rotation?

## Divergence: how much more leaves than enters?

Imagine an empty wire frame in the shape of a cube, fixed in a flowing gas. Each side is 1 cm long. Gas enters through the left face at 20 cm³/s and leaves through the right face at 22 cm³/s. There is no flow through the other faces.

Choose the normal on each face to point out of the cube. The contribution from the left face is then negative. Adding the signed contributions gives a net outward volume flow rate of 2 cm³/s. Dividing by the enclosed volume of 1 cm³ gives 2 s⁻¹.

Why divide by the volume? Suppose the flow is uniform across each section and the rightward velocity increases linearly along the flow. Halve the length of the box in the flow direction while keeping the left face fixed. The new right face is halfway between the original faces, so 21 cm³/s passes through it. The excess outflow has halved, but so has the volume. We still obtain 2 s⁻¹.

In general the ratio depends on the size of the box. As we shrink the box down to a point in a smooth field, the limiting net outward flux per unit volume is the **divergence** of the field at that point.

### Why the diagonal entries matter

For the two faces perpendicular to the rightward direction, the net outward volume flow rate is the area of one face multiplied by the difference between the face-averaged rightward velocities. The volume is the same area multiplied by the distance between the faces. Dividing cancels the area:

$$
\frac{\text{net flow through the pair}}{\text{box volume}} =
\frac{\text{velocity difference}}{\text{face separation}}.
$$

The velocity difference is the average rightward velocity on the right face minus the average rightward velocity on the left face. As the box shrinks, the right-hand side approaches the derivative of rightward velocity in the rightward direction. The other two pairs of faces give the corresponding derivatives in the other two directions.

So in fixed perpendicular Cartesian axes, the divergence of velocity, written $\nabla\cdot\text{velocity}$, is the **sum of the diagonal entries** of the velocity gradient. The result is a scalar.

In the flow between the plates, every diagonal entry is zero. Faster water crosses the upper part of the right face than the lower part, but exactly the same distribution enters on the left. The large value of 80 s⁻¹ sits off the diagonal. It describes shear without any net volume outflow.

For a tiny portion of fluid moving with the flow, the same difference in velocities between opposite sides tells us how rapidly their separation changes. Adding the fractional rates of change of the three side lengths gives the instantaneous fractional rate of change of volume. Positive velocity divergence means local expansion, negative divergence means contraction, and zero divergence means the fluid preserves volume locally.

### What if we count kilograms instead?

A cubic centimetre of gas leaving the box need not have the same mass as a cubic centimetre entering it. Suppose the gas entering our box has a density of 1.1 kg/m³ and the gas leaving has a density of 1.0 kg/m³. Take the density to be uniform over each face.

| Face | Volume flow rate | Mass flow rate |
|---|---|---|
| Left, entering | 20 cm³/s | 22 mg/s |
| Right, leaving | 22 cm³/s | 22 mg/s |

More volume leaves than enters, yet the mass inside the fixed box is unchanged by these flows. To measure the local imbalance of **mass** flow, we take the divergence of the mass flux density, obtained by multiplying velocity by the local mass density. The units are then kg/(m³·s) rather than s⁻¹.

The operator is the same. The field we put into it determines what crosses the surface.

## Curl: can straight flow turn a paddle wheel?

Look again at the flow between the plates. All the water travels to the right along straight, parallel paths. Imagine placing a tiny paddle wheel in the water with its axle pointing out of the page. Let its centre travel with the local fluid.

Relative to the centre, the water above it moves to the right and the water below it moves to the left. Both motions tend to turn the wheel clockwise. The flow has zero divergence, but it has a local rotation.

To measure this rotation without having to model the blades, imagine drawing two short perpendicular ink lines through the same point in the water. One starts horizontal and the other vertical. Watch them for a very short time.

- The ends of the horizontal line move at the same velocity. Its instantaneous turning rate is zero.
- The upper end of the vertical line moves faster to the right than the lower end. For a line 1 mm long the difference is 0.08 m/s. Dividing by 0.001 m gives an initial clockwise turning rate of 80 radians per second.

The two lines turn at different rates because the fluid also changes shape. Their mean turning rate, 40 radians per second clockwise, gives the local rotation rate in this plane. The change in the angle between them tells us about deformation.

The **curl** of velocity, $\nabla\times\text{velocity}$, is called **vorticity**. Its component along an axis is twice the local rotation rate in the plane perpendicular to that axis, with the sign given by the right-hand rule.

### Reading the sign from the velocity gradient

Point the thumb of your right hand out of the page. Your fingers curl anticlockwise, so that is the positive sense of rotation about this axis.

An increase in upward velocity as we move right turns a horizontal line anticlockwise. An increase in rightward velocity as we move up turns a vertical line clockwise. The out-of-page component of curl is therefore the first rate minus the second. In the table for the plates, this gives

$$
0-80=-80\;\mathrm{s}^{-1}.
$$

The negative sign puts the vorticity vector into the page. The factor of two is easy to see if we let the water rotate like a rigid body instead. At 40 radians per second clockwise, **both** lines turn clockwise at 40 radians per second. The sum is again 80 radians per second clockwise, but the lines now remain perpendicular.

The two motions have the same vorticity and different deformation. This is why vorticity alone cannot tell us the viscous shear stress. In three dimensions we repeat the same comparison in the other two perpendicular coordinate planes to obtain the remaining components of curl.

## Laplacian: can heat leave a region where the gradient is zero at its centre?

Consider two rods with insulated sides. At one instant we measure temperatures along each rod at three equally spaced positions. The distance between consecutive probes is 1 cm. Suppose the temperature varies only along the rod, linearly in the first rod and quadratically in the second, with the second profile symmetric about the middle probe.

| Profile | Left probe | Middle probe | Right probe |
|---|---|---|---|
| Straight | 24.02 °C | 24.00 °C | 23.98 °C |
| Rounded peak | 23.99 °C | 24.00 °C | 23.99 °C |

In the first rod the temperature decreases at 2 K/m from left to right. Heat conducts to the right. With constant conductivity and constant cross-sectional area, the same heat rate enters and leaves a short section around the middle probe. Conduction transfers energy through the section without changing the energy stored there.

In the second rod the slope at the middle probe is zero. No heat crosses the central plane by conduction. But just to its left the temperature rises as we move right, so heat conducts to the left. Just to its right the temperature falls as we move right, so heat conducts to the right. **Heat leaves through both ends of a section centred on the peak.**

The gradient at the centre tells us about conduction across the central plane. To find the local imbalance we need to know how the gradient itself changes.

### Taking the divergence of a gradient

The gradient of a scalar field is a vector field, so we can take its divergence. The resulting scalar is the **Laplacian**:

$$
\nabla^2\phi=\nabla\cdot(\nabla\phi).
$$

Read the right-hand side from the inside out. Form the gradient, then take its divergence. In Cartesian coordinates this means taking the second derivative along each axis and adding the results. In a straight rod with variation along its length only, just one second derivative remains.

For the rounded peak, the average slope from the left probe to the middle is +1 K/m. From the middle to the right it is −1 K/m. For a quadratic profile each average slope equals the local slope halfway along its interval. Those two halfway points are 0.01 m apart. The slope therefore changes at the rate

$$
\frac{-1\;\mathrm{K/m}-(+1\;\mathrm{K/m})}{0.01\;\mathrm{m}}
=-200\;\mathrm{K/m^2}.
$$

This is the exact Laplacian for the specified quadratic profile. For a general smooth profile the same calculation from three readings gives an approximation at the middle probe. For the straight profile both slopes are −2 K/m and their difference is zero.

In more than one dimension, changes along different axes can cancel. A temperature profile can bend downwards along one line through a point and upwards along a perpendicular line. A zero Laplacian does not require a straight profile in every direction.

### Where the minus sign enters

For heat conduction in an isotropic material, Fourier's law gives the conductive heat flux density as $-\gamma\nabla\phi$, where $\phi$ is temperature and $\gamma$ is thermal conductivity. The minus sign makes heat flow towards lower temperature. Taking the divergence gives the net **outward** conductive heat rate per unit volume:

$$
\nabla\cdot(-\gamma\nabla\phi)=-\nabla\cdot(\gamma\nabla\phi).
$$

If conductivity is spatially constant, this reduces to $-\gamma\nabla^2\phi$. With a conductivity of 2 W/(m·K), the rounded peak gives

$$
-2\;\mathrm{W/(m\cdot K)}\times(-200\;\mathrm{K/m^2})
=400\;\mathrm{W/m^3}.
$$

The positive result means a net loss of energy from the region by conduction. In a balance written for the energy **gained** by the material, this contribution is −400 W/m³. In the absence of other energy transfers or generation, the peak cools.

If conductivity varies along the rod, even a constant temperature gradient can produce different heat flux densities at the two ends of a section. We must then keep $\gamma$ inside the divergence. The Laplacian of temperature alone no longer tells us the conductive imbalance.

For smooth fields the product rule makes the missing contribution explicit:

$$
\nabla\cdot(\gamma\nabla\phi)
=\gamma\nabla^2\phi+\nabla\gamma\cdot\nabla\phi.
$$

The second term vanishes for spatially constant conductivity, but need not vanish when conductivity changes along a temperature gradient.

## Reading the operators in a flow equation

When we encounter $\nabla$ in an equation, first identify the field it acts on. Then look at how the derivatives are combined. The result should have the right kind of value and the right units for the physical question.

| Operation | What we learn in these examples | Result |
|---|---|---|
| Gradient of temperature | Which way is the steepest rise, and how steep is it? | Vector, K/m |
| Gradient of velocity | How does each velocity component change in each direction? | Second-order tensor, s⁻¹ |
| Divergence of velocity | How fast does a moving portion of fluid expand relative to its volume? | Scalar, s⁻¹ |
| Curl of velocity | What is the local axis of rotation? Half the curl gives the angular velocity. | Vector, s⁻¹ |
| Laplacian of temperature | How do the second derivatives along perpendicular axes add up? | Scalar, K/m² |

Each spatial differentiation introduces one more inverse length into the units. This gives us a quick check: a temperature gradient in K/m and a temperature Laplacian in K/m² cannot be added directly, even in a one-dimensional problem where we can write each using a single number.

## A question to take forward

Return to the point in the heated pipe where the temperature gradient was 3 K/m downstream and 4 K/m towards the wall. Suppose the temperature field is steady. A thermometer fixed at that point reads 24 °C and continues to read 24 °C.

A second, ideal thermometer travels with the water. At the instant it passes the fixed thermometer, the water moves straight downstream at 0.30 m/s. Both instruments read 24 °C. Will their readings still agree a moment later?

The moving thermometer initially covers 0.30 metres per second in a direction where the temperature rises by 3 kelvin per metre. Its reading therefore rises at that instant at 0.90 K/s. The larger gradient component towards the wall contributes nothing because the thermometer has no velocity in that direction.

Compare this calculation with the one for divergence. Here we used the **velocity at one point** to find how quickly the thermometer moves through a temperature field. For velocity divergence we needed **differences in velocity between neighbouring points**. The water can preserve its volume while its temperature rises.

One observer reports no change. The other reports warming. Both describe the same steady temperature field. Which observer should we follow if we want to write an energy balance for a particular portion of water? Which should we choose if we want to know what happens inside a fixed length of pipe?
