# Scalar, Vector and Tensor Fields

A small force sensor sits flush with the inner wall of the heated pipe. With the water at rest under pressure, the sensor registers a push into the wall. We start the pump. Once the flow settles, the sensor also registers a pull along the wall in the direction of the flow.

According to the no-slip condition, the water in contact with the stationary sensor has zero velocity in both experiments. **How can the water pull on the sensor if it is not sliding past it?**

We could measure the temperature, pressure and velocity of the water at the sensor. To understand what those measurements tell us about the force, we need to distinguish three kinds of information we can assign to a point in the fluid.

## What does a field assign to a point?

Imagine that we could stop the experiment at one instant and read the temperature everywhere in the water. Pick a location and we can give its temperature. Pick another and we can give the temperature there too. This assignment of a value to every location in the region is a **field**. If we repeat the exercise at successive instants, we have a field that can also depend on time.

A thermometer reading of 24 °C at one location is a sample of the temperature field. A line of thermometers running from the centre of the pipe towards the wall gives us samples of a temperature **profile** along that line. Two pipes could have identical profiles along the line we chose and quite different temperatures on the opposite side. A profile tells us about the part of the field we sampled.

The temperature can vary from place to place even when each thermometer holds its own reading throughout the experiment. Conversely, in a well-stirred tank being heated, all the thermometers might agree with one another at each instant while their readings rise together.

- A field is **uniform** over a region if it has the same value everywhere in that region at a given instant.
- A field is **steady** if its value at each fixed location does not change with time.

These descriptions tell us how the values vary. We still need to say what constitutes *one value* of the field.

## A scalar has one value, even in three dimensions

Two engineers stand beside the pipe. One draws a set of perpendicular coordinate axes with the first axis pointing downstream. The other turns the drawing so that the first axis points across the pipe. They mark the same physical point in the water at the same instant.

The coordinates they write beside the point differ. The temperature they write beside it does not. With the units fixed, one number specifies the temperature, and rotating the coordinate axes leaves that number unchanged. Temperature is a **scalar**. Its values throughout the water form a **scalar field**.

Mass density and pressure are also scalars. Pressure may seem a surprising example. At the top of the pipe the water pushes upwards on the wall, while at the bottom it pushes downwards. How can a scalar account for forces in opposite directions?

Think of the water at rest. The pressure tells us how hard the water pushes per unit area. The orientation of the wall tells us which way the push acts. Even if the pressure were exactly the same on two differently oriented patches, the pressure forces would point in different directions.

The number of coordinates needed to locate a point and the number of components needed to describe a quantity there answer different questions. We need three coordinates to locate a thermometer in the full pipe, but only one temperature to report its reading.

## What does a speed measurement leave out?

Choose a point in the water just downstream of a bend. A probe reports a speed of 0.50 m/s relative to the pipe. Imagine a small, stationary opening across the pipe at that location. How much water passes through it each second?

If the water moves straight through the opening, all of its speed contributes to the crossing. If the water moves parallel to the plane of the opening, none of it does. The speed alone cannot distinguish these motions.

The **velocity vector** gives the direction of motion as well as the speed when the water is moving. We can describe it by its signed components along perpendicular unit axes. Suppose the water moves at 0.30 m/s downstream and 0.40 m/s sideways, with no motion in the third direction. By Pythagoras, its speed is the square root of 0.30² + 0.40², or 0.50 m/s.

Now let the second engineer align the first axis with the motion. The same velocity has a first component of 0.50 m/s and two zero components. Neither engineer has moved relative to the pipe. They have simply chosen different axes to describe the same motion.

**A vector is the physical quantity that both sets of components describe.** An arrow identifies a named vector, such as velocity $\vec{u}$; the operation and its operand determine the type of a result. If we rotate the axes, the components change together according to the rotation. Three temperature readings from three probes do not become a vector just because we arrange them in a column.

### How much water crosses the opening?

Imagine a flat patch of area 1 cm² in the water. It is an imaginary window, so it does not disturb the flow. Choose a unit vector perpendicular to the patch, called its **unit normal**. Either of two opposite directions is possible. We count crossings in the direction of the chosen normal as positive.

The component of velocity along the normal is the **normal velocity**. We obtain it by taking the dot product of the velocity with the unit normal. For the motion just described, we can read off the result for several orientations without doing any further vector arithmetic.

| Direction of the chosen normal | Normal velocity | Signed volume crossing per second |
|---|---|---|
| Downstream | 0.30 m/s | 30 cm³/s |
| Upstream | −0.30 m/s | −30 cm³/s |
| Sideways, along the sideways motion | 0.40 m/s | 40 cm³/s |
| Along the third axis | 0 m/s | 0 cm³/s |

For the first row, imagine the water moving for one hundredth of a second. Its downstream displacement is 0.30 cm. The volume that crosses the patch in that time is its area multiplied by this perpendicular distance: 1 cm² × 0.30 cm = 0.30 cm³. That gives 30 cm³/s. The sideways motion shifts the water along the plane of the patch without increasing the thickness of the layer that crosses it. We have taken the velocity to be uniform over the patch and constant during this short interval.

The first two rows describe the very same patch and motion. Reversing the normal changes our sign convention. In the third row we have actually turned the patch, so a different amount of water crosses it.

For a tilted patch, choose a normal with downstream and sideways components 0.6 and 0.8. The normal velocity is 0.30 × 0.6 + 0.40 × 0.8 = 0.50 m/s. With uniform velocity over the 1 cm² patch, the signed volume rate is 50 cm³/s. A different normal can give a negative component even though speed itself is never negative.

We have used one vector at a point to obtain a **scalar** for each choice of normal. What happens when the answer we need for each normal is itself a vector?

## The force across an imaginary cut

Return to the water near the force sensor. Imagine making a flat cut through the water without inserting anything into it. Choose the water on one side as the portion we want to study. Draw the normal pointing out of that portion, towards the water on the other side.

The water across the cut exerts a contact force on the portion we kept. Divide that force vector by the area of a small patch of the cut. As we shrink the patch towards the point of interest within the continuum model, we obtain the local **traction**: the contact force per unit area acting on a surface with the chosen normal. Its unit is the newton per square metre, also called the pascal.

Traction can have a component perpendicular to the cut and a component along it. The perpendicular component represents a **normal stress**. The tangential component represents a **shear stress**. Pressure in resting water gives an inward push, opposite to the outward normal, with no tangential component.

Now tilt the cut through the same point, keeping the state of the water unchanged. We are asking about the contact force across a different plane. Knowing the traction on the original plane does not generally tell us the traction on the tilted one.

Do we need to record a separate force vector for every possible tilt?

## How a stress tensor describes every cut

In classical continuum mechanics, the balance of forces on a sufficiently small piece of material leads to a useful result: at a given point and instant, the traction depends **linearly** on the surface normal. This is Cauchy's stress theorem. Its consequence is that we can determine the traction on any plane from the tractions on three perpendicular reference planes in three dimensions.

Choose three perpendicular unit axes. For each axis, take the plane whose outward normal points along that axis and write down the three components of its traction. Put each traction vector in a column. We now have a three-by-three matrix.

To find the traction on a tilted plane, multiply the first column by the first component of its unit normal, the second column by the second component and the third column by the third component. Add the three resulting vectors. This is ordinary matrix–vector multiplication.

In this convention the first index of a stress component identifies the force direction and the second identifies the normal of its reference plane. Each component has units of Pa. Reversing the normal reverses the traction vector: it changes which material portion is being acted on, rather than reversing the physical state of stress.

The physical rule that takes a normal vector and returns the traction vector is the **Cauchy stress tensor**, an example of a **second-order tensor**. Its components form a matrix once we choose axes. If we rotate the axes, we change both how we describe the input normal and how we describe the output force per unit area. The new matrix must still predict the same physical force on the same physical cut.

### A tilted cut in a shearing liquid

Recall the water between two parallel plates. Take the first axis to point right, along the motion of the upper plate, and the second to point upwards, from the stationary plate towards the moving one. The faster water above a horizontal cut pulls the slower water below it to the right.

For this example, set aside the pressure contribution and examine only the viscous stress in a simple shear flow. Suppose the shear stress is 10 Pa. The following table gives the two in-plane components of the viscous traction on each of two reference cuts. Read each column downwards.

| Component of viscous traction | Normal points right | Normal points up |
|---|---|---|
| Rightward component | 0 Pa | 10 Pa |
| Upward component | 10 Pa | 0 Pa |

The second column of numbers describes the pull on the horizontal cut. The first tells us that on a vertical cut with its normal pointing right, the pull is upwards. Why are the two shear components equal? Imagine a tiny square of liquid between the plates. The pulls on its top and bottom tend to turn it clockwise. Those on its right and left tend to turn it anticlockwise. In this steady simple shear, the two turning effects balance. More generally, the equality of these components follows from angular momentum balance in the classical fluid model.

Now tilt the cut so that its normal points halfway between right and up. The two components of this unit normal are equal, each approximately 0.707. Weighting the columns gives the following result:

- Rightward traction: 0.707 × 0 Pa + 0.707 × 10 Pa ≈ 7.07 Pa.
- Upward traction: 0.707 × 10 Pa + 0.707 × 0 Pa ≈ 7.07 Pa.

Draw the two arrows. The normal points diagonally up and to the right. So does the viscous traction. On this tilted plane the viscous traction is entirely **normal** to the plane, even though it was entirely **tangential** on both reference planes.

Nothing about the motion of the plates changed. We changed the surface across which we asked for the force. This is why a single shear stress measured on one plane cannot, in general, describe the full state of stress at a point.

## What did the sensor measure?

Back in the pipe, the water touching the stationary sensor is at rest relative to it. A short distance away, the water moves downstream. In ordinary Newtonian flow along a straight wall, the tangential force depends on how rapidly the downstream velocity changes with distance away from the wall. The velocity at the wall can be zero while this rate of change is substantial.

The wall therefore exerts an upstream drag on the moving water in this example. The water exerts an equal and opposite downstream pull on the sensor. The normal push and the tangential pull are components of the same contact force.

Suppose the tangential traction exerted by the water is nearly uniform at 10 Pa over a sensor area of 1 cm². Since the area is 0.0001 m², the downstream force is 10 N/m² × 0.0001 m² = 0.001 N. If the traction varies appreciably over the sensor, we must add the force contributions from its different parts rather than use a single local value for the whole area.

We can now distinguish the quantities involved in the experiment.

| Field | Information at one point and instant | What can we do with it? |
|---|---|---|
| Pressure | A scalar | Find the pressure contribution to the normal push on a chosen surface. |
| Velocity | A vector | Project it onto a chosen normal to find the signed crossing speed. |
| Stress | A second-order tensor | Apply it to a chosen normal to find the traction vector. |

The sensor gives us information about the traction on one particular surface. Even an instrument that measures all three force components on that surface does not, by that measurement alone, give us the entire stress tensor.

## A question to take forward

Imagine taking two velocity measurements near the wall. At the wall the downstream velocity is zero. At a distance of 1 mm into the water it is 0.08 m/s. In a second experiment the water reaches the same speed only 0.5 mm from the wall.

In the first experiment the average rate of change across the gap is 80 per second. In the second it is 160 per second. Does the sensor necessarily register twice the tangential force?

If the velocity profiles are linear across the measured gaps and the water has the same viscosity in both experiments, the simple shear model predicts that it does. But two measurements alone cannot establish the slope of a curved profile right at the wall. We need a way to describe how a field changes **locally**, and we need to specify the direction in which we measure that change.

For temperature we can ask which direction gives the fastest rise. For velocity we can ask whether the volume flowing out of a small region each second exceeds the volume flowing in, or whether the motion tends to turn a tiny paddle wheel. These questions lead us to the differential operators of the next chapter.
