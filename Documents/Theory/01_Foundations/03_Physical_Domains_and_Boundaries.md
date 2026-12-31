# Physical Domains and Boundaries

A technician attaches a heater to the outside of the pipe. On a drawing of the pipe, she marks the heated strip in red. We give the drawing to two engineers and ask them to mark the surface through which heat enters the region they intend to model.

One traces the red strip. The other marks the **inside** of the pipe, where the metal touches the water.

Both drawings can be right. The first engineer intends to calculate temperatures in the metal as well as in the water. The second intends to calculate temperatures in the water alone. Before we can use either drawing, we need to know what information is available at the surface each engineer has marked.

## Which side of the surface are we modelling?

Imagine cutting a short section out of the pipe, keeping the water inside it in place for the moment. Look at one of the cut ends. We see a disc of water surrounded by a ring of metal.

If we want to describe the water alone, we can trace the entire boundary of our region with three pieces: the disc at the upstream cut, the disc at the downstream cut and the curved surface joining their rims. The curved surface touches the metal. The two discs touch water in the rest of the pipe.

Now include the metal. At each end, the cut extends across the ring as well as the disc. Along the length of the pipe, the outside of the metal forms the new outer surface. The surface we traced along the inside of the pipe is still there, but we can now cross it without leaving the model.

The **physical domain** is the region of space in which we seek a solution. We denote it by $\Omega$ and its **boundary** by $\partial\Omega$. A region within the domain that we distinguish for a particular purpose, such as the metal wall, is a **subdomain**. The surface shared by the water and metal is a **material interface**.

Is that interface part of the boundary? We have to say *whose* boundary. It belongs to the boundary of the water and to the boundary of the metal. Away from the cut ends, it lies in the interior of the combined domain.

There is a practical reason to trace the two rings of metal at the ends. Heat can travel along the wall into the next section of pipe. If we include the metal but describe only the heater and the water, we have left two possible paths for heat unaccounted for.

## What do we need to know if we leave out the wall?

Suppose a set of instruments gives us the temperature of the inner surface along the pipe and around its circumference. We can use those measurements to prescribe the temperature at the edge of the water, assuming the water in contact with the metal has the same temperature as the surface. We can then ask how the moving water warms up under those conditions.

A statement like “the water at this surface has the measured temperature” is a **boundary condition**. It tells us something about a field, or about its behaviour, at a specified part of the boundary. The drawing tells us *where* to apply the condition. The measurements tell us *which temperatures* to use.

Now suppose the instruments are removed. All we have is the heater manufacturer's drawing and a measurement of the total power delivered to the metal. Can we divide that power by the area of the red strip and apply the result to the water?

Consider a narrow band of metal just beyond the end of the heater. No heater touches its outer surface. Yet heat can reach the band by conduction along the metal and then pass into the water. The water may receive heat well beyond the red strip. Even directly under the heater, the inner and outer surfaces of a cylindrical wall have different areas.

The quantity we would need for this alternative boundary condition is the **local heat flux into the water**: the rate of heat transfer per unit area of the inner surface, measured in watts per square metre. Dividing the power supplied to the metal by the heater area gives an average over a different surface. It cannot tell us how much heat enters the water at each location.

We have several options. We could measure the inner heat flux, estimate it with a simpler model of the wall, or include the wall in the calculation. **When we leave a region out, we still have to account for the influence it has on the region we keep.**

## What changes when we include the wall?

Choose a small patch of the water–metal interface, well away from the cut ends. Imagine approaching it with one thermometer from the water and another from the metal. In the ideal thermal contact model, the two temperatures approach the same value at the patch. We do not yet know that value.

Now imagine that 3 joules leave the metal through this patch in one second. If the interface itself stores no energy, generates no heat and carries no energy along the surface, those same 3 joules enter the water. The metal and the water must agree on the transfer as well as on the contact temperature.

Each region uses its own outward normal. These normals point in opposite directions on the common patch: the same transfer is +3 W outward from the metal and −3 W outward from the water. This cancellation requires the stated interface energy balance, not temperature equality alone. Ideal thermal contact additionally assumes negligible interfacial resistance and a common interfacial temperature; a finite contact resistance can preserve the equal and opposite rates while allowing a temperature jump.

These two requirements are **interface conditions**. They connect the temperature calculation in the solid to the one in the moving liquid. Solving the two together is called **conjugate heat transfer**. The temperature that the second engineer supplied from measurements in the water-only model can now be a result of the calculation.

Why should the temperatures agree when the densities in the previous chapter did not? Equal temperature follows from our assumption of ideal thermal contact. Nothing in that assumption requires the two materials to have the same density. Even the temperature can have a jump in a different model. For example, if we replace a thin, poorly conducting layer by a surface with thermal resistance, a temperature difference across that surface can accompany a finite heat flux.

### Count the power from each side

Suppose the heater delivers 500 W to the metal during steady operation. The pipe loses 80 W from its exposed outer surface to the room. For this example, assume no heat crosses the metal rings at the cut ends and there are no other heat sources or losses in the wall.

The metal cannot keep accumulating energy at steady state. Of the 500 W entering it, 80 W leave for the room, so the remaining 420 W must pass to the water. Watch what happens to that last transfer as we change the region whose energy we count.

| Region | How the 420 W appears in its energy balance |
|---|---|
| Metal alone | Heat leaves through the inner surface. |
| Water alone | Heat enters through the same surface. |
| Water and metal together | The transfer is internal. It contributes nothing to the net energy crossing the combined boundary. |

For the combined region, the heater supplies 500 W and the room receives 80 W. Under the flow assumptions of the first chapter, the outgoing water must carry away 420 W more than the incoming water brings in. We recover the same mixed outlet temperature of 25 °C. Adding another 420 W at the interface would count the heating twice.

We can also see exactly where the calculation would change if the metal conducted heat out through the cut ends. That heat would be another loss from the metal, leaving less for the water. Drawing the rings was part of the energy calculation.

## Can a boundary run through moving water?

Put the pipe section back in place. Water flows straight through the two discs we drew. There is no physical sheet at either cut, and a parcel of water passing through has no way of knowing where we drew the inlet.

The inlet and outlet are **artificial boundaries**. We introduced them to study a finite portion of a longer pipe. Their positions can affect how much we need to know about the rest of the installation.

Suppose there is a sharp bend just upstream of the heater. The bend can send faster water towards one side of the pipe. If we place the inlet immediately after the bend, a measured mass flow rate tells us how much water crosses the disc each second. It does not tell us which side receives the faster stream. That distinction can matter if the heater covers only one side of the pipe.

We could measure the incoming velocity distribution at the cut. Alternatively, we could move the inlet upstream and include the bend, so that the calculation predicts how the bend redistributes the flow. We would still need information at the new inlet, but we might have a long, straight section there where the incoming flow is easier to describe.

One useful test is to repeat the calculation with the artificial boundary farther away, using inlet data consistent with the same physical installation. Compare the predicted peak temperature on the **same heated surface** in both calculations. A substantial change is a reason to investigate the placement of the cut and the assumptions made there. Simply adding more cells downstream of the original inlet cannot supply information about a bend we left out.

## What can cross a wall?

At the stationary metal wall, ordinary liquid water cannot flow through the metal. We usually also assume that the water in contact with it does not slide along it. These are the **no-penetration** and **no-slip** conditions, respectively. Together they give zero water velocity at this stationary surface.

Does that make the wall insulating? The 420 W crossing it gives us the answer. The wall can prevent the passage of water, exert a force on the water and transfer heat to it, all at the same time.

Now wrap the outside of the pipe in insulation. If heat loss through the insulation is negligible for our purpose, we can treat the covered outer surface as **adiabatic**, meaning that no heat crosses it. Its temperature can still rise as the pipe warms up.

A label such as *wall* identifies a part of the geometry. We need a separate physical argument for how each quantity behaves there. In this example, knowing the velocity at the wall tells us neither its temperature nor the rate at which heat crosses it.

## What becomes of a boundary in fewer dimensions?

Imagine painting a small red spot on the top of the pipe and a blue spot on the bottom at the same distance from the inlet. Can the model assign different temperatures to the two spots?

A three-dimensional model can distinguish them. Now suppose the pipe is straight and circular, the heater wraps uniformly around it, and the flow and thermal conditions are the same at every angle about the axis. If the solution shares that symmetry, we can describe temperature using only distance along the pipe and distance from the axis. This is an **axisymmetric** model. Rotating a lengthwise half-section about the axis recovers the full pipe.

In that two-dimensional drawing, the red and blue spots correspond to the same pair of distances. They must have the same predicted temperature. A heater attached only to the top of the pipe would break the symmetry we relied on.

The axis itself appears as an edge of the half-section. In the actual pipe it passes through the middle of the water. Treating that edge as a stationary solid wall would force the water to stop along the centreline. The edge represents the axis of symmetry, not a piece of metal.

We can go further and describe the water by a single mixed temperature at each distance along the pipe. In this one-dimensional description, the inlet and outlet discs become the two endpoints of an interval. The curved wall has no separate set of points in the interval. How, then, can the heater warm the water?

Take a short length of pipe. The heat entering through the strip of wall around that length still contributes to the energy of the water there. We can account for it by specifying a heating rate per unit length, measured in watts per metre. The wall has disappeared from the geometry of the interval, but its physical effect remains distributed along the interval.

| Spatial description | What bounds the region in that description? | What can we distinguish in the water? |
|---|---|---|
| Three-dimensional pipe | Inlet and outlet discs and the curved wall | Locations along, across and around the pipe |
| Two-dimensional axisymmetric half-section | Inlet and outlet segments, wall line and symmetry axis | Distance along the pipe and distance from the axis |
| One-dimensional interval | Two endpoints | Different positions along the pipe only |

Dividing the interval into a million cells would still leave us with just one mixed water temperature at the axial position of the two spots. Neither wall temperature is a result of this model. **Choosing the domain determines which locations the model can distinguish. Choosing the mesh determines how finely we resolve the distinctions we kept.**

## A question to take forward

Return to the small patch of metal in contact with the water. Suppose we know its location, its temperature and the speed of the nearby water. Can we tell which way the water is moving? Can we tell what force the water exerts on the patch? What if we want the force on an imaginary surface through the same fluid location but facing a different direction?

We have decided where the solution lives. We now need to decide what kind of information to assign to each location. Temperature, velocity and the forces transmitted across differently oriented surfaces will lead us to **scalar, vector and tensor fields**.
