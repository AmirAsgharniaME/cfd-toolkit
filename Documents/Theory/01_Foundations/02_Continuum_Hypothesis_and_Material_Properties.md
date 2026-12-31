# Continuum Hypothesis and Material Properties

Imagine holding a tiny thermometer in the water just inside the heated pipe wall. A second thermometer, closer to the centre of the pipe, reads a lower temperature. We would like to know how the temperature changes between the two locations.

The first thermometer has a limitation. Its tip extends across a region in which the water temperature varies. Even if the instrument is perfectly calibrated, its reading need not equal the temperature at the centre of the tip. We might try a smaller thermometer. **Would we get a better definition of local temperature if we kept shrinking the tip until it was the size of a single water molecule?**

It is easier to answer that question if we start with a quantity we can measure by counting: the mass of water in a small region.

## How small is a point in a fluid?

Choose a location inside the water. Imagine a cube centred there, small enough to lie entirely in the liquid. Its sides are imaginary, so molecules are free to cross them. At one instant, add up the mass of the molecules whose centres lie inside the cube. Divide that mass by the volume of the cube. The result is the **average mass density** in the cube, measured in kilograms per cubic metre.

Now repeat the calculation with progressively smaller cubes, keeping the centre fixed. Two different effects compete.

A large cube can include water at appreciably different temperatures and densities. Shrinking it helps us distinguish the conditions at the chosen location from those farther away. But if the cube becomes small enough, a single molecule crossing a side changes the estimate appreciably. At that scale, shrinking the cube makes the estimate more sensitive to the instantaneous arrangement of the molecules.

We can estimate when counting individual molecules might begin to matter. For this illustration, take the density of liquid water to be approximately 1,000 kg/m³ and the mass of one water molecule to be about 3 × 10⁻²⁶ kg. A cube one micrometre on each side has a volume of 10⁻¹⁸ m³. Its expected mass is about 10⁻¹⁵ kg. Dividing by the mass of one molecule gives roughly 33 billion molecules.

In general, the estimated mean count is the assumed bulk density times the sample volume, divided by the mass of one molecule. Conversely, an actual count multiplied by the molecular mass and divided by the same volume gives that sample's instantaneous average density. The estimated count uses a known bulk density; it is not an independent measurement of it.

| Side of the cube | Volume | Approximate mean number of water molecules |
|---|---|---|
| 1 micrometre | 10⁻¹⁸ m³ | 33 billion |
| 10 nanometres | 10⁻²⁴ m³ | 33,000 |
| 1 nanometre | 10⁻²⁷ m³ | 33 |

Reducing the side by a factor of ten reduces the volume, and therefore the expected count, by a factor of a thousand. In the smallest cube, a change of one molecule corresponds to about three per cent of the mean count. The table gives estimates for uniform bulk water, not a minimum number of molecules required for a fluid model.

Between the two extremes there may be a useful range of sizes. The cube contains enough molecules for their individual motions to have little effect on the estimated density, yet it is small enough to distinguish the variations we want to predict. Within that range, changing the size of the cube makes little difference to the estimate at the accuracy we need.

**The continuum hypothesis** lets us assign this representative local density to the mathematical point at the centre. We then describe the water by fields rather than by a list of molecules. The point has no volume in the mathematics. The physical reasoning behind its value relies on a small but finite neighbourhood.

This distinction matters in calculus. Once we have a sufficiently smooth density field, we can use a mathematical limit to find its derivative. We are taking a limit within the continuum model. We are not claiming that counting molecules in ever smaller physical cubes produces a smooth function all the way down to zero volume.

## What moves, and what gets warmer?

Place a sealed bottle of water on a table and wait until the water is at rest and at room temperature. Its velocity relative to the table is zero on the scale of the bottle. Its molecules are still moving.

To obtain the **fluid velocity** in a small neighbourhood, add the momenta of the molecules there and divide by their total mass. This gives their mass-weighted mean velocity. In the resting water the molecular motions have no sustained preference for one direction. In the pipe there is a net motion downstream, even though individual molecules can move upstream for part of their paths.

Now carry the bottle across the room at a constant walking speed. Once the water moves with the bottle, its bulk velocity relative to the table has changed. Its temperature need not have changed at all. If we calculated a temperature from molecular speeds relative to the table without accounting for the motion of the bottle, we would mistake organised motion for thermal motion.

Temperature characterises the thermal state of the material. A single molecule can have a velocity and an energy, but its instantaneous speed does not tell us the temperature of the surrounding water. In a liquid, interactions between molecules also contribute to the internal energy.

To use ordinary equilibrium property data at each location in the pipe, we usually make a further assumption called **local thermodynamic equilibrium**. Molecular interactions bring a small neighbourhood close enough to equilibrium for us to assign it a temperature and use equilibrium relations between properties. This adjustment must be fast compared with the changes in local conditions that matter to the problem.

The pipe as a whole need not be in equilibrium. Neighbouring regions can have different temperatures and exchange heat. That is precisely the situation we want to describe near the heater.

## Which material properties does the calculation need?

The first chapter used a specific heat of about 4,200 J/(kg·K) to predict the mixed outlet temperature. Why did we need that property but not the thermal conductivity of the pipe wall?

We already knew how much energy reached the water each second. We needed to relate that energy to a temperature rise. To predict the wall temperature instead, we must also determine how easily heat travels through the wall and how the water moves past it. Different properties answer different parts of that question.

| Property | Physical question in the heated pipe | SI unit |
|---|---|---|
| Mass density | How much mass occupies a given volume? | kg/m³ |
| Specific heat at constant pressure | At constant pressure, how much heat would raise the temperature of one kilogram by one kelvin, with no phase change and only expansion work? | J/(kg·K) |
| Thermal conductivity | For a given temperature gradient, how readily does the material conduct heat? | W/(m·K) |
| Dynamic viscosity | In a Newtonian fluid, how much shear stress accompanies a given rate of shear? | Pa·s |

To picture viscosity, imagine water between two wide parallel plates. Hold the lower plate fixed and slide the upper plate steadily. Suppose the water sticks to both surfaces and its speed increases uniformly from one plate to the other. Each layer of water exerts a tangential force on its neighbour. The tangential force per unit area is the **shear stress**. The change in speed per unit distance across the gap is the **rate of shear** in this motion. For a Newtonian fluid, doubling the dynamic viscosity while maintaining the same rate of shear doubles the required shear stress.

Thermal conductivity plays a different role. Imagine two solid rods of equal length and cross-sectional area. Insulate their sides and hold their ends at the same pair of hot and cold temperatures. Assume steady conduction, uniform material in each rod, constant conductivity and no internal heating. If one rod has twice the conductivity of the other, it carries twice the heat per second. Both rods still have the same temperature at every corresponding position along their lengths.

What if we supply the same heating power to each rod at one end instead, keeping only the cold end at a prescribed temperature? At steady state, each rod must now carry the same imposed heat rate. The rod with twice the conductivity needs only half the end-to-end temperature difference. **Whether a change in a property changes the heat rate or the temperature difference depends on what we hold fixed.** We will derive these results when we study heat conduction.

## Does a continuum have constant properties?

No. Water near the heated wall and water near the centre can both admit a continuum description while having different densities and viscosities. Material properties can depend on temperature, pressure and composition. A property can itself be a field.

Choosing a constant value is a separate approximation. In the outlet calculation, the predicted rise of 5 K gave us a reason to examine specific heat over a modest range of mixed temperatures. It did not establish that all the water stayed between 20 °C and 25 °C. A thin region next to the heater could be considerably warmer.

Local thermodynamic equilibrium and constant properties are also separate choices. Equilibrium property data may be applicable locally even when the properties vary from point to point; assigning a constant value does not establish local equilibrium.

For a wall-temperature prediction, we would estimate the range of local temperatures, examine relevant property data over that range and check how much the prediction changes if we allow the properties to vary. A good approximation for the mixed temperature may be a poor one for the peak wall temperature.

## When does the continuum description become doubtful?

The useful range of averaging sizes depends on the physical problem. In a dilute gas, one way to judge the separation of scales is to compare the **mean free path**, the average distance a molecule travels between collisions, with a characteristic physical length. Their ratio is the **Knudsen number**.

Suppose a gas has a mean free path of 60 nanometres. In a channel with a gap of 6 millimetres, the ratio based on the gap is 60 divided by 6,000,000, or 0.00001. In a gap of 600 nanometres, the same gas gives a ratio of 0.1. A molecule can now travel an appreciable fraction of the gap between collisions. The usual assumption that gas at a wall has the wall's velocity deserves scrutiny. Gas and wall temperatures may also differ at the surface.

The relevant length is the one over which the conditions of interest change appreciably. In some flows it is much smaller than the overall size of the device. The ratio is a guide to the physical modelling decision, not a universal pass or fail test. Depending on the conditions, we may need modified wall conditions or a description that accounts for molecular motion more directly. The dilute-gas picture of flights between collisions is not a general test for liquid water.

## Would a finer mesh help?

Consider two calculations that give questionable wall temperatures. In the first, ordinary water flows through a pipe, but a single numerical cell spans most of the region in which the water temperature changes rapidly. In the second, gas flows through the narrow gap above, and the calculation assumes that gas and wall temperatures must be identical at the surface.

In the water pipe, smaller cells near the wall can help resolve the temperature variation. In the gas channel, smaller cells may give a more precise solution of equations that still impose the wrong wall behaviour. Halving the cell width changes neither the distance between the physical walls nor the molecular mean free path.

The imagined cube helped us decide whether a local physical quantity makes sense. A finite volume cell helps us approximate a balance for a field we have already chosen to model. **The averaging neighbourhood and the numerical cell serve different purposes.**

## Where does one material end?

Return to the thermometer near the pipe wall. Imagine moving our sampling cube towards the wall until part of the cube contains water and part contains metal. Dividing the total mass by the cube volume still gives a perfectly meaningful average. But is it the local density of the water? Is it the density of the metal?

It is neither in general. The result depends on how much of each material lies in the cube. To describe the water right up to the wall, we can approach the surface from the water side. To describe the solid, we approach from the other side. The two density values need not agree. A continuum model can represent a sharp change at an interface.

We now have a choice to make about the heated pipe. If we solve for the water alone, the inner wall is a boundary of our region. If we solve for both the water and the metal, the same surface connects two regions within the model. What decides which regions belong in the calculation, and what information must we supply at their boundaries?
