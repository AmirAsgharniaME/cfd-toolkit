# Introduction to Computational Fluid Dynamics

Water enters a heated pipe at 20 °C. An engineer wants to know whether the water leaves warm enough for a washing process. A second engineer wants to know whether any part of the pipe wall gets hot enough to damage a coating.

Both engineers have the same drawing, the same flow rate and the same heater. **Do they need the same calculation?**

The first question might take one line of arithmetic. The second could require a detailed description of how water moves and how heat travels through the wall and the water. Deciding which description is needed is the first step in computational fluid dynamics.

## What can we learn without computing the flow?

Suppose we measure the temperature after the outlet water has mixed thoroughly, without losing heat. We want to predict that reading. The pipe carries liquid water at a steady rate, and the heater delivers a known net rate of heat transfer to the water.

| Quantity | Value for this example |
|---|---|
| Uniform inlet temperature | 20 °C |
| Mass of water passing through the pipe each second | 0.020 kg |
| Net heat transferred to the water each second | 420 J |
| Energy needed to warm one kilogram of water by one kelvin | Approximately 4,200 J |

Assume steady operation, no change of phase, negligible changes in kinetic and gravitational potential energy, and a negligible contribution from pressure changes to the temperature rise. No device does shaft work on the water inside the section we are considering. Over this small temperature range we take the specific heat at constant pressure to be constant.

In one second, 0.020 kg of water enters and the same mass leaves. Raising that much water by one kelvin requires 0.020 × 4,200 = 84 joules. The heater supplies 420 joules to the water in that second. The temperature rise is therefore 420 ÷ 84 = 5 kelvins. A temperature difference of five kelvins is also a difference of five degrees Celsius.

The reusable balance is **net heating power = mass flow rate × specific heat × mixed temperature rise**. Here the first two factors give 0.020 kg/s × 4,200 J/(kg·K) = 84 W/K. Dividing 420 W by 84 W/K gives 5 K. At the same net power and under the same assumptions, doubling the mass flow rate halves the rise to 2.5 K. The balance still cannot tell us the wall temperature: it contains no information about where the power enters or how heat reaches the water locally.

**The predicted mixed outlet temperature is 25 °C.** This is a calculation from an energy balance, not a simulation result. We did not need the pipe diameter or the speed of the water at its centre. We did need the heat actually reaching the water. A heater rated at 420 watts would not establish that value if some of its power heated the surroundings.

There is a subtle point in the prediction. A thermometer placed at the centre of the outlet need not read 25 °C. Water leaving near the heated wall may be warmer than water leaving near the centre. The mixed temperature depends on how much energy each part of the stream carries out, so a simple average of temperatures measured at equally spaced points need not give the right answer either.

## What the overall balance leaves out

Consider two ways of delivering those same 420 watts. One heater covers the full length of the pipe. The other covers only a short band near the outlet. Assume in each case that the same net power reaches the water.

The overall energy balance predicts the same mixed outlet temperature for both arrangements. Yet the short heater has to transfer the energy through a smaller area. Its average heat transfer rate per unit of heated area is higher. Whether the coating overheats depends on how readily heat spreads through the pipe wall and how effectively the passing water removes it at each location.

We can now see exactly what the first calculation discarded: **where the heat entered and how the water carried it away**. More precise arithmetic on the same overall balance cannot recover that information.

A local measurement, a suitable engineering correlation or a more detailed mathematical model might answer the coating question. Before choosing a numerical method, we should ask what each approach can tell us and whether its assumptions fit this pipe.

## What CFD computes

**Computational fluid dynamics (CFD)** uses numerical methods to solve mathematical models of fluid motion and related transport processes. A fluid may be a liquid such as water or a gas such as air. In the pipe, we are interested in the motion of the water and the transfer of energy. In a ventilation duct, we might instead ask how air carries a contaminant from one room to another.

A **field** assigns a value to each location at a given time. Temperature is a scalar field: one number with a unit specifies the temperature at a location. Velocity is a vector field: to describe the motion there, we need both speed and direction. Pressure is another scalar field. Together, such fields let us ask questions about a region much smaller than the whole pipe.

Imagine a small probe held at a fixed location in the heated section. After the flow has settled, the reading may stay constant even though different water passes the probe every second. Now imagine travelling with a small parcel of water. It may warm as it moves downstream. A steady temperature at each fixed location is perfectly compatible with warming along a parcel's path. Later we will use these two observations to distinguish two ways of describing fluid motion.

To predict the fields, we need more than a list of the quantities we want. Conservation of mass accounts for the fluid that enters, leaves or remains in a region. Momentum balance relates changes in motion to forces, including those exerted by pressure and viscous stresses. Energy balance accounts for energy carried by the flow and transferred by heat and work. We also need material information, such as how readily water conducts heat. Conservation alone cannot tell us that property.

## From a heated pipe to a numerical problem

Suppose we decide to predict the maximum outer wall temperature. Four decisions connect that request to a calculation.

### 1. Choose the region to model

The **domain** is the region in which we seek a solution. If we prescribe the temperature on the inner surface of the pipe and model only the water, we can study how the water responds. But prescribing a wall temperature is a very different problem from predicting it from a heater input.

One way to predict the coating temperature is to include the solid pipe wall as well as the water. Heat travels through the solid and crosses the surface where the two materials meet. Water also transports energy as it moves. The calculation must connect the heat leaving one region to the heat entering the other.

### 2. Specify what is known at the boundaries

The inlet, outlet and wall are different parts of the boundary of the fluid region. At the inlet we might specify the incoming temperature and velocity distribution. At the outlet we might specify a pressure. At a stationary solid wall we can model ordinary liquid water as having zero velocity relative to the wall. On the outside of the pipe we need to describe the heater and any heat loss to the surroundings.

These **boundary conditions** tell the model how the region interacts with its surroundings. The mass flow rate used in the overall balance does not, by itself, tell us how the velocity varies across the inlet. Likewise, the total heating power does not tell us where the heater is mounted. If we want to study the first few seconds after switching it on, we also need an **initial condition**, including the starting temperatures of the wall and water.

### 3. Replace continuous fields with a finite calculation

Even a short pipe contains infinitely many locations in a continuous description. A computer can store only a finite set of numbers. **Discretisation** is the step in which we replace the continuous problem by one involving a finite set of unknowns and equations.

The **finite volume method (FVM)** divides the region into small, non-overlapping regions called cells or control volumes. Their arrangement forms a mesh. The domain tells us *where* we are solving the problem; the mesh tells us *how we have divided that region* for calculation.

Imagine two neighbouring cells in the water. During a short interval, one joule of energy passes from the first cell into the second through their shared surface. That transfer counts as one joule leaving the first cell and one joule entering the second. Add the two balances and the internal transfer cancels. It moved energy within the pair without changing their combined energy.

A conservative finite volume calculation uses the same numerical transfer with opposite signs in the two balances. The transfer itself must usually be estimated from limited information. Both cells could agree on the same inaccurate estimate. That is why conservation is an essential check, but cannot by itself establish the accuracy of a predicted wall temperature.

### 4. Solve the equations and recover the requested quantity

The unknowns in neighbouring cells are connected by the transfers between them. A numerical solver finds values that satisfy the resulting equations to a chosen tolerance. For a time-dependent calculation, we must also approximate how the solution evolves over time.

The engineer still needs a decision about the coating. We must locate the hottest part of the relevant surface, estimate its temperature and compare it with the allowable limit. A calculation that reports only the mixed outlet temperature has not answered the question, however accurately it predicts 25 °C.

## How would we know whether to trust the result?

Start with a prediction we can make independently. If the calculation uses the assumptions of the opening example and transfers a net 420 watts to the water, its mixed outlet temperature should be close to 25 °C. If it is not, check the inputs, energy balance and method of computing the mixed temperature before interpreting the wall temperatures.

Now suppose the outlet check passes. A coarse mesh could still spread the effect of a narrow heater over too much wall. We can concentrate more cells near the edges of the heated band, solve again and examine how the predicted peak temperature and its location change. We should also check whether solving the discrete equations more tightly changes that prediction. These are different sources of numerical uncertainty.

Such checks contribute to **verification**: are we solving the chosen equations correctly and with sufficient numerical accuracy for the question? **Validation** asks how well the model describes the real pipe for its intended use. For that, we could compare predicted and measured wall temperatures at corresponding locations under known operating conditions, accounting for measurement uncertainty. A measurement of outlet temperature alone gives little evidence about a local hot spot.

## Why this guide starts with heat conduction

The first worked problem in this guide will set fluid motion aside and study heat conduction in a solid rod. There is no flow to determine how energy is carried downstream. We can focus on how heat crosses a surface, how neighbouring regions exchange energy and how temperatures at the ends influence the interior. Under simple assumptions we can calculate the entire temperature profile independently and check the numerical solution against it.

The rod is a way to learn a method that we will also need for moving fluids. CFD Toolkit aims to connect this reasoning to the construction of finite volume solvers, from scalar transport to the coupled equations of fluid motion. The scientific argument can be followed without reading C++.

## A question to take forward

If we halve the length covered by the heater while keeping the same net power, water flow rate and inlet temperature, which prediction can we keep, and which must we reconsider?

The mixed outlet temperature remains 25 °C under the stated assumptions. The peak wall temperature must be reconsidered. We changed the spatial distribution of the heating, precisely the information that the overall balance did not use.

To describe that distribution, we have been speaking of temperature and velocity *at a point*. Yet a point has no volume, and liquid water consists of moving molecules. What does it mean to assign a temperature or a velocity to a point in the first place? That is the question behind the **continuum hypothesis**.
