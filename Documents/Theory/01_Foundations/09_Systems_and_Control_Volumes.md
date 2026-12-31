# Systems and Control Volumes

Mark all the water between the two discs at the ends of the heated pipe section. Suppose the section holds 100 g of water. At the steady flow rate of Chapter 1, 20 g enters each second and 20 g leaves. We put an empty beaker under the outlet and start a stopwatch.

Five seconds later the beaker holds 100 g. The pipe section also holds 100 g.

**Is all the marked water now in the beaker?**

We can weigh both the beaker and the pipe as accurately as we like. Neither weighing tells us how much of the water in the beaker entered the pipe *after* we started the clock.

## Two ways to identify the water

At the instant we started the clock, we could have given either of two instructions to a second observer:

1. Find every particle of water that we marked, wherever it has gone.
2. Find every particle of water now between the two discs, whenever it arrived.

The instructions pick out exactly the same water at the start. To see how they differ, consider a single marked particle just about to pass the downstream disc. A moment later the first observer follows it out of the pipe. The second stops counting it as soon as it crosses the disc.

### A material system

The first observer follows a **material system**, also called a **control mass**. We select a collection of material particles once and retain its membership. The region those particles occupy at any instant is their **material volume**. Its boundary moves and deforms with the material.

The marks are the particle labels of Chapter 6. They are a thought experiment. A real dye that diffuses into neighbouring water would gradually cease to identify exactly the particles we marked.

In classical fluid mechanics, conservation of mass tells us that the mass of this system stays at 100 g. It says nothing about whether the system keeps its original length, shape or volume. For example, the air trapped in a sealed syringe occupies less volume when we push the plunger in. We still have the same air. Its mean density has increased.

We call a material system **closed** because no matter crosses its boundary. We can still compress the air by doing work on it, and the air can transfer energy as heat through the syringe wall. An **isolated** system exchanges neither matter nor energy with its surroundings. Closing the syringe does not isolate the air.

### A control volume

The second observer uses a **control volume**. We specify a region and a rule for where its boundary will be as time advances. The whole boundary is the **control surface**. To measure the mass inside, we count whatever matter occupies the region at the time of measurement.

In the pipe we keep the discs fixed. The control surface consists of both discs and the inner wall between them. The cylindrical part coincides with a physical surface. The discs are imaginary cuts through flowing water. Inserting solid plates there would change the experiment.

The control surface is **geometrically closed** in the sense of Gauss's theorem: the discs complete the enclosure. The water between the discs is nevertheless an **open system** in the terminology of thermodynamics: matter crosses parts of that enclosure. The word *closed* answers two different questions here.

A control volume can also move or deform. We could draw the discs on a transparent sleeve and slide the sleeve along the pipe. Or we could keep one disc fixed and move the other. We are free to choose the motion. Whether that choice keeps the same water inside is a question about the flow.

## What did we collect in five seconds?

Give the pipe section a length of 1 m and a cross-sectional area of 1 cm². For this experiment take the water density as constant at 1,000 kg/m³. The mass between the discs is then

$$
(1{,}000\;\mathrm{kg/m^3})(0.0001\;\mathrm{m^2})(1\;\mathrm{m})
=0.100\;\mathrm{kg}.
$$

Imagine two different velocity profiles. In each, the water moves steadily downstream along straight paths. We neglect exchange of water between paths. These are idealised profiles for tracking particles, not predictions of the velocity next to a viscous pipe wall.

### First experiment: every particle travels at the same speed

Let the downstream speed be 0.20 m/s everywhere. At the start of any one-second interval, the water that will leave during that interval occupies the last 0.20 m of the section. That slice contains one fifth of the water in the section, or 20 g.

In five seconds every particle travels 1 m. Even the marked water that started just inside the upstream disc has reached the outlet. The beaker contains all 100 g of marked water. The water now in the pipe is entirely new.

### Second experiment: a fast core and a slow outer layer

Divide the cross-section into two parts of equal **area**. Let the inner part carry water at 0.30 m/s and the outer part at 0.10 m/s. Each part initially contains 50 g along the 1 m length.

The fast core sends 30% of a metre-long column through the outlet each second. The outer layer sends only 10%. Together they still deliver 20 g/s.

| Part of the section | Mass flow rate | Distance travelled in 5 s | Total collected in 5 s |
|---|---|---|---|
| Fast core | 15 g/s | 1.50 m | 75 g |
| Slow outer layer | 5 g/s | 0.50 m | 25 g |
| Whole section | 20 g/s | — | 100 g |

The core delivered 75 g, but it started with only 50 g of marked water. The last 25 g collected from the core must have entered after the clock started. In the outer layer only the downstream half of the original column has reached the outlet.

| Where the water is after 5 s | Marked water | Water admitted after the start | Total |
|---|---|---|---|
| In the beaker | 75 g | 25 g | 100 g |
| Between the discs | 25 g | 75 g | 100 g |

The **marked water** column accounts for the material system. Its 100 g is now split between two containers. The **between the discs** row accounts for the fixed control volume. Its 100 g comes from two populations.

The answer to the opening question is **not necessarily**. We collected the same mass in both experiments. In the second, 25 g of the original water is still in the pipe.

### What does the five-second calculation tell us?

A particle entering the fast core takes 1/0.30, or about 3.33 s, to traverse the section. A particle entering the slow layer takes 10 s. Neither takes 5 s.

Suppose we sample particles from the incoming stream in proportion to the mass entering. Three quarters of that mass enters the fast core and one quarter enters the slow layer. The mean time spent in the section, called the **mean residence time**, is

$$
\frac{15}{20}\left(\frac{10}{3}\;\mathrm{s}\right)
+\frac{5}{20}(10\;\mathrm{s})
=5\;\mathrm{s}.
$$

For this steady throughflow the same mean follows from dividing the mass in the section by the mass flow rate. That is the calculation we made when we set the stopwatch. The time needed to flush out the last marked water in this model is **10 s**. An engineer changing from one liquid to another would have good reason to ask which time we had calculated.

The mass divided by throughput is not the exit time of each particle. Its interpretation as a mean residence time here uses steady flow, conserved tracer, and a continuing throughflow with no trapped material; particles are weighted by incoming mass rate. Weighting the two transit times equally would describe a different sample and give about 6.67 s.

## Can we follow the water by moving the discs?

In the first experiment we can. Slide both discs downstream at 0.20 m/s and every particle between them keeps its distance from each disc. The moving control volume coincides with the material volume for as long as this uniform motion continues in the pipe.

Try the same thing in the second experiment. Imagine the straight pipe continues downstream, so there is room to slide the discs. Watch the downstream disc for one second.

- The core travels 0.30 m while the disc travels 0.20 m. A 0.10 m length of core water overtakes the disc.
- The outer layer travels 0.10 m while the disc travels 0.20 m. The disc overtakes a 0.10 m length of outer water.

Each part contains 50 g per metre. Relative to the moving disc, 5 g crosses **out** through the core and 5 g crosses **in** through the outer layer in that second. The water in the outer layer is travelling downstream in the laboratory. How can it be entering through the downstream end?

Picture a particle just ahead of the disc in the slow layer. At first the particle lies outside our moving region. The disc catches it and passes it. The particle is now behind the downstream disc, inside the region. It never reversed direction.

The net mass flow rate through this single disc is zero. Yet 10 g crosses it in one second if we count both directions without signs. Even a separate meter on each end reporting zero *net* flow would not establish that we were following a material system.

### The local test for crossing

Look at a small patch of the control surface. Measure both the fluid velocity and the patch velocity along the same outward normal. The difference tells us how fast the fluid separates from the patch in the outward direction:

$$
\text{relative normal velocity}
=\vec{u}\cdot\vec{n}-\text{normal velocity of the surface}.
$$

Here both normal components are signed. Over a short time, the relative normal distance travelled times the patch area gives the signed volume swept through the patch to first order. Multiplying by the local density and dividing by the elapsed time gives the outward mass flow rate per unit area:

$$
\rho\left(\vec{u}\cdot\vec{n}-\text{normal velocity of the surface}\right).
$$

At the downstream disc the normal points downstream. The two relative normal velocities are +0.10 m/s and −0.10 m/s. At the upstream disc the normal points upstream, so **both** velocity projections change sign. The fast core enters there and the slow layer leaves.

For a fixed surface the surface speed is zero, giving the familiar $\rho\vec{u}\cdot\vec{n}$ of Chapter 8. For a material boundary the relative normal velocity vanishes **at every point throughout the motion**. Motion tangent to a smooth patch does not carry fluid through it.

To keep the original water in the second experiment, the inner part of each marked end must advance 0.20 m farther than the outer part every second. In a pipe with a smoothly varying speed, an initially flat sheet of marked particles gradually bows downstream. The two rigid discs cannot reproduce that motion.

## What else travels with the water?

So far we have weighed the water. An engineer might instead want to know the mass of a dissolved substance in the pipe or the energy carried out each second. Which measurement on the water do we need to add up?

### From a property per kilogram to an amount

Imagine dividing a sample of salt water into two equal portions without changing its composition. Each portion contains half the original mass of salt. The salt mass fraction is unchanged.

The mass of salt is an **extensive property**: we can add the amounts in disjoint portions to recover the original amount. The mass fraction is an **intensive property**: it does not scale with the size of a uniform sample. A quantity expressed per unit mass is called a **specific** quantity. Temperature is intensive too, but adding the temperatures of the portions does not give a total temperature.

Use $\phi$ for the local amount of a chosen scalar property per unit mass of fluid. A small volume $\mathrm{d}V$ contains mass $\rho\,\mathrm{d}V$, so its contribution to the total is $\rho\phi\,\mathrm{d}V$. In the notation of Section 3.2 of the original Theory Guide,

$$
\Phi_{\text{total}} = \int_V \rho(\vec{r},t)\,\phi(\vec{r},t)\,\mathrm{d}V
$$

The integral adds contributions using the density and specific property **at the same location**. We can perform it over the region occupied by our material system or over our chosen control volume. The integrand alone does not say which region to use a moment later.

| Amount to find | Property per unit mass, $\phi$ | Amount per unit volume, $\rho\phi$ | Unit of the integral |
|---|---|---|---|
| Total fluid mass | 1 kg of fluid per kg of fluid | Fluid density | kg |
| Mass of dissolved salt | kg of salt per kg of solution | kg of salt per m³ | kg |
| Internal energy | J per kg of fluid | J per m³ | J |

For a finite volume cell, if the density of the conserved quantity is $q=\rho\phi$, the amount in the cell is

$$
\int_{\Omega_c}q\,\mathrm{d}V=V_c\bar q_c.
$$

This is the definition of the exact cell average. Replacing the average by a value sampled at the cell centre would generally introduce a numerical approximation.

### A sample from the pipe and a sample from the outlet

Give the fast core a uniform salt mass fraction of 1 g/kg and the slow layer a uniform 3 g/kg. Maintain these values at the inlet. Treat the salt as a dilute tracer that does not affect the flow, and neglect diffusion and reactions during the experiment.

If we stop the flow, collect **all the water between the discs** and mix it, the mass of salt in the sample is

$$
(0.050\;\mathrm{kg})(1\;\mathrm{g/kg})
+(0.050\;\mathrm{kg})(3\;\mathrm{g/kg})
=0.200\;\mathrm{g}.
$$

The 0.100 kg sample has a salt mass fraction of **2 g/kg**.

Repeat the experiment, this time keeping the flow running and collecting **one second of discharge**. The salt collected is

$$
(0.015\;\mathrm{kg})(1\;\mathrm{g/kg})
+(0.005\;\mathrm{kg})(3\;\mathrm{g/kg})
=0.030\;\mathrm{g}.
$$

The 0.020 kg sample has a salt mass fraction of **1.5 g/kg**. Both samples were mixed thoroughly. Why do the readings differ?

Half the water *present* is in the saltier outer layer, but only a quarter of the water *leaving each second* comes from that layer. The first measurement weights the mass fraction by the mass stored. The second weights it by the mass crossing the outlet.

On a fixed control surface, multiplying the outward mass flux density by the local amount per kilogram gives the outward **advective flux density** of the property. Adding the contributions over the entire surface gives the expression from Section 3.3 of the original Theory Guide:

$$
\text{Convective outflow} = \oint_{\partial V} \rho\phi(\vec{u}\cdot\vec{n})\,\mathrm{d}A
$$

This is a **net** outward rate. The outlet contributes +0.030 g/s of salt. The inlet contributes −0.030 g/s, and no solution crosses the wall. The net rate is zero. The beaker measures the outlet contribution alone.

The same distinction explains why the first chapter asked for the temperature of the **mixed discharge**. Under the constant specific heat assumptions used there, the faster stream contributes more to that reading because it delivers more mass each second. Equal areas alone would give it too little weight.

## Which transfers disappear when we change the boundary?

Return to the heater delivering 420 W to the water. The choice of control surface determines where that number appears in an energy balance.

**Enclose the water alone.** Energy enters through the inner wall by conduction. No water crosses that wall. At the discs, water carries energy across the control surface. A wall that stops mass transfer need not stop heat transfer.

**Enclose the water and the solid pipe wall together.** The same 420 W leaves the solid and enters the water at an interface now inside the control volume. It cancels when we add the solid and fluid balances, just like the shared face in Chapter 8. We now need the transfer at the outside of the wall. During warm-up some of the energy supplied there can remain in the solid.

**Follow the marked water.** Once a marked particle passes the downstream disc, its energy still belongs to the material system. There is no advective transfer through the system's own boundary. Heat transfer and work can still change its energy. As fresh water replaces marked water along the heated wall, we cannot assign the entire heater output to the original system simply because it received that power at the start.

## Recovering the system from measurements at the discs

Go back to the instant the two observers started the clock. Wait just one second in the two-speed experiment. No newly admitted water has had time to traverse the pipe. There are now three portions to consider:

| Portion after one second | Mass | In the fixed section? | In the original system? |
|---|---|---|---|
| Marked water still between the discs | 80 g | Yes | Yes |
| New water that entered upstream | 20 g | Yes | No |
| Marked water that passed downstream | 20 g | No | Yes |

Suppose we know the amount of an extensive property in the fixed section at this later instant. To recover the amount belonging to the original system, **subtract what belongs to the new water and add what belongs to the departed water**. The 80 g common to both observations needs no correction.

For mass the two corrections cancel. For energy, 20 g of warmer water can carry more energy than 20 g of cooler water. Equal masses give us no reason to discard the two energy contributions.

There is one detail to settle before we can turn this observation into a rate equation. The table identifies the portions **at the end of the second**. An instrument at a disc measures each portion **as it crosses**. The incoming water may already have warmed by the time we finish the count.

What happens to that distinction as we shorten the observation interval and divide the change by its duration? The **Reynolds transport theorem** will let us calculate the rate of change for the same matter using measurements inside a control volume and on its surface.
