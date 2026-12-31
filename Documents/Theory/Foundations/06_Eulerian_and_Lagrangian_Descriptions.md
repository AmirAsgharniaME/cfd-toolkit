# Eulerian and Lagrangian Descriptions

The two thermometers in the heated pipe both read 24 °C when they meet. A moment later the fixed thermometer still reads 24 °C, while the one travelling with the water reads a little more. Suppose we lose the travelling thermometer. **Can we reconstruct its entire record using only instruments attached to the pipe?**

We have two kinds of instrument available. A thermometer tells us the temperature of the water passing it. A velocity probe tells us how fast that water is moving and in which direction. Let us see what we can do with a row of each.

## Reading the station records

Place three stations on a straight line parallel to the pipe axis, 3 cm apart. The first is at the point we studied in the previous chapter. For this short stretch, suppose that the water on the line moves straight downstream at a constant 0.30 m/s and that the temperature increases uniformly downstream at 3 K/m. Both fields are steady.

Each station records the temperature every tenth of a second. At the instant we start the clock, we mark the water passing the first station.

| Time | First station | Second station | Third station |
|---|---|---|---|
| 0.00 s | **24.00 °C** | 24.09 °C | 24.18 °C |
| 0.10 s | 24.00 °C | **24.09 °C** | 24.18 °C |
| 0.20 s | 24.00 °C | 24.09 °C | **24.18 °C** |

Read down the first column of temperatures. The instrument reports no change. Now read the bold entries diagonally. In 0.10 s the marked water travels 0.030 m, exactly the distance to the second station. In another 0.10 s it reaches the third. The bold entries reproduce the readings of the lost thermometer at those three instants.

We used the velocity measurements to decide **which temperature reading belongs to the marked water**. Without them we could read every entry in the table and still not know whether the water took a tenth of a second or a full second to get to the next station.

There is a third way to read the table. Read across any one row. We now have a temperature profile at one instant. In this example the numbers are the same as those on the diagonal, but the measurements on the row were made on three different portions of water. If the heater setting changes, the distinction becomes visible in the numbers too.

## What stays fixed when time advances?

In the **Eulerian description**, we identify an observation by its position in space and the time at which we make it. A column of our table is the history at one fixed position. A row samples the field at one time. Both are Eulerian records.

In the **Lagrangian description**, we identify a particular fluid particle and record what happens to it as time advances. The diagonal is a Lagrangian history reconstructed from Eulerian measurements.

A **fluid particle** here is a material point of the continuum. We can picture it as a very small parcel of water whose identity we retain as it moves. Its velocity is the local fluid velocity introduced when we averaged over molecular motion. We are not trying to follow the erratic path of one water molecule.

The distinction between the descriptions is particularly easy to see if we change the speed. Let the water travel at half the previous speed while we maintain the same temperature profile. The entire table of fixed readings remains unchanged. At 0.10 s, however, the marked water is only halfway to the second station. Its temperature is now 24.045 °C. The same Eulerian temperature field can give different particle histories when the velocity field changes.

### A position that serves as a name

Imagine painting a small dot on a rubber sheet before stretching it. We can identify the dot by where we painted it on the original sheet, even after it moves far from that position. This is a familiar way of describing deformation in solid mechanics.

We can do the same thing with water. Choose one reference instant and label each fluid particle by its position at that instant. The reference position stays with the particle as its **label**. The current position tells us where to look for it now. There is no requirement that the fluid be at rest at the reference instant.

In the pipe, the label of our marked particle is the position of the first station at the start of the experiment. After 0.20 s its current position is at the third station. The water now at the first station has a different label.

The rule that takes a label and a time and returns the current position is called the **motion**. With the label held fixed, the successive positions trace a **trajectory**. With time held fixed, the same rule tells us where all the labelled particles are at that instant.

### Reading the equations of motion and observation

The following equations adapt the notation of *Eulerian and Lagrangian Views in Fluid Mechanics*, Sections 1.1–1.2 of the original Theory Guide. Read the capital position vector as the particle label, the lower-case position vector as the current position, and the last argument as time.

$$
\vec{r}=\vec{\chi}(\vec{X},t)  \qquad (1)
$$

The Greek letter chi denotes the motion. At the reference instant the output position is the label itself. To find the velocity of one particle, vary the time in this expression while keeping the label fixed:

$$
\vec{v}(\vec{X},t)=\frac{\partial\vec{\chi}}{\partial t}(\vec{X},t)  \qquad (2)
$$

Why is there a partial derivative here if we are following a particle? The motion takes both a label and a time as inputs. The partial derivative specifies which input we vary. Once we select one label, the result is just the ordinary time derivative of that particle's trajectory.

The velocity probes give us a different way to specify velocity. We supply a current position and a time, without first deciding which particle is there:

$$
\vec{u}=\vec{u}(\vec{r},t)  \qquad (3)
$$

At the instant the marked water passes a probe, its velocity must equal the velocity measured there. We can therefore put the position returned by the motion into the velocity field:

$$
\vec{v}(\vec{X},t)=\vec{u}(\vec{\chi}(\vec{X},t),t)  \qquad (4)
$$

The two velocity symbols distinguish the inputs to the two functions. They describe the same physical velocity at the meeting of particle and probe. The same construction gives the history of a scalar property such as temperature:

$$
\phi_L(\vec{X},t)=\phi(\vec{\chi}(\vec{X},t),t)  \qquad (5)
$$

Read the right-hand side from the inside out. **Find the particle. Then read the field there at that same time.** At 0.10 s the inner calculation selects the second station. The outer one reads 24.09 °C. The subscript on the left identifies the history we are building for one particle.

The current position $\vec{r}$ is distinct from the reference-position label $\vec{X}$, which is not a pressure or a cell index. The velocity symbols describe physical velocity, not the stored sample sequence named $u$ in the symbol registry.

## How far can we get with fixed probes?

Our three stations happened to be in exactly the right places. In a bend the marked water might miss the second probe altogether. Even in a straight pipe the speed might change between stations.

Suppose instead that we know the velocity and temperature fields throughout the region for the whole duration of the experiment. Starting at the particle's known position, we can use its current velocity to estimate its displacement over a short time. At the new position and time we look up the velocity again. Repeating this procedure builds an approximate trajectory. We sample temperature at the same sequence of positions and times.

Using the initial velocity throughout each step is an approximation whenever the particle velocity changes during that step. If the fields themselves are only known at a set of points and times, we must also estimate values between samples. Taking smaller time steps can improve the first approximation without restoring information missing from the measurements.

So the answer to our opening question depends on what the instruments tell us. With a known starting point and a sufficiently smooth velocity field that determines a unique trajectory, we can reconstruct the history from the fields for as long as the particle remains in the region covered. A few fixed thermometers alone do not generally determine that history.

There is one further assumption hidden in the experiment. The lost thermometer must have moved **with the water**. A heavy bead can sink through the water while the flow carries it downstream. Following the bead gives a Lagrangian history of the bead. It need not give the history of any one fluid particle.

## What does a line of dye show?

A photograph of a thin coloured line in a flow is often easier to obtain than a complete set of velocity measurements. Before interpreting the photograph, we need to know how the line was made. Imagine that our marks move with the fluid, do not disturb it and spread negligibly by diffusion during the experiment.

### Freeze the velocity field: a streamline

Take a snapshot of the velocity vectors throughout the flow. Starting at a point where the velocity is nonzero, draw a short segment in its direction. Continue so that the curve is everywhere tangent to the local velocity in **that same snapshot**. The curve is a **streamline**.

We can draw a whole family of streamlines from one instantaneous velocity field. No time has elapsed in the flow while we move our pencil across the page.

### Follow one mark: a pathline

Mark one fluid particle and record its position at successive times. The curve traced out by that particle is its **pathline**. A long exposure of one luminous tracer can reveal a pathline if the tracer faithfully follows the fluid.

Every tangent to the pathline points along the velocity that the particle had **when it was there**. Unlike the streamline construction, we use a succession of snapshots.

### Keep marking at one point: a streakline

Continuously introduce dye at a fixed point. Take a short exposure at the end of the experiment. Close to the source we may see recently marked water. Farther away we may see water marked much earlier. The locus of the particles that passed through the source during the release and are observed at the chosen instant is a **streakline**.

A pathline collects many positions of one particle. A streakline collects one simultaneous position from each of many particles.

### One flow, three different curves

Consider a wide region where the velocity is the same everywhere at any one instant, but turns with time. The eastward component stays at 1 m/s. The northward component starts at zero and increases uniformly to 2 m/s in 2 s. At the start we mark one particle at the source. We also release dye continuously from that point for the full 2 s.

At the final instant, draw a north–south measuring line 1 m east of the source. Put the zero mark directly east of the source and measure northwards. Where does each of our three curves cross the line?

- **Streamline through the source at 2 s.** The final velocity points 2 units north for each unit east. The entire snapshot has this direction. The crossing is at the 2 m mark.
- **Pathline of the first particle.** The particle crossed the measuring line after 1 s. During that first second its northward speed rose from 0 to 1 m/s, averaging 0.5 m/s. The crossing is 0.5 m north.
- **Streakline at 2 s.** The particle now on the measuring line has travelled for 1 s, so it left the source at 1 s. From 1 s to 2 s its northward speed rose from 1 to 2 m/s, averaging 1.5 m/s. The crossing is 1.5 m north.

All three answers use the same velocity field. The pathline calculation uses the first half of the experiment, the streakline calculation uses the second half, and the streamline calculation uses only the final instant.

The construction keeps a different input fixed in each case: the streamline fixes observation time at 2 s; the pathline fixes the particle marked at 0 s; the streakline fixes the source and observation time while varying the release time. The particle on the streakline at the measuring line is therefore not the initially marked particle.

In a steady velocity field with unique trajectories away from stagnation points, a particle always encounters the same direction at a given location. A pathline and a streakline from the same source then lie along the same streamline. A finite exposure or a finite release may show only part of that curve. In an unsteady flow the curves can differ, as they do here, although they need not differ in every unsteady flow.

### Mark a whole line at once: a timeline

Return to the water between parallel plates. At one instant mark a straight line of particles perpendicular to the plates. The marked particles move together as a set, and their later positions form a **timeline**. We do not add any new marks.

Take two marks initially 1 mm apart vertically. In the linear shear flow of the previous chapter the upper one travels to the right 0.08 m/s faster than the lower one. After 0.010 s it has pulled ahead by 0.8 mm. The vertical separation is still 1 mm. The line has tilted even though every individual particle has travelled horizontally.

This flow is steady. Its streamlines, pathlines and streaklines from a point all run horizontally. The timeline cuts across them. It shows how a set of neighbouring particles changes its arrangement, information that we cannot obtain by following just one of them.

## Which water is inside the pipe section?

Imagine two transparent discs drawn across the heated pipe, one at each end of the section we studied in the first chapter. At the start of the experiment, mark all the water between them. Now make two different promises about what we will observe.

**Keep the discs in place.** We have selected a fixed **control volume**. Some marked water leaves through the downstream disc and unmarked water enters upstream. Under the steady conditions of the first chapter, 0.020 kg enters and 0.020 kg leaves each second. The mass inside stays constant while its membership changes.

**Keep every marked particle.** We have selected a **material volume**. Its ends move with the local water. Where water near the centre moves faster than water near the wall, the initially flat ends bow downstream. Sliding two rigid discs at the mean speed would lose some of the marked water and admit some unmarked water.

A material boundary moves with the fluid, so there is no advective mass transfer across it. This does not make it an insulating boundary. Heat can conduct from warmer water outside the marked set to cooler water inside it. Forces can also act across the boundary. The mass of the marked water can remain constant while its temperature and velocity change.

| Question | Eulerian description | Lagrangian description |
|---|---|---|
| What identifies a record as time advances? | A chosen spatial position | A chosen particle label |
| Which temperature readings do we compare? | Readings at the same station | Readings along the particle trajectory |
| How did we extend the observation to a region? | Keep the pipe section fixed | Keep the same material particles |
| What happens at the ends of that region? | Water can enter and leave | The ends travel and deform with the water |

On a stationary finite-volume mesh, a cell occupies a fixed region of space. Its field value describes that region according to the chosen sampling or averaging convention. The cell does not acquire a new identity each time different water enters it. To account for what the water carries from one cell to the next, we need the transfers through their shared face.

We can also follow marked particles through a velocity field computed on that mesh. The field answers questions about places, and the trajectories answer questions about histories. A single calculation can use both descriptions.

## When the heater setting changes

Return to the first station. The water is moving downstream at 0.30 m/s and the temperature still rises downstream at 3 K/m. This time, however, the heater power has been reduced. At the instant the marked water passes, the fixed thermometer reads 24 °C and its reading is **falling at 0.60 K/s**.

Is the marked water cooling too? To answer, we need to compare two temperatures taken at different positions **and** different times. In the next chapter we will separate those two changes and put them back together as the **material derivative**.
