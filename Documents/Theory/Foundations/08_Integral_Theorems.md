# Integral Theorems

In the heated pipe of Chapter 1, the wall supplies 420 W to the water. Suppose we could also measure the divergence of the conductive heat flux density at every point in the water. We multiply each reading by the small volume it represents and add the results over the heated section.

**Should the sum approach +420 W, −420 W or zero?**

There is a reason to consider each answer. The water gains 420 W from the wall. The divergence we met in Chapter 5 counts what goes *out*. And in steady operation the energy stored in the section does not change.

To decide between them, we need to specify which transfer we are measuring and draw the entire surface across which we measure it.

## Two measurements of the same transfer

Take the water between two fixed cross-sections, one just before the heater and one just after it. The boundary consists of the two end discs and the cylindrical surface where the water meets the pipe wall. The wall material itself lies outside our region.

### Starting at the surface

Imagine covering the boundary with small patches. At each patch draw a unit arrow perpendicular to the surface, pointing out of the water region. This is the **outward unit normal**. At the upstream disc it points upstream, at the downstream disc it points downstream, and along the cylindrical surface it points from the water into the wall.

The heat flux density is a vector. Its component along the normal tells us how much energy crosses the patch by conduction per unit area per second. A component tangent to the patch carries energy along it without crossing it. Taking the dot product with the unit normal selects the component we want, including its sign.

Suppose a small patch of wall has area 2 cm² and the normal component of the conductive heat flux density is uniformly −5,000 W/m² there. Its contribution to the outward rate is

$$
(-5{,}000\;\mathrm{W/m^2})(0.0002\;\mathrm{m^2})=-1\;\mathrm{W}.
$$

One watt enters the water through that patch. If we had drawn the normal out of the wall material instead, the same transfer would count as one watt leaving the wall.

Adding these signed rates over the whole boundary gives a **surface integral**. When the normal component varies across a patch, we can use its exact area average or take the limit of sums over finer patches. On a curved wall the normal itself changes from point to point.

### Starting inside the water

Now imagine filling the water region with small boxes. At each point the divergence of the conductive heat flux density tells us the local net outward conductive rate per unit volume. Its units are W/m³. Multiplying by a small volume gives a contribution in watts.

Adding those contributions in the limit of finer subdivisions gives a **volume integral**. Both measurements now give watts, but the second one appears to count transfers across a great many surfaces that the first measurement never touches. Where do those contributions go?

## The divergence theorem

The **divergence theorem**, also known as **Gauss's theorem**, relates the behaviour of a vector field inside a volume to its flux through the volume's boundary. In the notation of Section 2 of the original Theory Guide, for a vector field $\vec{F}$ defined on a volume $V$ with closed boundary $\partial V$, it states that

$$
\int_V \nabla \cdot \vec{F}\,\mathrm{d}V = \oint_{\partial V} \vec{F} \cdot \vec{n}\,\mathrm{d}A  \qquad (10)
$$

In Eq. (10), $\vec{n}$ is the outward unit normal to the boundary, and $\vec{F} \cdot \vec{n}$ is the outward flux per unit area. The circle on the integral sign reminds us to include the **entire closed surface**. Flux leaving the volume is positive; flux entering it is negative. The result is the **net outward flux**.

The measures $\mathrm{d}V$ and $\mathrm{d}A$ represent volume and area elements. This continuum outward normal belongs to the chosen region; it is not automatically the owner-outward face normal $\vec{n}_f$. On a shared face the continuum normals of the two cells oppose one another, while a single owner-oriented reference can be used for both balances with the appropriate incidence sign.

A sufficient set of conditions for this form of the theorem is a bounded volume with a piecewise smooth boundary and a field with continuous first derivatives in a neighbourhood of the volume and its boundary. A box is allowed. The normal changes abruptly at an edge, but the edge itself has no surface area. We can integrate over each face separately.

In Cartesian coordinates the divergence on the left is

$$
\nabla \cdot \vec{F} = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y} + \frac{\partial F_z}{\partial z}  \qquad (11)
$$

A positive divergence indicates a local excess of outward flux; a negative divergence indicates a local excess of inward flux. Regions of opposite sign can cancel in the volume integral. Measuring zero net flux through one closed surface therefore does not establish that the divergence vanishes everywhere inside it.

Nothing in Eq. (10) requires the field to be steady. For a time-dependent field we make both measurements at the **same instant**.

### Which field are we integrating?

Apply the theorem to the pipe three times, keeping the surface fixed and changing only the vector field.

| Vector field | What its divergence measures locally | What the closed surface integral gives |
|---|---|---|
| Fluid velocity | Net volume flow per unit volume, s⁻¹ | Net outward volume flow rate, m³/s |
| Mass flux density, density times velocity | Net mass flow per unit volume, kg/(m³·s) | Net outward mass flow rate, kg/s |
| Conductive heat flux density | Net conductive heat rate per unit volume, W/m³ | Net outward heat rate by conduction, W |

For example, with the mass flux density $\vec{F}=\rho\vec{u}$, the divergence is $\nabla\cdot(\rho\vec{u})$. In the steady pipe, 0.020 kg/s enters at the upstream disc and 0.020 kg/s leaves at the downstream disc. No mass crosses the wall. The integral is zero even though the water is flowing.

For **conduction**, suppose the full 420 W reaches the water by conduction across the wall and we neglect axial conduction through the two discs. The outward contributions are

$$
\underbrace{0\;\mathrm{W}}_{\text{upstream disc}}
+\underbrace{0\;\mathrm{W}}_{\text{downstream disc}}
+\underbrace{(-420\;\mathrm{W})}_{\text{wall}}
=-420\;\mathrm{W}.
$$

By Eq. (10), the volume integral in the opening question is **−420 W**.

The other two numbers belong to different questions. The water **gains** 420 W by conduction. The rate of change of energy **stored** in the fixed section is zero in steady operation because the flowing water carries away the extra energy. If we include only the conductive flux, we have not counted what the water carries through the discs.

## Why a difference of endpoint values appears

We can see the mechanism behind Eq. (10) with single-variable calculus. In one dimension the divergence theorem reduces to the **fundamental theorem of calculus**. For an interval $[a,b]$ with $a<b$ and a flux component $F_x$ along the positive coordinate direction, the original one-dimensional expression is

$$
\int_a^b \frac{\mathrm{d}F_x}{\mathrm{d}x}\,\mathrm{d}x = F_x(b)-F_x(a)  \qquad (12)
$$

Why subtract the value at the left end? The two values on the right are measured in the **same coordinate direction**. To count outward transfer, we have to look left at the left end and right at the right end. The outward normal components are −1 and +1, respectively.

Imagine heat travelling to the right at a uniform flux density of 4 W/m². The coordinate component is +4 W/m² at both ends. The outward components are −4 W/m² on the left and +4 W/m² on the right. Their sum is zero. Heat passes through the interval, but conduction takes no more energy out than it brings in.

Equation (12) still gives a difference in W/m² for this example. To obtain watts for a straight rod with constant cross-sectional area, uniform axial flux density over each section and insulated sides, multiply both sides by the physical cross-sectional area. The area converts flux density to rate. The signs come from the normals.

### From a line to a box

Take a rectangular box aligned with the Cartesian axes. Focus on the first derivative in Eq. (11). Hold the two transverse coordinates fixed and integrate along a line from the left face to the right face. Equation (12) gives the rightward component at the far end minus the rightward component at the near end.

Now move the line across the whole cross-section. Integrating these endpoint differences over the cross-section gives the total outward flux through the **left and right faces together**. The field need not be uniform over either face. Every line uses its own two endpoint values.

Repeat the argument along the other two axes. The second term in Eq. (11) accounts for the front and back faces, and the third accounts for the bottom and top. Adding the three results gives Eq. (10) for the box.

Place another box against the first. On their common face we integrate the same field over the same area, but the two outward normals point in opposite directions. The two integrals cancel exactly. We can join many boxes this way, and only the exposed faces remain. This explains the cancellation for a collection of boxes. The general theorem also covers curved boundaries such as the wall of our pipe.

## A rod measured from the inside and the outside

Return to the rounded temperature peak in Chapter 5. The end probes are 1 cm to either side of the middle probe. Both read 23.99 °C while the middle reads 24.00 °C. The profile is quadratic, the sides are insulated and the conductivity is constant at 2 W/(m·K). Let the rod have a cross-sectional area of 1 cm².

At the middle plane the temperature gradient is zero. No heat crosses it by conduction. **How much heat leaves the 2 cm section through its ends at this instant?**

### Measure the interior

Chapter 5 gave a temperature curvature of −200 K/m² throughout this quadratic profile. Multiplying by the negative conductivity gives a uniform conductive divergence of +400 W/m³. The section volume is 0.020 m times 0.0001 m². The volume integral is therefore

$$
(400\;\mathrm{W/m^3})(0.020\;\mathrm{m})(0.0001\;\mathrm{m^2})
=0.0008\;\mathrm{W}=0.80\;\mathrm{mW}.
$$

### Measure the ends

The slope is zero at the middle and decreases by 200 K/m for every metre we move right. At 0.010 m to the left it is +2 K/m; at 0.010 m to the right it is −2 K/m. Fourier's law gives the rightward heat flux density by multiplying each slope by the negative conductivity.

| End | Rightward flux density | Outward normal component | Outward flux density | Outward rate |
|---|---|---|---|---|
| Left | −4 W/m² | −1 | +4 W/m² | +0.40 mW |
| Right | +4 W/m² | +1 | +4 W/m² | +0.40 mW |

Both ends lose heat. Adding the two rates gives **+0.80 mW**, exactly the result obtained from the interior. Adding the two *rightward* components without first accounting for the normals would have given zero.

### Move the dividing plane away from the peak

If we divide the rod at the middle probe, the shared transfer is zero and we cannot see the cancellation at work. Instead, draw an imaginary cut **5 mm to the right of the peak**. Leave the rod intact.

At the cut the temperature slope is −1 K/m. The heat flux density is 2 W/m² to the right, so 0.20 mW crosses from the longer piece into the shorter one. Write a separate outward total for each piece.

| Region | Left end of rod | Imaginary cut | Right end of rod | Net outward rate |
|---|---|---|---|---|
| Left 15 mm | +0.40 mW | +0.20 mW | — | +0.60 mW |
| Right 5 mm | — | −0.20 mW | +0.40 mW | +0.20 mW |
| Whole 20 mm | +0.40 mW | — | +0.40 mW | +0.80 mW |

The left piece has three times the volume of the right piece. Since the divergence is uniform, its net outward rate should be three times as large. It is. When we add the two rows, the 0.20 mW at the cut disappears from the total. It was essential to both individual answers.

## What a finite volume method must preserve

Call each piece a cell and the cut an internal face. The two pieces have given us a practical rule: **use one transfer rate for the shared face and count it with opposite signs in the two cells**.

In finite volume notation, choose one of the cells as the owner of face $f$. Let $Q_f$ be the integrated transfer rate, positive out of the owner. For a cell $c$, the incidence sign $\sigma_{c,f}$ is +1 if it owns the face and −1 if it is the neighbour across that face. The net outward rate over all faces of the cell is

$$
\sum_{f\in\mathcal F(c)}\sigma_{c,f}Q_f.
$$

Choosing the longer piece as owner makes $Q_f=+0.20\;\mathrm{mW}$ at the cut. Choosing the shorter piece makes $Q_f=-0.20\;\mathrm{mW}$. The incidence signs also reverse, so neither cell's outward total changes.

So far the calculation is exact. Splitting a surface integral into face integrals introduces no numerical approximation. In a computation we usually have only a few field values from which to estimate each integral. For example, on a flat face of area $A_f$ we might use the owner-outward normal flux density $J_{n,f}$ at the face centre and write

$$
Q_f\approx A_f J_{n,f}.
$$

This integration rule is exact if the sampled value equals the face average. Estimating the flux density itself from nearby temperatures is a separate possible source of error.

Suppose we estimate the transfer at the cut as 0.25 mW to the right, keeping the end rates exact. The left piece now gives 0.65 mW and the right piece 0.15 mW. Their sum is still 0.80 mW. **A correct total can hide two incorrect cell results.**

If instead the left cell reports 0.25 mW leaving at the cut while the right cell reports only 0.20 mW entering, the two totals add to 0.85 mW. The extra 0.05 mW crosses no part of the outer boundary. We created it by assigning two different rates to one transfer.

## A different boundary measurement: circulation

There is another way to measure a vector field along a boundary. In the shear flow between parallel plates, the water moves to the right everywhere inside the gap. Draw a rectangle in the plane of the flow. As we walk around the rectangle, does the water help us as much as it opposes us?

For this question we want the velocity component **along** each edge, rather than across it. Multiply the signed tangential component by a short distance along the path and add around the closed loop. This line integral is the **circulation** of velocity.

**Stokes' theorem** relates that circulation to the curl inside the loop. For a smooth velocity field on and near an oriented surface with a piecewise smooth boundary, it gives

$$
\oint_{\text{boundary curve}}\vec{u}\cdot\mathrm{d}\vec{\ell} =
\int_{\text{surface}}(\nabla\times\vec{u})\cdot\vec{n}\,\mathrm{d}A.
$$

Here $\mathrm{d}\vec{\ell}$ is a short directed step along the curve. The dot product counts motion along our walk positively and motion against it negatively. The surface normal fixes the positive direction of the walk by the right-hand rule: point your thumb along the normal and follow the curl of your fingers. For a normal pointing out of the page, walk anticlockwise.

Take a rectangle 10 mm wide and 1 mm high in the linear shear flow of Chapter 5. The water at the top moves 0.08 m/s faster to the right than the water at the bottom.

- Along the bottom we walk right, with the flow.
- Along the top we walk left, against the faster flow.
- Along the vertical edges the velocity has no component along our walk.

The circulation is the bottom speed minus the top speed, multiplied by the width:

$$
(-0.08\;\mathrm{m/s})(0.010\;\mathrm{m})=-0.0008\;\mathrm{m^2/s}.
$$

The out-of-page component of curl is −80 s⁻¹ throughout the rectangle. Integrating it over the surface gives

$$
(-80\;\mathrm{s}^{-1})(0.010\;\mathrm{m})(0.001\;\mathrm{m})
=-0.0008\;\mathrm{m^2/s}.
$$

Now ask how much water crosses the same rectangle's perimeter in the plane. At each height, just as much flows in through the left edge as flows out through the right. None crosses the top or bottom. The net outward flow per unit depth is zero, even though the circulation is not.

The two theorems pick out different components. Gauss's theorem measures transfer **through** a closed surface. Stokes' theorem measures circulation **around** the boundary of a surface. When we divide the rectangle into smaller rectangles, their common edges are walked in opposite directions, just as the common faces of adjacent volumes have opposite outward normals.

## What changes when we wait?

Return to the water between the two discs. At one instant we can draw a second boundary around exactly the same water, this time marking the particles on the boundary so that we can follow them. The two regions coincide. The divergence theorem gives the same result for either region at that instant.

Wait a short time. The fixed discs still enclose the heated section, but the marked water has moved. Some of the energy carried through the downstream disc is still with the water we marked. Whether we count that energy as having left depends on which boundary we chose to follow.

The divergence theorem compares two spatial measurements at one instant. To write a rate of change, we first have to decide **what must be the same at the next instant: the matter or the region?** That choice distinguishes a material system from a fixed control volume.
