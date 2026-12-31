# CFD Theory Guide Architecture

**CFD Toolkit · Editorial plan for owner review**

The Theory Guide is one book about computational fluid dynamics (CFD) through the finite volume method (FVM). It follows a physical problem from modelling assumptions to conservation laws, discrete equations, a numerical solution and a check of what that solution means. Readers who want to build a solver can follow the same path into C++.

**Write the full explanation once.** Teach common principles independently of dimension. When a component guide already teaches a specialisation, use that guide as the chapter. Write a separate chapter when the reader needs to connect several ideas to solve a problem.

**First destination:** a reader can derive and check the steady temperature distribution in a rod without opening a source file, then trace the same calculation through CFD Toolkit. **First editorial task:** map the existing guide to its destinations and pilot the transition from physical modelling through `Domain1D` to mesh construction. Do not split the manuscript first.

## 1. Who the book is for

Assume an engineering student who knows introductory physics, single-variable calculus, basic partial differentiation, vectors and elementary linear algebra. Introduce continuum mechanics, vector differential operators, conservation laws and numerical methods before relying on them. Prior CFD experience is unnecessary. Only the implementation path assumes familiarity with C++.

The introduction to `Theory_Guide.md` explains the toolkit’s long-term purpose: to make the reasoning behind finite-volume transport and fluid-flow solvers accessible, reproducible and traceable to code. It should not read like a release report. The scope includes Navier–Stokes and pressure–velocity coupling even when a corresponding solver is unavailable.

| Reading path | How to follow the book | What the reader should be able to do |
|---|---|---|
| Physical modelling | Read the physical foundations, assumptions, Physics layers and case interpretations. | Explain what has been modelled, what was neglected and when the model fails. |
| Numerical CFD | Add the derivations, Mathematics layers, complete formulations and verification cases. | Derive the discrete problem and assess the result without reading C++. |
| Solver development | Continue into C++ Implementation and follow the same case through the source and tests. | Connect each numerical contribution to its implementation and identify what the evidence establishes. |

## 2. The book in reading order

The parts below define the long-term contents, not a list of completed chapters. They describe learning dependencies, not a requirement to finish every earlier topic before working on a case.

| Part | Material in teaching order | Question the reader can answer |
|---|---|---|
| I. Physical and mathematical foundations | Continuum and properties; domains, boundaries and fields; gradient, divergence, curl and Laplacian; Eulerian and Lagrangian descriptions; material derivative; integral and transport theorems. | How do we describe a quantity at a location, following matter and across a surface? |
| II. Conservation laws and governing equations | System and control volume; accumulation, transport and sources; integral and differential balances; constitutive laws; mass, momentum, Navier–Stokes, energy and species; initial and boundary data. | What follows from conservation, and what requires a physical model? |
| III. General finite volume method | Partitioning, geometry, topology and orientation; cell averages and point values; cell balances, face transfers and cancellation; spatial and temporal approximations; boundary and source treatment; assembly. | How does a continuous balance become coupled algebraic equations? |
| IV. Numerical solution and error | Matrix structure, direct and iterative solution, nonlinear iteration, residuals, conditioning, round-off, discretisation error, stability and convergence. | What does solving the algebraic system establish, and what remains uncertain? |
| V. One-dimensional FVM | Dimensional reduction, interval, mesh, fields, steady diffusion, boundary contributions, solution and rod verification; later advection–diffusion and transient transport. | Can I work a complete problem by hand and relate it to the toolkit? |
| VI. Two-dimensional FVM | Planar modelling, face normals and measures, connectivity, reconstruction, non-orthogonality and sparse assembly. | Which parts of the 1D argument depended on a line of adjacent cells? |
| VII. Three-dimensional FVM | Volumes, face area vectors, spatial reconstruction, mesh quality and three-dimensional cases. | What changes in geometry and approximation, and which balances survive? |
| VIII. Advanced flow algorithms | Incompressibility and pressure–velocity coupling; pressure correction, SIMPLE and PISO; later branches for compressible flow and turbulence modelling. | How do momentum, pressure and face mass fluxes work together to satisfy continuity? |
| IX. Applications, verification and validation | A cross-index of worked cases, analytical comparisons, refinement studies, benchmarks and comparisons with physical measurements. | Did we solve the equations correctly, and do they represent the intended physical system? |

**Short route to the first solve:** fields and fluxes → fixed-volume conservation and Fourier’s law → a face-based cell balance → the 1D rod → tridiagonal solution → analytical and conservation checks. Introduce the necessary parts of IV at the point of use. Neither the full momentum derivation nor advanced iterative methods are prerequisites for this route.

Cases belong beside the methods they exercise. Part IX links to those same cases by physical problem and by the question being tested. A reader does not have to finish Part VIII to check a 1D solution.

## 3. Where an explanation belongs

Choose the chapter by the question being answered, not by the number of classes in the source tree.

| If the reader asks… | Primary home | What belongs elsewhere |
|---|---|---|
| What principle or method applies across dimensions? | A general chapter in `Theory/` owns the derivation and its assumptions. | A specialised chapter recalls the result and explains what changes. |
| How does this concept work in a particular component? | The existing component guide owns its Physics, Mathematics and C++ Implementation. | The book index points directly to the guide, not to a second theory-only version. |
| How do several concepts form one model, equation or algorithm? | An integrating chapter owns the argument connecting them. | Link to individual derivations and contracts rather than reproducing them. |
| Does the method work for this problem? | A worked case owns its inputs, reference, procedure, evidence and interpretation. | Other chapters link to the case instead of copying its results. |
| Where can I look up a supporting result? | An appendix or the existing notation registry. | Keep reasoning essential to the current lesson in the main text. |

A brief reminder, a repeated equation with its assumptions or a new example is useful. A second derivation maintained independently is not. If a component chapter lacks a necessary explanation within its scope, improve that explanation there. If the missing idea applies across components, teach it once upstream.

**Example: SIMPLE.** Part II establishes continuity and momentum. Part VIII explains the coupling problem, derives the pressure-correction argument and follows one SIMPLE iteration. A 2D case shows how the geometry and boundary data enter that iteration. A future component guide explains the operations it actually implements. Do not rederive SIMPLE in each dimension or reconstruct the algorithm from an API inventory.

## 4. When a component guide counts as a chapter

Use the existing three layers. A guide is ready for the scientific reading path when a reader can close the source files, skip Layer 3 and still do the following:

- Explain the physical or numerical need, the assumptions and the limits of the model.
- Follow the reasoning from definitions to the result, distinguishing identities, approximations and machine constraints.
- Work a representative example or decide a meaningful boundary case, then state what the next topic needs from this one.

Layer 3 remains the implementation reference. It should be possible to trace a code decision back to the mathematical condition and physical motivation. A utility with no independent teaching objective can remain a reference rather than becoming a required chapter.

**Navigation.** The dimension index gives the prerequisite, learning question and next topic for each entry. At the end of Mathematics, offer a route to the next scientific topic as well as the option to continue to C++. After Layer 3, return to the same sequence. Use descriptive topic titles in the contents and retain the actual guide filenames. Link only to existing files and checked headings.

### Pilot: the interval is not the mesh

| Reading stop | New question | Where the explanation ends |
|---|---|---|
| General domains and fields | What is the region of interest, and where are its boundaries? | Before interval-specific operations or storage. |
| One-dimensional modelling | When may a real rod be represented along its length? | Explain transverse variation, lateral heat exchange and cross-sectional area before choosing a mesh. |
| `FVM1D/Domain1D/Domain1D.md` | What makes the interval valid, and what follows from its endpoints? | The endpoints determine length and membership. No particular mesh is guaranteed. |
| Mesh and grading guides | Can the requested faces be represented in strict order, and how are cells connected? | Establish usable geometry and connectivity, not the values of the unknown field. |

**Test the hand-off:** ask whether a valid interval guarantees that every requested subdivision has distinct representable face coordinates. The answer is no. The reader should be able to explain why the interval can remain valid while mesh construction rejects a subdivision. If the transition is unclear, repair the missing explanation or link rather than writing another domain chapter.

## 5. The first complete application

Use steady conduction in a rod to connect the chapters. Start with constant cross-sectional area and conductivity, no lateral heat loss, no volumetric generation and prescribed temperatures at both ends. Keep physical area explicit before introducing any unit-area convention.

1. **Model.** Explain the reduction to one spatial coordinate and derive the expected linear temperature profile independently of the numerical solution.
2. **Discretise.** Use the domain, mesh and field chapters. On a small mesh, draw one shared face and both ends. Distinguish flux density from heat rate and centre values from cell averages.
3. **Assemble.** Trace one internal transfer into two rows with opposite outward signs. Add the prescribed boundary contributions. Show the complete system, including the right-hand side.
4. **Solve.** Explain why nearest-neighbour coupling gives a tridiagonal system here. Refer to the general tridiagonal solution method rather than treating it as a law of 1D physics.
5. **Check.** Compare temperatures at the actual sample locations with the analytical profile. Independently check the net outward heat rate. A small algebraic residual alone answers neither question.
6. **Extend.** Introduce a nonuniform mesh or a constant volume source as a separate case. Use a nontrivial error case for a refinement study; reproducing a linear profile alone does not establish an observed order of accuracy.

The integrating chapter owns the complete derivation. The worked case owns the chosen inputs and measured comparison. The C++ route follows the same case into the implementation. Proposed checks are not reported results, and comparison with an analytical solution is verification, not experimental validation.

## 6. Files and responsibilities

The book is organised by links. Its chapters need not all live under `Theory/`. The target layout below is relative to the repository root; it is not an inventory or an instruction to create empty directories.

```text
Documents/
├── Theory_Guide.md                    Entry point and live contents
├── Theory/                            Shared scientific chapters
│   ├── Foundations/
│   ├── Governing_Equations/
│   ├── Finite_Volume_Method/
│   ├── Numerical_Methods/
│   ├── Flow_Algorithms/
│   └── Appendices/
├── FVM1D/
│   ├── FVM1D.md                       Local reading order
│   ├── Domain1D/Domain1D.md           Existing chapter, reused in place
│   ├── Formulations/                  Cross-component derivations
│   └── Applications/                  Worked problems and evidence
├── FVM2D/                             Same navigation principle
├── FVM3D/
└── CFD_Theory_Guide_Architecture.md    This editorial plan
```

`Theory_Guide.md` ultimately contains the introduction, audience and prerequisites, reading paths, notation link, live contents and access to cases, appendices and references. Keep planned topics in this architecture until there is material to read. Use the dimension indexes for detailed sequencing; do not maintain a second copy of every local contents list.

**Appendices are optional references.** Suitable topics include vector identities, coordinate formulas, extended Taylor expansions, unit conversions and floating-point representation. Introduce a necessary concept in the lesson itself. For example, explain the consequence of rounding in the mesh chapter and send readers to an appendix for the representation details.

| Project document | Authority and boundary |
|---|---|
| `CFD_Theory_Guide_Architecture.md` | Reading order, chapter ownership and migration. It does not approve software changes. |
| `CFD_Documentation_Rules.md` | Governs C++ component guides under `FVM1D/`, `FVM2D/` and `FVM3D/`, even when linked as chapters. It does not impose three layers on general chapters, indexes or case studies. |
| `CFD_Symbol_Registry.md` | Sole notation authority. Link to it instead of copying a symbol table. Refer missing or pending choices for owner review; do not silently adopt legacy spellings. |
| `CFD_Project_Architecture.md` | Dated account of software design and implementation evidence. Check current declarations and definitions before describing actual behaviour. |
| `CFD_Development_Map.md` | Software review sequence, evidence and owner decisions. It is not the book’s table of contents. |
| `CFD_Theory_Guide_Rules.md` | Possible future writing standard for scientific chapters. Decide its scope after the pilot; this plan does not assume it exists. |

A shared method such as tridiagonal elimination belongs in general numerical methods even if first used in 1D. The location and rules for any shared C++ guides outside the existing FVM directories require a separate decision.

## 7. How to migrate the current manuscript

**Preserve the existing guide until every substantive passage has a destination.** Use the original headings as well as section numbers: the current mesh subsections reuse numbers. Record each passage as retained, merged, replaced by a checked reference, deferred for review or removed with a reason.

| Current material | Destination and editorial decision |
|---|---|
| Introduction | Retain the educational purpose in the entry point. Keep changing capability statements in project records. |
| Sections 1–2: motion and divergence theorem | Part I. Introduce fields and operators first. Preserve the physical distinction between directional differentiation and divergence. |
| Sections 3–5: scalar transport and diffusion | Part II. Derive the conservation balance once, then introduce the constitutive assumption. Reuse the integral balance when entering Part III. |
| Section 6: introduction to FVM | Part III. Distinguish averages from point values and replace any unconditional stability or convergence claim with the conditions it requires. |
| Section 7: domain | Separate general geometry from dimensional modelling. Compare 1D material with the existing guide before merging. Keep mutation contracts in the component guide and general rounding background in an appendix if needed. |
| Section 8: mesh | Move common concepts to Part III. Reconcile 1D geometry and grading with their guides. Check area conventions, remove unsupported performance claims and verify API details against source. Preserve useful 2D/3D ideas without claiming implementation. |

### Working order for the author

| Step | Work | Move on when… |
|---|---|---|
| 1. Map | Inventory the current headings, equations, examples, incoming links and intended destinations. Flag notation and source conflicts. | Every substantive item has a recorded disposition or an explicit open question. |
| 2. Pilot | Read the modelling → `Domain1D` → mesh sequence once without C++ and once with it. | Both routes answer the hand-off question in Section 4, and missing prerequisites are identified. |
| 3. Build the short route | Extract only the shared foundations needed for the rod. Reuse suitable component chapters and write the missing connecting argument. | A reader can derive a small complete system without consulting code. |
| 4. Check the case | Compare the hand calculation, analytical reference and any actual run. Record inputs, revision, commands, tolerances and observations for reported runs. | The text distinguishes predicted results, measured results and checks still outstanding. |
| 5. Switch the entry point | Reconcile remaining manuscript content, preserve deferred material, repair references, then replace the monolithic guide with the introduction and live contents. | No material is lost, links and anchors resolve, and both the scientific and implementation routes can be followed. |
| 6. Expand by problem | Add the next physical problem, identify its new assumptions and reuse the common chapters. Extend beyond 1D without copying a solver stack into the book. | Each addition teaches a specific new concept and identifies its own evidence and limits. |

**Keep claims separate.** Written, scientifically reviewed, implemented, tested and owner-accepted describe different facts. Name the scope and evidence for each claim. An accepted component review does not automatically qualify a chapter for teaching, and a published derivation does not establish that a solver exists.
