# CFD Documentation Rules

**Instructions for an AI writing assistant.** You are given a C++ header and/or source file from a CFD codebase. Read the code and consult the [symbol registry](CFD_Symbol_Registry.md) first, then write (or rewrite) its documentation as a theory guide. The document must be English, Markdown, and must follow the rules below. Never invent classes, functions, messages, or behaviour that are not in the code; if the source is incomplete, say so instead of guessing. Preserve every distinct fact, error message, numeric value, and code snippet from any existing document. Shared notation may be relocated and duplicate wording replaced by links only after confirming every distinct fact survives. Where a previous revision records a value that contradicts the code, keep the old value in a clearly labelled subsection and state the corrected value next to it (see §4.4.3).

The documented artifact is either a **class** (state + member functions, e.g. `Domain1D`) or a **free-function module** (a header/source pair whose public API is a set of functions and possibly an enum it consumes, e.g. `Grading1D`). Both are documented with the same three-layer structure; §1.A states the differences.

---

## 1. Mandatory three-layer structure

One document per class or module, with exactly these top-level sections in this order:

```markdown
# <Name>: <one-line title>

> **C++ implementation References**
>   - `Domain1D Class` — [domain1d.hpp](../include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](../src/geometry/domain/domain1d.cpp)
>   - `Grading Type enum class` — [grading_type.hpp](../../../include/cfd/mesh/grading_type.hpp)
>   - `Grading1D Function` — [grading1d.hpp](../../../include/cfd/mesh/mesh1d/grading1d.hpp) · [grading1d.cpp](../../../src/mesh/mesh1d/grading1d.cpp)

<defining paragraph: one or more sentences stating what the object is and ending with its defining constraint.>

## How to Read This Document
<table: Layer | Question it answers | Section>

# 1. Physics: <the physical object>
# 2. Mathematics: <the mathematical object>
# 3. C++ Implementation: <physics and mathematics in code>
## Summary
```

Rules for the front matter:

1. `<Name>` is the class name for a class document and the module/file name for a free-function document. The title names the thing documented and its subject in one line ("Face Coordinate Generation Algorithms", "One-Dimensional Computational Domain").
2. The **References block** lists one line per documented or consumed artifact: `Class`, `Function`, or `enum class`, with the header and, where present, the implementation path as relative Markdown links. A module that consumes an enum documented elsewhere lists that enum on its own line.
3. The defining paragraph ends with the **defining constraint** (finite strictly increasing faces with exact endpoints and representable centres; closed interval with `x₀ < x₁`). For a free-function module it also states, in one paragraph, what the module turns into what and which neighbouring document consumes the result, with links.
4. A module with several entry points lists them in the opening paragraph by the quantity they accept (ratio, width, anchored width) and names the one or two computational challenges the module solves.
5. `How to Read This Document` is preceded by the sentence that the layers answer different questions and that every public function appears in all three. After the table, one short paragraph points to the map in §3.2 and to companion documents (`Grading_Type.md`, `Mesh1D.md`, …). Layer links are anchors to the three section headings; heading text must therefore be unique enough to anchor reliably.

The three layers answer three different questions, and **every public function must appear in all three**:

| Layer | Answers |
|---|---|
| **1. Physics** | What physical object does this document's artifact represent, and why does it have this shape? |
| **2. Mathematics** | What set, invariants, and arithmetic describe that object? |
| **3. C++** | How is that description realised in code, and why is each detail there? |

### 1.A Two document shapes

| Aspect | Class document | Free-function module document |
|---|---|---|
| Subject | one object with state and invariants | a set of operations on an interval, no state |
| Second layer's central object | the set of valid states, V1…Vk as a class invariant | the result set (face vectors) and one partial map per entry point, with invariants grouped per entry point |
| Third layer's spine | state → construction → inspection → mutation → equality | one contract subsection per entry point, then the shared helper that they all call |
| "State" subsection | private members and why they are minimal (§3.3) | an explicit statement that the module has no state and that a failed call changes nothing |
| Guarantee statement | strong guarantee for mutations | a "guarantees after success" table per entry point |

Every rule below applies to both shapes unless it names one of them.

---

## 2. Rules for Section 1 — Physics

No code, no member names, no API, no equations beyond the definitional statement.

1. State the physical object in CFD terms (domain, mesh, face, control volume, boundary condition, discretisation, resolution distribution…) **before** mentioning any code.
2. Explain *why* each structural property is forced by the physics: why the set is closed / open, why a constraint is strict, why a quantity must be finite, why faces must be increasing. Give the physical consequence of violation (zero-width cells, division by zero, conditions applied outside the region).
3. Contrast the object with its neighbours in the stack (e.g. domain vs mesh) in a two-column table.
4. State explicitly what the class or module **deliberately does not** describe, and why it belongs elsewhere. This is a subsection of its own.
5. State what the artifact is *not* responsible for: no boundary conditions, no discretisation, no material data, no time.
6. State coordinate-agnosticism if true: the same object in `x`, `r`, `θ`; choosing the axis is the caller's job.
7. Higher-dimensional composition belongs here if it exists (cartesian product of 1-D factors).
8. For a free-function module, this section describes the *distribution* the functions produce, not a stored object: the possible placements of fine cells, why the placement and the width constraint are independent, and which property of the produced faces the physics forbids. A module with five entry points may enumerate their placements here and cross-reference the §2 subsections per entry point.

Keep it readable without the code open. One concept per subsection, numbered `1.1`, `1.2`, …

---

## 3. Rules for Section 2 — Mathematics

Formalise Section 1. Consult the [registry](CFD_Symbol_Registry.md) before writing and use its approved notation, including [counts and indices](CFD_Symbol_Registry.md#mesh-counts-and-indices), [grading ratios](CFD_Symbol_Registry.md#grading-ratios), [grading indices and exponents](CFD_Symbol_Registry.md#grading-indices-and-exponents), and [face orientation](CFD_Symbol_Registry.md#face-orientation). Symbol names must match the physics section. Introduce each shared symbol with a short contextual phrase and a direct link to its registry heading before or at first use. Define genuinely local variables and assumptions in place. Register a new shared concept before using it across documents. Verify C++ mappings against source; naming prescriptions are not evidence of an existing identifier.

Apply the same registry workflow to C++ comments. Separate logical coordinates, mesh indices and algebraic indices, and separate connectivity from geometry. State local ordering and dimensional assumptions. Follow [face geometry, gradients and physical transfer](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer) for orientation, derivatives and area factors; verify how each consuming operator uses them. Check source mappings and links before completion.

Follow the registry's [structured cell field indexing convention](CFD_Symbol_Registry.md#structured-cell-field-indexing) when documenting structured fields; keep generic face-based operators independent of storage layout.

1. **Set and definitions.** Give the object as a set with its boundary and interior, in display math:
   `Ω = { x ∈ ℝ : x₀ ≤ x ≤ x₁ }`, `∂Ω`, `int Ω`, `|Ω|`. For a free-function module, also state the result set (e.g. the vectors of $N_c+1$ doubles with exact endpoints that the functions return) here, before any operation.
2. **Operations as maps, one subsection per entry point or operation group.** Construction, mutation, and each grading entry point are written as maps, e.g.
   `(x₀, L) ↦ [x₀, fl(x₀ + L)]`, `(R, g) ↦ faces`.
   Use `fl(·)` for a rounded floating-point operation. Where an operation can fail, say it is a **partial map**, defined only where the result satisfies its invariants, and that failure leaves the state unchanged (strong exception guarantee) or returns nothing.
3. **Invariants, numbered.** List validation conditions as `V1, V2, V3, …` in the same order the code checks them, as a table: condition | mathematical content | physical meaning of failure. Flag any condition that exists only because of finite precision (it cannot be folded into the others). When the module has several entry points, give **one table per entry point** and continue the numbering across the tables (V1–V7 for the ratio entry point, V8–V17 for the local-ratio one); state in the lead-in sentence that the numbering continues. When the code checks an invariant before another, the table order must reflect it.
4. **Stored vs derived.** Say which quantities are state and which are functions of state, and justify minimality (why not store the redundant one). Distinguish a *requested* value from the *represented* value where rounding occurs. A module with no state says so.
5. **Root-finding and existence arguments.** Where the code solves for a parameter (e.g. the $r$ that realises a width), this layer must state the equation, argue the root is unique (monotonicity, limiting values), and derive the limiting value the solver approaches. Give the limiting case and what it implies for the entry point.
6. **Floating-point facts, only where they bite.** Cite the exact spacing
   `gap(x) = 2^(⌊log₂|x|⌋ − 52)`, half-gap rounding, ties-to-even, `ε = 2⁻⁵²`, `digits10 = 15`, `max_digits10 = 17`, and overflow of a difference of two finite numbers. Give worked numeric examples with the actual result (`1e16 + 3 → 1e16 + 4`, `L_rep = 4.0`). Do not add a floating-point tutorial where it is irrelevant.
7. **Membership.** Define the predicate as the indicator of the set, and state that no tolerance is used, with the reason (a tolerance changes the set; it is not transitive; it belongs to the mesh/solver layer). For a module with no membership predicate, say that no set type, membership predicate, or equality operation exists.
8. **Special values** (`NaN`, `±∞`) follow from IEEE-754 comparison rules; state the outcome, not special-case code.
9. **Equality.** State the exact set-equality criterion (componentwise endpoints) and why tolerance-based equality is not an equality. If the module defines none, say so.
10. **Coordinate systems / higher dimensions** if applicable.

---

## 4. Rules for Section 3 — C++ Implementation

### 4.1 Front matter and the map

1. Start with a table: header path | implementation path | namespace. State which part lives in the header and which in the `.cpp`, and why. For a module, state how the public entry points are split between header and `.cpp` and where the shared internal helpers live.
2. **Include the map table** — the heart of the document. One row per public member, per public function, and per key internal element:

   | C++ element | Physics (§1) | Mathematics (§2) | Implementation role |
   |---|---|---|---|

   The Physics and Mathematics cells are `§` references to the paragraph that justifies the element (anchored Markdown links, not bare numbers). This table is what lets a reader who meets a function in the code find its reason. Mark internal elements "(internal)".
3. Where the module has private state, give a short subsection with the verbatim member declaration, the correspondence to §2, and the reasons for the state layout. Where it has none, say that the functions have no state and therefore no mutation guarantee to state.

### 4.2 Code presentation

1. For each public entry point, open a **contract subsection** with, in order: a `**Purpose:**` line; the declaration verbatim; a sentence naming the qualifiers that the header adds but the definition does not repeat; a parameter table; an **Output** list; a **phase table** (`Phase | Work | Where`) when the algorithm has distinct stages; then the definition verbatim. The definition may be shown without its leading comment block when that content is already covered in §2, and the omission must be stated. When the contract is long, split it: a subsection named `<function>: declaration and contract` (declaration, parameters, output), followed by `<function>: input checks and exponents` (the checks and the derivation it applies). The pair together is the entry point's contract.
2. Show the declaration and the definition **verbatim from the source** (simplified to the relevant lines only when needed, and then say so).
3. After each snippet, explain the code in terms of the §2 invariant or §1 fact it implements. Every validation branch names its invariant (`V1`, `V2`, …).
4. Give validation its own subsection: the shared validator or the stages it advances, the anonymous-namespace helper it lives in, and a table of the checks in code order. A shared helper that several entry points call (weights, exponents, coordinates, the resulting validation) gets one subsection of its own, after the entry-point contracts, stating which entry points use it and where each does.
5. Explain design qualifiers item by item (`[[nodiscard]]`, `constexpr`, `const`, `noexcept`, `explicit`, `friend`) as a table: qualifier | meaning here. Note real limitations (e.g. "the query is `constexpr`, but the constructors are not, so no object can be built in a constant expression today"; "no `constexpr` — the functions are run-time only").
6. Explain diagnostics: `std::locale::classic()` and `std::setprecision(max_digits10)` for error text, with the reason (locale-independent decimal point; distinct doubles print distinctly). Quote the exact exception type and message strings from the source.
7. Show why a helper is in an anonymous namespace / internal linkage.
8. Give a **guarantees-after-success** table (`Guarantee | Statement`) for each entry point (or for the class's operations): exact endpoints, strict increase, finite representation, valid interior centres, and which downstream component re-checks what.
9. **Mutation pattern:** validate first, commit second. Show a failing call and state that the object is unchanged, with the §2 reference.
10. **Numeric-precision subsection:** when the implementation widens the arithmetic (e.g. `long double` intermediates), state each reason, the conversion back to the result type, and its dependence on the platform (§2 floating-point facts).
11. **Design decisions table:**

   | Decision | Alternative not taken | Why (see also) |
   |---|---|---|

   One row per real decision (state layout, factory vs overload, validation placement, derived vs cached, exception guarantee, exact equality, type choice, shared solver vs one per constraint, index-fraction vs length-fraction anchor, normalize vs raw exponents, pattern-dependent limit).
12. **Relationships to other components**: who constructs/consumes this class, which neighbouring document's construction it depends on, and what the class explicitly does not do. State where a neighbouring header comment disagrees with the implemented behaviour.
13. **Pitfalls and best practices**: for each, a short failing snippet with a comment showing the actual result, then a *Best practice* line and a `§` reference. Cover rounding, exact comparison, snapshot semantics, ratio-versus-width confusion, patterns that cannot express a requested contrast, and anything else that would mislead a user.
14. **Worked example** when the layer contains numeric results: a concrete call, its parameters, the values produced, and their explanation against §2. If a previous revision recorded incorrect values, reproduce them in a labelled sub-block ("values recorded in the previous revision") and give the correct values beside them (§4.4.3).
15. **Usage examples**: complete, compilable, showing headers, construction, queries, updates or calls, an error-handling block, and use with higher-dimensional objects if any. For a module, show the header includes, one call per entry point or per representative entry point, and the consuming mesh constructor.
16. End with a short **Summary**: one line per layer plus 3–5 key takeaways.

### 4.3 Cross-referencing

- Reference the three layers on every nontrivial statement: `(§2.5)`, `(§1.4)`.
- Number equations only when they are referenced; reference numbered invariants by ID.
- A symbol defined in §2 keeps the same typography in §3 (`x₀`, `L`, `fl(·)`); code identifiers are in backticks and never reused for the mathematics.
**Link convention (use it everywhere, without exception).**

1. Every reference to a class or module section is a clickable Markdown link whose text is `Section N.M` and whose target is the anchor of that heading:

   ```markdown
   ([Section 2.5](#25-represented-length-versus-requested-length))
   ```

   A bare `§2.5` in parentheses is acceptable only as a short back-reference inside a sentence that already linked the section, or in a table cell where a link would be noise.
2. The anchor is derived mechanically from the heading text: lower-case it, delete backticks, punctuation and any character that is not a letter, digit, `-` or `_`, then replace each space with `-`. A heading `## 3.8 `Make_Faces_With_Min_Width_At`: declaration and contract` therefore anchors as `#38-make_faces_with_min_width_at-declaration-and-contract`. Number and title are one heading, so the anchor starts with the digits and no separator.
3. This makes heading text part of the contract: headings must be unique within the document, class and module headings must carry their number, and headings must not be renamed after the document is written without updating every link that targets them. Never target a heading by a hand-written slug that differs from its text.
4. Before returning the document, resolve every link: each `](#…)` target must match an existing heading under the rule above, and each `§` reference must name a section that exists. A link that does not resolve is a defect, not a formatting detail.
5. Links to companion documents use relative paths from the document's location, in both the References block and the prose, e.g. [Grading_Type.md](FVM1D/Mesh1D/Grading_Type.md) or [Section 3.14 of Grading1D](FVM1D/Mesh1D/Grading1D.md#314-relationships-to-other-components). A reference to another document is never written as a bare `§` number, because that number belongs to this document.
6. Link shared notation to the exact unnumbered concept heading in the [registry](CFD_Symbol_Registry.md), using a relative path and a descriptive label. Registry entries link back to relevant guide sections and verified source files. The registry is a reference document, not a three-layer module; its stable concept headings are unnumbered. The numbered-heading and `Section N.M` conventions remain in force for class and module documents.

### 4.4 Handling an existing document

1. Read the previous version before writing. Preserve every distinct fact, error message, numeric value, and snippet. Shared notation may be moved to the registry and duplicate wording replaced by links only after confirming that every distinct fact survives; this does not permit deleting technical content.
2. Check the previous version against the code. Where a statement is accurate but incomplete, extend it in place.
3. Where a previous claim contradicts the code, do not silently replace it: keep the old value, label the block as recorded in the previous revision, state that it is incorrect, and give the correct value. Explain what the code actually does.
4. Where the previous version asserts a guarantee, state which component enforces it and where re-checking occurs.
5. Do not import structure or wording from another document's subject; adopt its structural elements only (contract subsections, phase tables, guarantees tables, worked examples).
6. Sentence-level edits are allowed; facts are not. If the source is incomplete, say so instead of guessing.

---

## 5. Style

- Plain declarative present tense. Third person: "the class", "the code", "the module". No first person, no hype, no filler ("obviously", "simply", "powerful").
- Assume the reader knows CFD and C++ but not this code. Never explain Navier–Stokes or what a mesh is; do explain the link between the physics and this code.
- Tables for any enumeration of three or more items. Display math `$$…$$`, inline math `$…$`.
- Place formulas on separate lines or in dedicated sections using display math, rather than embedding them in paragraphs. Short symbol references may remain inline when they aid readability.
- Markdown numbered headings `# 1.`, `## 2.5.`, etc. Consistent heading numbering throughout.
- Be explicit about what is *not* stored, *not* validated, *not* allowed, and why.
- Every claim must be traceable to the source files or to IEEE-754 / standard floating-point facts.

---

## 6. Checklist before returning the document

- [ ] Three top-level sections in order: Physics, Mathematics, C++.
- [ ] References block lists every documented/consumed artifact with header and source links; defining paragraph ends with the constraint.
- [ ] `How to Read This Document` table present, with the layers sentence before and the map pointer after it.
- [ ] Every public function appears in the C++ map table and in §2, and has its contract subsection in §3.
- [ ] Every validation branch in the code carries its invariant ID; invariants are ordered as the code checks them and numbered continuously per entry point.
- [ ] Every `Section N.M` link resolves to a heading whose slug follows the derivation rule in §4.3; no `§` reference points to a section that does not exist.
- [ ] Every "why" question about the code is answered with a `§` reference.
- [ ] Exact error strings and code snippets match the source verbatim; declared omissions are stated.
- [ ] No API, message, or behaviour invented.
- [ ] Floating-point claims are numerically correct; examples state the true result.
- [ ] Formulas appear on separate lines or in dedicated sections for readability.
- [ ] Guarantees-after-success table, design-decisions table, pitfalls-with-best-practices, and usage examples present.
- [ ] If the module has no state, that is stated; if a previous revision differs from the code, the old value is labelled and the correction given.
- [ ] Approved notation is used; each C++ mapping is verified against source and uncertain evidence is labelled.
- [ ] Shared symbols have contextual first-use links to their registry headings; local definitions, assumptions and arguments remain readable in place.
- [ ] Relative links and heading fragments work in both directions between the guide and registry.
