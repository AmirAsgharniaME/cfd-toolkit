# CFD Documentation Rules

**Instructions for an AI writing assistant.** You are given a C++ header and/or source file from a CFD codebase. Read the code first, then write (or rewrite) its documentation as a theory guide. The document must be English, Markdown, and must follow the rules below. Never invent classes, functions, messages, or behaviour that are not in the code; if the source is incomplete, say so instead of guessing. Preserve every fact, error message, numeric value, and code snippet from any existing document — relocation is allowed, deletion is not.

---

## 1. Mandatory three-layer structure

One document per class or module, with exactly these top-level sections in this order:

```markdown
# <ClassName>: <one-line title>

> **C++ implementation References**
>   - `<ClassName> Class` — [domain1d.hpp](../include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](../src/geometry/domain/domain1d.cpp)

<one-sentence statement of what the object is, ending with its defining constraint.>

## How to Read This Document
<table: Layer | Question it answers | Section>

# 1. Physics: <the physical object>
# 2. Mathematics: <the mathematical object>
# 3. C++ Implementation: <physics and mathematics in code>
## Summary
```

The three layers answer three different questions, and **every public function must appear in all three**:

| Layer | Answers |
|---|---|
| **1. Physics** | What physical object does this class represent, and why does it have this shape? |
| **2. Mathematics** | What set, invariants, and arithmetic describe that object? |
| **3. C++** | How is that description realised in code, and why is each detail there? |

---

## 2. Rules for Section 1 — Physics

No code, no member names, no API, no equations beyond the definitional statement.

1. State the physical object in CFD terms (domain, mesh, face, control volume, boundary condition, discretisation…) **before** mentioning any code.
2. Explain *why* each structural property is forced by the physics: why the set is closed / open, why a constraint is strict, why a quantity must be finite. Give the physical consequence of violation (zero-width cells, division by zero, conditions applied outside the region).
3. Contrast the object with its neighbours in the stack (e.g. domain vs mesh) in a two-column table.
4. State explicitly what the class **deliberately does not** describe, and why that belongs elsewhere.
5. State what the class is *not* responsible for: no boundary conditions, no discretisation, no material data, no time.
6. State coordinate-agnosticism if true: the same object in `x`, `r`, `θ`; choosing the axis is the caller's job.
7. Higher-dimensional composition belongs here if it exists (cartesian product of 1-D factors).

Keep it readable without the code open. One concept per subsection, numbered `1.1`, `1.2`, …

---

## 3. Rules for Section 2 — Mathematics

Formalise Section 1. Define every symbol before it is used later; symbol names must match the physics section.

Use these symbols in prose and equations, and the corresponding identifiers at C++ public boundaries:

| Written symbol | C++ identifier | Meaning |
|---|---|---|
| $N$ | `n_cells` | Number of cells in any dimension |
| $N_f$ | `n_faces` | Number of faces |
| $r$ | `local_ratio` | Per-step cell-width ratio |
| $R$ | `total_ratio` | Largest cell width divided by smallest |
| $g$ | `grading_type` | Grading pattern |
| $S_f$ | `Sf` | Directed face area |
| $S_f^{\mathrm{owner}}$ | `Sf_Owner` | Owner-side directed face area |
| $S_f^{\mathrm{neighbour}}$ | `Sf_Neighbour` | Neighbour-side directed face area |

The ratio parameter naming rule applies to the grading module; the shared mesh constructor retains `grading_ratio`. In grading function bodies, bind ratio parameters by reference to `r` or `R`; use those symbols for the ratios and their derived quantities. Internal helper parameters use the short symbols. Keep $p$, $e_p$, $p_0$, $S$, $\Delta x_p$, and $L$ for the cell index, exponent, anchor index, exponent span, width, and domain length. The exponent span $S$ is distinct from the face surface vector $S_f$.

1. **Set and definitions.** Give the object as a set with its boundary and interior, in display math:
   `Ω = { x ∈ ℝ : x₀ ≤ x ≤ x₁ }`, `∂Ω`, `int Ω`, `|Ω|`.
2. **Invariants, numbered.** List validation conditions as `V1, V2, V3, …` in the same order the code checks them, as a table: condition | mathematical content | physical meaning of failure. Flag any condition that exists only because of finite precision (it cannot be folded into the others).
3. **Stored vs derived.** Say which quantities are state and which are functions of state, and justify minimality (why not store the redundant one). Distinguish a *requested* value from the *represented* value where rounding occurs.
4. **Operations as maps.** Construction and mutation are written as maps, e.g.
   `(x₀, L) ↦ [x₀, fl(x₀ + L)]`.
   Use `fl(·)` for a rounded floating-point operation. Where an operation can fail, say it is a **partial map**, defined only where the result satisfies V1–V3, and that failure leaves the state unchanged (strong exception guarantee).
5. **Floating-point facts, only where they bite.** Cite the exact spacing
   `gap(x) = 2^(⌊log₂|x|⌋ − 52)`, half-gap rounding, ties-to-even, `ε = 2⁻⁵²`, `digits10 = 15`, `max_digits10 = 17`, and overflow of a difference of two finite numbers. Give worked numeric examples with the actual result (`1e16 + 3 → 1e16 + 4`, `L_rep = 4.0`). Do not add a floating-point tutorial where it is irrelevant.
6. **Membership.** Define the predicate as the indicator of the set, and state that no tolerance is used, with the reason (a tolerance changes the set; it is not transitive; it belongs to the mesh/solver layer).
7. **Special values** (`NaN`, `±∞`) follow from IEEE-754 comparison rules; state the outcome, not special-case code.
8. **Equality.** State the exact set-equality criterion (componentwise endpoints) and why tolerance-based equality is not an equality.
9. **Coordinate systems / higher dimensions** if applicable.

---

## 4. Rules for Section 3 — C++ Implementation

### 4.1 Front matter and the map

1. Start with a table: header path | implementation path | namespace. State which part lives in the header and which in the `.cpp`, and why.
2. **Include the map table** — the heart of the document. One row per public member and per key private element:

   | C++ element | Physics (§1) | Mathematics (§2) | Implementation role |
   |---|---|---|---|

   The Physics and Mathematics cells are `§` references to the paragraph that justifies the element. This table is what lets a reader who meets a function in the code find its reason.

### 4.2 Code presentation

1. Show the declaration and the definition **verbatim from the source** (simplified to the relevant lines only when needed, and then say so).
2. After each snippet, explain the code in terms of the §2 invariant or §1 fact it implements. Every validation branch names its invariant (`V1`, `V2`, …).
3. Explain design qualifiers item by item (`[[nodiscard]]`, `constexpr`, `const`, `noexcept`, `explicit`, `friend`) as a table: qualifier | meaning here. Note real limitations (e.g. "the query is `constexpr`, but the constructors are not, so no object can be built in a constant expression today").
4. Explain diagnostics: `std::locale::classic()` and `std::setprecision(max_digits10)` for error text, with the reason (locale-independent decimal point; distinct doubles print distinctly). Quote the exact exception type and message strings from the source.
5. Show why a helper is in an anonymous namespace / internal linkage.
6. **Mutation pattern:** validate first, commit second. Show a failing call and state that the object is unchanged, with the §2.7 reference.
7. **Design decisions table:**

   | Decision | Alternative not taken | Why (see also) |
   |---|---|---|

   One row per real decision (state layout, factory vs overload, validation placement, derived vs cached, exception guarantee, exact equality, type choice).
8. **Relationships to other components**: who constructs/consumes this class, and what the class explicitly does not do.
9. **Pitfalls and best practices**: for each, a short failing snippet with a comment showing the actual result, then a *Best practice* line and a `§` reference. Cover rounding, exact comparison, snapshot semantics, and anything else that would mislead a user.
10. **Usage examples**: complete, compilable, showing headers, construction, queries, updates, an error-handling block, and use with higher-dimensional objects if any.
11. End with a short **Summary**: one line per layer plus 3–5 key takeaways.

### 4.3 Cross-referencing

- Reference the three layers on every nontrivial statement: `(§2.5)`, `(§1.4)`.
- Number equations only when they are referenced; reference numbered invariants by ID.
- A symbol defined in §2 keeps the same typography in §3 (`x₀`, `L`, `fl(·)`); code identifiers are in backticks and never reused for the mathematics.

---

## 5. Style

- Plain declarative present tense. Third person: "the class", "the code". No first person, no hype, no filler ("obviously", "simply", "powerful").
- Assume the reader knows CFD and C++ but not this code. Never explain Navier–Stokes or what a mesh is; do explain the link between the physics and this code.
- Tables for any enumeration of three or more items. Display math `$$…$$`, inline math `$…$`.
- Markdown numbered headings `# 1.`, `## 2.5.`, etc. Consistent heading numbering throughout.
- Be explicit about what is *not* stored, *not* validated, *not* allowed, and why.
- Every claim must be traceable to the source files or to IEEE-754 / standard floating-point facts.

---

## 6. Checklist before returning the document

- [ ] Three top-level sections in order: Physics, Mathematics, C++.
- [ ] Every public function appears in the C++ map table and in §2.
- [ ] Every validation branch in the code carries its invariant ID.
- [ ] Every "why" question about the code is answered with a `§` reference.
- [ ] Exact error strings and code snippets match the source verbatim.
- [ ] No API, message, or behaviour invented.
- [ ] Floating-point claims are numerically correct; examples state the true result.
- [ ] Design-decisions table, pitfalls-with-best-practices, and usage examples present.
