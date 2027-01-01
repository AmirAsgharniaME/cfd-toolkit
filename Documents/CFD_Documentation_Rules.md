# CFD Documentation Rules

**Purpose.** These rules define how to write an English Markdown guide to a C++ component of the CFD Toolkit. A reader should be able to explain the CFD concept without seeing the code, describe it mathematically, and then follow the C++ that implements it. The guide must also support the reverse journey: from a line of code back to the mathematical rule and its physical meaning.

## 1. Scope and authority

### 1.1 Which documents follow these rules?

Apply these rules only when **both** conditions hold:

1. The document is a technical guide to a C++ component.
2. The document is in one of the following repository directories or any of their subdirectories:

```text
Documents/FVM1D/
Documents/FVM2D/
Documents/FVM3D/
```

The location of the **guide**, not the location of the C++ files, determines the directory condition. An index or planning note in one of these directories is not a component guide.

Write one guide per coherent component. A component may be a class, a struct, an enumeration, a template, a function, or a related group of functions and types. A header and its implementation normally belong to the same guide. A header-only component does not need a separate source file. Do not manufacture a class, state, or a public interface to fit a template.

These rules do **not** govern the chapters under `Documents/Theory/`, Symbol Registry, architecture, development map, source comments, or other project documents. They do not prescribe changes to the C++ API or numerical method.

### 1.2 Which source answers which question?

| Question | Authority |
|---|---|
| How is a component guide organised and explained? | This document. |
| Which mathematical notation represents a concept? | `Documents/CFD_Symbol_Registry.md`, the single project-wide authority for notation. |
| What does the current component declare and do? | Its C++ declarations, definitions, and relevant dependencies. |
| What physical or mathematical argument supports the explanation? | The relevant theory chapter derivation where available, or a suitable technical reference. |
| What has actually been observed or tested? | The corresponding build, execution, or test results, with their conditions. |

**Use the registry; do not extend it here.** Before writing formulas, consult the registry. Use the registered notation and meaning consistently across the guide, including tables, figures, and worked examples. Explain quantities in context and link to their registry entries at first use. Do not create a competing symbol list, an alternative spelling for an existing quantity, or a new meaning for an existing symbol. C++ identifiers must match the source; they are not a second notation standard.

If a needed entry is missing, ambiguous, or conflicting, describe the concept in words where possible and report the precise question for separate registry review. Do not invent a provisional convention, edit the registry as part of a guide revision, or claim that unresolved notation has been verified.

The theory chapters provide broader physical and mathematical background. A component guide must explain enough of that background to understand the component, then show what the current code actually implements. A derivation in a theory chapter is not evidence that a feature exists in C++.

### 1.3 How to apply a rule

**Must** indicates a requirement. **Should** indicates a recommendation. **When applicable** means that the requirement is triggered by a real property of the component. Omit irrelevant subsections rather than filling them with unrelated material. The three layers themselves are always required.

Read the existing guide, declarations, definitions, and relevant helpers before revising the document. Check consumers when claiming a downstream effect. If evidence is unavailable, identify the gap. Do not infer behaviour from a name, a neighbouring component, or a planned feature.

## 2. Required guide structure

Use the following outline. Replace the placeholders with the subject of the guide. The introduction, reading table, and summary support the three layers; they are not additional technical layers.

```markdown
# <Component>: <CFD subject in one line>

**C++ implementation references**

- <role and name>: <relative link to declaration> · <relative link to definition, if separate>

<What the component represents or computes, why it matters, and its defining constraint or result.>

## How to Read This Document

<Reading table with links to the three layers and a link to the implementation map.>

## 1. Physics: <physical meaning and CFD role>

## 2. Mathematics: <mathematical description of the same concept>

## 3. C++ Implementation: <how the code realises that description>

## Summary
```

List the actual source files and identify the responsibility of each. Include directly relevant supporting types and dependencies, not an inventory of every include. For a transformation, introduce the input, output, and place in the calculation. For a stateful component, introduce what a valid state represents.

The reading table must answer these questions and link to the corresponding headings:

| Layer | Question the reader can answer |
|---|---|
| 1. Physics | What does this concept mean in CFD, and why is it needed? |
| 2. Mathematics | How do definitions, assumptions, and relations express that physical meaning? |
| 3. C++ Implementation | How does the code represent, compute, check, and expose those relations? |

**Organise the first two layers by ideas, not by function names.** Several operations may implement the same concept. Explain it once, then link each operation to it in the implementation map. Every public entry point needs a contract in Layer 3, not a separate physics lesson or equation.

## 3. Layer 1 — Physics

The reader should understand this layer with the source files closed. Start with the physical situation or modelling problem, not the name of a software object.

### 3.1 What the explanation must cover

1. **Define the concept.** Explain what it represents in the physical problem, where it occurs, and what question it helps answer. Define essential CFD terms before relying on them.
2. **Explain its role in the finite-volume method.** Describe how it relates to the surrounding physical region, quantities, or processes. Distinguish the physical system from the representation chosen to study it.
3. **Explain why relevant properties matter.** Give the consequence of violating a constraint and identify its origin. A physical law, a modelling assumption, a discretisation choice, and a machine limitation are different kinds of justification.
4. **Set boundaries.** Explain what the concept does not determine and where that responsibility belongs. Compare it with an easily confused neighbouring concept when useful.
5. **Lead into the mathematics.** End by identifying what must be quantified, related, or preserved to describe the concept precisely.

For a purely numerical or supporting component, explain the physical calculation it serves and the numerical need it addresses. Do not invent an independent physical law for a storage convention, solver step, or programming utility. If the role is entirely indirect, say so and identify the connection.

### 3.2 What stays out

Do not include C++ identifiers, file names, declarations, API terminology, exception messages, or code in this layer. Keep formal definitions, equations, derivations, indexing rules, and floating-point analysis in Layer 2. Use words, a physical example, or a labelled diagram to establish intuition.

### 3.3 Illustration of depth, not a required topic

A description of a mesh should explain more than “a collection of cells.” A conservation balance can be written for a small region of fluid. Dividing the region of interest into control volumes makes it possible to account for what enters and leaves each one. A shared face is where a transfer leaving one volume enters its neighbour. The face need not be a physical wall. The subdivision is a modelling choice, not a property of the fluid.

That explanation motivates mathematical questions about coverage, interfaces, and orientation. It does not prescribe a particular cell shape, numbering scheme, data structure, or flux algorithm. Other components need their own physical explanation, not a copy of this example.

## 4. Layer 2 — Mathematics

This layer must turn the physical explanation into a precise description that can be understood independently of C++ syntax. Begin with the quantities and assumptions from Layer 1. Explain the reasoning between equations, not just the final formula.

### 4.1 Definitions and reasoning

1. **Define the mathematical object.** Choose the appropriate description: a set of admissible states, a relation, a mapping, a discrete balance, a system of equations, or a set of alternatives. State relevant dimensions, units, domains, and assumptions.
2. **Connect the steps.** Explain how each important relation follows from a physical principle, a definition, or an explicit numerical choice. Distinguish exact identities from approximations. When discretisation is involved, show what replaces the continuous quantity and what information is retained or lost.
3. **Describe operations by meaning.** Identify inputs, admissible values, outputs, and effects. Group operations with the same mathematical meaning. Separate cases when their assumptions, results, or domains differ.
4. **Explain validity.** State what must hold before and after an operation. Separate conditions required by the model from conditions actually checked by the implementation. Explain what a violation means; leave the mechanics of rejection to Layer 3.
5. **Make the result interpretable.** Explain how the result answers the physical question and what it cannot establish. For a quantitative component, work through a representative case that can be followed into Layer 3.

When validation is nontrivial, assign stable identifiers such as `V1`, `V2` to the conditions so that Layer 3 can refer to them. These are document references, not mathematical symbols. Define shared conditions once. Present actual execution order in Layer 3 rather than treating that order as a mathematical law.

| Condition ID | Mathematical requirement | Why it is needed | Consequence if violated |
|---|---|---|---|
| `<ID>` | `<condition>` | `<origin of the requirement>` | `<meaning of failure>` |

### 4.2 Depth depends on the component

Include the relevant analysis, not a fixed catalogue of topics:

| When the component involves… | Explain… |
|---|---|
| Geometry or topology | Which relationships describe location, measure, adjacency, orientation, or boundaries, and which assumptions depend on dimension. |
| A discrete conservation balance | How contributions are defined and combined, including signs, units, and the conditions for cancellation or conservation. |
| A numerical method or iterative procedure | The problem being solved, assumptions, approximation, stopping criterion, and applicable limits on existence, uniqueness, accuracy, or convergence. Distinguish a stopping test from a proof. |
| A state or a transformation | Independent and derived quantities, admissible changes, and the relation between input and result. |
| A choice of alternatives | What each alternative means and how it changes the mathematical description. Do not invent a formula for a label. |
| A predicate or comparison | The actual relation, its boundary cases, and the consequences of any tolerance or exceptional inputs. |
| Finite precision that affects behaviour | The ideal result versus the representable result, relevant rounding or range limits, and assumptions needed to reproduce the example. |

Do not prescribe a particular precision, equality rule, solver, indexing convention, or validation policy because another component uses it. A platform-dependent observation must not be stated as a universal mathematical result.

## 5. Layer 3 — C++ Implementation

This layer teaches the implementation by connecting three things: **what the calculation means, what the source does, and what the caller observes**. A reader learning C++ should be able to follow the important language features in context. A list of signatures or an unexplained source dump is not sufficient.

### 5.1 Source layout and implementation map

Identify the namespace, where declarations and definitions reside, and which helpers are internal. Explain the division of responsibility between files where it matters.

Provide the following map near the start of the layer. Give each public element and each important internal mechanism its own row. Mark internal elements clearly.

| C++ element | Physical role | Mathematical basis | Implementation responsibility |
|---|---|---|---|
| `<exact identifier or signature>` | `<link to Layer 1>` | `<link to Layer 2>` | `<what the code does and link to its explanation>` |

Use precise section links. Multiple rows may point to the same concept. If an element exists solely for a C++ concern, identify that concern and link to the operation it supports. Do not invent a physical quantity or a mathematical operation to fill a cell.

### 5.2 Representation and data flow

Explain how the mathematical description becomes C++ types, values, and operations. Show the relevant declarations. Distinguish stored, computed, borrowed, and modified data where applicable. Explain ownership, lifetime, layout, or conversion when it affects correctness or use.

For a function without persistent state, follow the data from input to result, including any changes to caller-owned objects. For a type representing alternatives, explain each alternative and where its meaning is applied. Lack of member data does not imply lack of side effects.

### 5.3 Individual public contracts

Give **each explicitly declared public callable**, including each overload, constructor, factory, and operator, its own uniquely titled, linkable contract subsection. Include public non-member operations belonging to the component. For public types, constants, and enumerators, give individually identifiable descriptions of their meanings and constraints rather than fictional function contracts.

Use the following order for callable contracts. Keep simple contracts short. Use a parameter table for multiple inputs and a phase table for a multi-stage algorithm.

| Contract item | Required content |
|---|---|
| Purpose | The operation's role and a link to the relevant concept or underlying operation. |
| Declaration | The actual declaration from the source, including relevant qualifiers, constraints, and defaults. |
| Inputs and preconditions | Parameter meanings, units or ranges where relevant, caller obligations, and what is actually checked. |
| Result and effects | Returned value, constructed or modified state, output arguments, and guarantees on success. |
| Failure behaviour | Rejected inputs, diagnostics, exceptions or other failure signals, and what may already have changed. |
| Implementation walkthrough | The definition or a clearly marked source excerpt, followed by an explanation of the important steps and their connection to Layer 2. |

Each contract must make the specific operation understandable on its own. State when an operation has no parameters or no return value if that affects interpretation. A declaration that is also the definition need only appear once. For a defaulted or deleted operation, explain the declaration's effect rather than inventing a body.

Shared invariants, algorithms, and diagnostic machinery may be explained once in a linked subsection. Each contract must still state which conditions apply, what the caller receives, and what happens on failure. A shared paragraph is not a substitute for separate contracts.

### 5.4 Teach the code in context

For each important step, explain **why the step is needed**, **how the C++ expression or language feature performs it**, and **what difference it makes to the result or caller**.

- Quote declarations and definitions verbatim. Label excerpts and omissions; never present simplified pseudocode as production C++. Explain differences between the declaration and definition where they matter.
- Explain relevant language features at the point of use. For example, when a function returns a reference, identify what it refers to, who owns it, how long it remains valid, and what the caller may change. Merely defining the word “reference” is not enough.
- Trace nontrivial algorithms in execution order. Show where each mathematical step occurs, where intermediate values are kept, and where results become visible to the caller.
- Explain important implementation choices and their consequences. Distinguish a demonstrable trade-off from an undocumented author intention. Include a decision table when comparing multiple choices.
- Explain numerical types, conversions, evaluation order, and platform dependencies where they change the result. Connect them to the analysis in Layer 2.

### 5.5 Validation, failure, and guarantees

Where checks exist, show their actual order and link each check to its condition in Layer 2 or to a C++-specific requirement. Describe shared validation once and identify its callers. Distinguish a checked condition from an unchecked precondition.

Quote exception types and fixed message text exactly. For dynamic messages, distinguish literal text from inserted values and explain relevant formatting. State how errors propagate. Describe the observable state after failure only as far as the implementation supports it. Do not assume that validation precedes mutation or that an unsuccessful call leaves everything unchanged.

Identify what the component guarantees on success, what a consumer still needs to establish, and where any recheck occurs. Separate observed implementation details from guarantees callers can rely on. Use a table when several guarantees interact.

### 5.6 Worked cases, pitfalls, and usage examples

Where the guide contains a quantitative worked case, follow the same inputs from Layer 2 through the actual calls to the result. Explain any difference between the predicted and observed values. For a non-numerical component, trace a representative choice or state change instead.

Distinguish the following kinds of C++ blocks by their purpose:

| Block | Rule |
|---|---|
| Declaration or source excerpt | Quote the source accurately, identify its location, and explain it. It need not compile in isolation. |
| Illustrative fragment | Label it as a fragment and state the assumed context. Use it to isolate a language feature, calculation, or pitfall. It need not be a standalone program. |
| Usage example | Provide a complete, independently compilable program with necessary headers, setup, qualified names, `main`, and an observable result or check. It must not depend on another example. |

Provide at least one standalone usage example for a usable public component. Related calls may share a program. Show normal use and, where applicable, a representative handled failure. For an internal component, demonstrate the supported public route when one exists. If no runnable route exists, explain the limitation; do not fabricate an API.

For a pitfall, explain the triggering condition, the consequence, and a better practice. Do not relabel an incomplete usage example as a fragment to avoid making it runnable.

Compile and run each standalone example independently with the project toolchain before marking it verified. Check the result, not only the exit status. Record any unverified example and the reason in the review report. A successful example is not a substitute for the component test suite.

### 5.7 Summary

Close the guide with a short summary: the physical idea, the mathematical relation that captures it, and the C++ mechanism that implements it. Include the most important limitation or caller obligation. Do not introduce new theory or behaviour here.

## 6. Writing and revision conventions

- Write plain English in the present tense. Assume a technically curious reader who may be learning both CFD and C++. Introduce essential ideas without turning the guide into a general textbook or language manual.
- Use one title, numbered layer headings, and uniquely numbered subsections such as `1.1`, `2.1`, and `3.1`. Keep the reading section and summary unnumbered. Use tables for comparisons and mappings; use prose for reasoning.
- Use inline math for short references and display math for equations and derivations. Use backticks for C++ identifiers. Explain the correspondence between notation and source names without changing either.
- Link section references with descriptive text or `Section N.M`. Use relative paths from the guide to source files, companion guides, and registry entries. Use the actual Markdown renderer's heading anchors. Check affected links after changing headings.
- Preserve accurate technical content, distinct examples, relevant diagnostics, and numerical qualifications when revising. Consolidate repetition only when the information remains accessible. Correct contradicted claims against the source and identify substantive corrections in the review report. Do not present obsolete behaviour as current.
- If source, comments, mathematical expectations, or previous documentation disagree, identify the discrepancy and its consequence. Do not change the model, the code, or the notation standard to make the guide appear consistent.

## 7. Review before completion

Review the guide in both directions. Start from one physical question and follow it to a result in C++. Then start from a public operation and follow the links back to its mathematical and physical basis. A reader should not need to guess the connection in either direction.

| Review area | Evidence required |
|---|---|
| Scope and structure | The guide is in scope, identifies its sources, and contains the three layers in order, a reading table, an implementation map, and a summary. |
| Physical understanding | The explanation stands without code, identifies the CFD role, and distinguishes physical requirements from modelling and numerical choices. |
| Mathematical understanding | Assumptions, definitions, reasoning, conditions, and relevant limits explain the physical idea without relying on C++ syntax. |
| Implementation coverage | The map matches the source inventory. Every public callable has its own contract. Other public elements and significant helpers are explained. |
| Behaviour and teaching | The walkthrough explains the C++ mechanisms, numerical consequences, validation order, failure effects, and supported guarantees. |
| Examples | Each block has a clear purpose. Required programs are standalone. Compilation, execution, and result checks are reported separately from inspection. |
| References and notation | Source paths, section anchors, and registry references have been checked. Unresolved registry questions are identified separately. |
| Revision quality | Accurate material is retained, corrections are accounted for, and unsupported claims are excluded. |

Report what was inspected, what was executed, what remains unresolved, and what could not be checked. Keep guide structure, implementation consistency, example execution, notation review, and owner acceptance distinct. A completed guide does not by itself establish that the registry, relevant theory chapters, tests, or component have been reviewed or accepted.
