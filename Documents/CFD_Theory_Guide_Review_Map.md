# CFD Theory Guide Review Map

## Resume here

**Next review:** F01, “What can we learn without computing the flow?” Check whether the assumptions justify the mixed outlet temperature and whether a reader can explain why a centreline thermometer might disagree. Then review the rest of F01 and its transition to F02.

**Next writing:** F03, Physical Domains and Boundaries. Start at the water–metal interface where F02 ends.

## Chapter register

Track the current drafts, not the entire proposed contents. Add a row when work starts. A filename or an empty file does not count as a draft.

| Chapter | Draft | Scientific review | Teaching and notation review | Owner acceptance |
|---|---|---|---|---|
| [F01 · Introduction to CFD](Theory/Foundations/01_Introduction_to_CFD.md) | Written | Open | Open | Pending |
| [F02 · Continuum Hypothesis and Material Properties](Theory/Foundations/02_Continuum_Hypothesis_and_Material_Properties.md) | Written | Open | Open | Pending |

## Review one section at a time

Use the section heading to identify the scope. Record a finding or decision below, then move **Resume here** to the first unresolved question. Add a separate row only where there is something to remember.

- **Scientific review:** Check assumptions, reasoning, equations, dimensions, numerical examples and limits of applicability. Identify any property data or quantitative claims that still need a source.
- **Teaching and notation review:** Can the reader answer the opening question using only concepts introduced so far? Check terminology, the symbol registry, unnecessary repetition and the transition to the next section.
- **Owner acceptance:** Record only an explicit decision on the stated scope. A partial check does not close a chapter. If a revision changes the reasoning, reopen the affected review and preserve the earlier decision.

## Evidence and decisions

| Scope | Check or decision | What remains open |
|---|---|---|
| F01 · Outlet balance | Recalculated 0.020 × 4,200 = 84 W/K and 420 ÷ 84 = 5 K, giving 25 °C mixed outlet temperature. | Review the assumptions and distinction between mixed and local temperatures. |
| F02 · Sampling cubes and gas gaps | Recalculated the three cube volumes, approximate molecular counts, one-molecule percentage and both mean-free-path ratios from the stated inputs. | Review the physical interpretation, the use of illustrative inputs and the distinction between liquid and dilute-gas reasoning. |
| F01–F02 · Markdown | Checked single main heading, heading levels, table column counts, trailing whitespace and final newline. | Formatting checks do not establish scientific or editorial approval. |

The folder tree holds the working chapter order. The architecture explains where material belongs. This map tracks manuscript review only; software tests and component acceptance stay in the development map.
