# Cost Model for the d-depth Conversion

**Status.** A record of the cost model as the designer stated it on 17, 29 and 30 November 2026, with this file's reading of its structure. It is stated in general terms: no piece, material, position or figure from any run is part of it. It adds no primitive to the primitive catalog (`boundary_board_state_primitive_catalog.md`, whose admission rule is §1) and does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11). The methods, goals and procedures recorded in it belong to the protective belt, and none of them is a primitive. Statements marked **the designer's** are the designer's. Statements marked **this file's reading** are readings of the designer's words, offered for correction. No measurement is recorded in this file.

Companion documents: `boundary_board_states_calibration.md` (the stored band, the patterns over d, the gap, what absence means; its §3 lists the cost model as open), `boundary_board_states_batch_composition.md` (the legend and header, §1.14 and §1.15), `boundary_board_states_syzygy_mining.md` (the certified base that the comparison is made against).

---

## 1. The designer's statements (17, 29 and 30 November 2026)

1. **Part of the cost model is emergent.** The savings of d-depth calibration relative to a calibration with no d-depth limit, which is exhaustive coverage, are emergent case by case. The saving is an emergent value relative to the pruning of the resolution that is unreachable under the calibration.
2. **Part of it can be derived with certainty.** The cost of converting the approach from exhaustive coverage to the primitive compositional d-depth schematic metric approach can be derived, in bits, including the cost of storing a position as the Syzygy solution indexes it.
3. **The conversion gives an allowance.** That derivation identifies the optimizations and calculations that give the structurally inherent allowance from which the opportunity cost of the approach can be calculated, the opportunity cost being what the approach allows to be covered in certainty.
4. **A starting basis.** This is the starting basis of the cost model. The d-depth pruning is the main calibration parameter and allows the most savings. The base calculation of the conversion at a structural level gives the overhead storage that is inherent in the conversion, and the savings that the d-depth pruning must supply for the approach to be viable at all.
5. **A fair comparison.** The program's own schematic is to be optimized for storage as far as it can be, so that the comparison is a proper one. The storage of the Syzygy solution is optimized as far as it can be, and the program is a fresh Lakatosian program.
6. **Three fronts of savings.** There is savings potential on multiple fronts: the d-depth exclusion, through the measurement of the distance to the condition, the move chain enumerated and the d-depth limit; the d-depth pruning itself; and the cost of the conversion itself, as it scales with the gap method that resolves narrow, scoped gaps optimally.
7. **The threshold.** Solving for when the opportunity cost presents an opportunity, as far as it can be solved, gives the threshold. How to calculate that explicitly is the work of this model.
8. **The pruning is from both ends, against exhaustive certification.** The d-depth approach sidesteps the exhaustive certification that the Syzygy solution rests on, by certifying partially within what a human can reach. It prunes the calculations that are trivial to reach and the results whose resolution lies above the d-depth limit, and the storage that this frees mitigates the storage limitation. The designer states that the Syzygy solution does not do this.
9. **The saving is expected at scale.** (29 November 2026) The designer states that the approach does not have to use less storage than the
   Syzygy solution in a small segment. Where exhaustive coverage is cheapest, the priors can take the form of the Syzygy solution and be
   built upon. A small segment shows the principle, how the cost model differs between speed, coverage and storage, and how to find where
   it pays off. He believes it pays off as complexity increases, that where this happens may be emergent and has to be discovered, and that
   this decides whether the purpose of the work holds. He also states that other considerations can tip the balance as the work continues,
   such as downstream dependencies not needing to fit in the storage window (`boundary_board_states_f_p_goals_general.md`, statement 29),
   and other savings that emerge.
10. **Each boundary is compared on its own, and the Syzygy solution may win.** (30 November 2026) The designer states that the cost model calculation may show, for a given irreversible segmented boundary, that the Syzygy solution wins over the variable options that the program provides. Using the Syzygy solution is then still optimal relative to what is available. The work moves on to the next irreversible segmented boundary, or considers other integrated specification options that may give an optimal outcome, because the pool of integrated specification approaches to the composition is not proven to be exhaustive. The designer states that this is a generalizable and agnostic principle of the procedure of the approach, and the foundational innovative pivot that the program provides, rooted also in the approach to engine integration in general. It is a principle of the whole program and is held here because the cost model is foundational, is in play whatever integrated specification is chosen, and is upstream of the F and P construction.

---

## 2. This file's readings, offered for correction

1. **The terms of a kept row.** For a segment, with a table of reference size T, the program's store holds R rows. Reading §1, items 2 and 4, three terms make up the cost of the schematic:
   - **The key**, which identifies the position that a row is for. In a dense table in canonical order the key is implicit. In a store that omits rows (calibration §1, items 21 to 23) it is not, and what it costs depends on the encoding.
   - **The header** of a row: d, the index into the legend and the symmetry condition (batch composition §1.15, item 7, and the header of the designer's statement of 16 November 2026).
   - **The legend**, once per segment, counted for the entries that the kept rows use.
2. **The base calculation.** With c bits for the key and header of a kept row and L bits for the legend, the schematic is at or below the reference when R·c + L is at most T. The pruning that d-depth must supply for viability is then the fraction of the rows of the exhaustive store that does not have to be kept. This is §1, item 4, written as a condition.
3. **The allowance.** When T − (R·c + L) is positive, it is storage that the conversion releases against the reference. Reading §1, item 3, the opportunity cost is what that storage can be spent on: a higher cap K, more segments, or recorded results that study reaches. This reading is offered for correction.
4. **Which terms are derivable and which are emergent.** Reading §1, items 1 and 2: c and L follow from the schematic and the encoding, and are derivable. T is the size of the reference. R follows from the distribution of d in a segment and from the set of kept values of d (calibration §2, item 9), and it is emergent for each segment. The search cost of a gap (calibration §2, item 10) is a separate term and is not part of the storage terms.
5. **The three fronts and the terms.** Reading §1, item 6: the d-depth exclusion reduces the work of reaching a result, the pruning reduces R, and the gap method trades c·R against the search that re-derives the dropped rows. Whether each front acts on one term or on several is not stated here.
6. **What a fair comparison needs.** Reading §1, item 5: the reference must be counted on the same basis as the schematic. That means stating what T includes (both sides to move, the results that the schematic also holds, and the lower segments that exits depend on), and using on the program's side the best encoding of the key and the header that is available at the time of the comparison.
7. **The two stores deliver different statements.** This reading holds within the integrated specification that this file discusses, a schematic with a stated d and a cap, set against the reference. The reference gives an exact value for every position within its limits. The schematic gives a result certified within the stated d, a draw that is conditional within that scope, and no statement beyond the cap (calibration §2, items 2 and 11). The allowance of item 3 is therefore not a saving of the same thing. It is storage released by a deliberate change in what is certified: the exact value beyond the cap is not stated (§1, item 8), and the rows at the bottom of the band are re-derived by search. For the use of study (`boundary_board_states_d_depth_applications.md` §1, item 8) the values beyond the cap are not wanted. Within this specification, a use that requires the exact value of every position is a use of the reference. This is not a limit of the program, which can emerge the results of Syzygy by choosing integrated specifications to match (`boundary_board_states_f_p_construction.md`, item 98; `boundary_board_states_f_p_goals_general.md`, statement 15). Revised on 27 November 2026.
8. **How scaling can be tested.** Offered for correction (29 November 2026). Storage is saved where the share of board states held, times
   the bits for each, is below the reference's bits per board state, on the same coverage (items 2 and 6). Whether the share falls as
   segments grow is not known. It can be followed across segments of rising complexity where the reference exists. A share that falls below
   break-even is evidence, one that does not counts against the approach as specified, and neither proves what happens further on. The
   coverage compared and the search time are stated with it. This measures total size. What has to be in the storage window at once is a
   separate measure, stated alongside it (goals general statement 29). Not run.

---

## 3. What is open

**Deliberately variable (30 November 2026).** The designer states that how the key and the header are written is not unresolved work. It is integrated specification left deliberately open, so as not to exclude approaches that resolve the requirement. The calculation does not wait on it. The first two points below, on the encoding of the key and of the header, are read in that light (`boundary_board_states_f_p_survey_goal.md`, statement 34).

- **The encoding of the key** for a store that omits rows, and how far it can be reduced. Not specified.
- **The encoding of the header**, including whether d, the index and the symmetry condition can be coded on one another. Not specified.
- **The basis of T:** what the reference includes, and how the two are compared like for like (§2, item 6).
- **The exchange between storage and search time.** Its units, and how the threshold of §1, item 7 is stated across the two. Not specified.
- **R for a segment.** Emergent for each segment (§1, item 1). How it is found for a segment that has not been run is not specified.
- **The search cost of a gap** (calibration §2, item 10). Not measured.

## 4. Status

| Element | Status |
|---|---|
| The statements of §1 | Stated by the designer. Item 10 added on 30 November 2026 |
| Items 1 to 8 of §2 | This file's readings, offered for correction. Item 7 revised on 27 November 2026, item 8 added on 29 November 2026 |
| The base calculation as a number for any segment | Not in this file. Open |
| The encoding of the key and the header | Deliberately variable (§3, 30 November 2026). The calculation does not wait on it |

## 5. Provenance

The statements of §1 are the designer's, from the session of 17 November 2026, except item 9, of 29 November 2026, and item 10, of 30 November 2026, added at the designer's direction. The note of 30 November 2026 at the head of §3 was added the same day, at his approval. §2 is this file's reading, and its item 7 was revised on 27 November 2026, at the designer's direction, to state the specification it holds within. This file adds no result of any run, and records no figure from one.
