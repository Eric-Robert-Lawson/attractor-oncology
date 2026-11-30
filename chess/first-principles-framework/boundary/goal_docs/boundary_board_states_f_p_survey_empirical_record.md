# F Goal: The Survey, Empirical Record

**Status.** A developmental record of constructing the survey, begun on 30 November 2026, as a companion to `boundary_board_states_f_p_survey_goal.md`. It holds the designer's statements on constructing it, what the code fixes, what is not in the code, and what is still to be resolved. It takes `boundary_board_states_f_p_construction.md` as its base and changes no other file. It adds no primitive, does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11), and belongs to the protective belt. It is stated in general terms. The statements in §1 are the designer's, kept close to his words and offered for his correction. The readings in §4 are the session's. No code has been written from the statements of 30 November.

---

## 1. The designer's statements (30 November 2026)

1. **Nothing unspecified is settled by assumption.** Where something is not specified well enough, it is asked about. The session does not make a decision of its own to resolve it in order to deliver something, because the approach has to consider the logic of specifying, and of integrated specification, so that viable approaches are not excluded from the architectural design.
2. **An implementation choice is recorded as a choice.** Implementation choices have to be made. The documents state that each is a choice of integrated specification and can be programmed variably.
3. **The work leads to implementation.** The work builds up to knowing enough to plan code that satisfies what is specified. Code and documents are changed only when the designer approves and confirms.
4. **The conditions are numbered.** The conditions are generated and referenced in numbered form, from the output of the generated solution that provides the pool of these conditions. The work goes back to front from them, to resolve the irreversible segmented boundary and the board states to add to the priors.
5. **The list of conditions, and the two directions of its numbering.** A process generates all the mates and the conditions under which moves leave an irreversible segmented boundary, giving an exhaustive list of these conditions, output as an array or list. The index of an entry in that list is its number. For this ever to be efficient there must be a spigot function and an inverse spigot function. The full list takes a long time to produce on demand and carries storage concerns, and it does not need to be enumerated every time. Sometimes the number is in hand and the board state it stands for is derived. Sometimes the board state is in hand and its number is found. This has been put to him as a viable approach. It has not been created.
6. **What an added board state carries.** A board state added to the priors has the d-depth metric and the child. The child links a downstream board state to another board state prior. The d-depth limit denotes the certification d-depth required to certify the board state, the child, and the condition in the index. The condition is the one that results either in mate or in a change of irreversible segmented boundary. The condition informs the direction of the chaining of the priors, and the child bounds the search space between two priors.
7. **The engine evaluates between priors.** The engine evaluates between two priors. The board state prior and the child bound the search space, so what is evaluated is the gap between understood and certified priors.
8. **A mate the engine settles on is not enough.** The engine's behaviour of choosing a mate once it resolves one, with no consideration of optimality, is not kept. The search space is bounded by the priors, between two board states. This has to be integrated into the approach, since leaving the engine's behaviour in produces bad results.
9. **Where the uncertainty is.** The uncertainty lies in the generation and spigot logic; in the logic of keeping, adding or omitting board states from the priors, which concerns not only the pool in each round but the priors as a whole, balanced for speed, storage and coverage; and in the explicit logic of how the engine is handled with priors, both Syzygy and the ones being constructed. The rest he takes to be documented appropriately. The integrated specification of the numbered conditions is his to resolve, in the way he has in mind.

---

## 2. What the code fixes

As of 30 November 2026. This is the survey code of 29 November, which measures the engine alone (survey goal file, statement 18). Each line is a choice of that code and can be programmed differently.

1. **Its parts.** A master goal file loads three replaceable parts: numbering and folding, a judge, and the survey. It runs through the bridge and uses two of its points: loading, which runs the survey, and the one where the engine's chosen move is handed to the goal.
2. **The boundaries it covers.** Boundaries with one piece besides the two kings, without pawns or castling rights, where only that piece's side can win.
3. **Numbering.** A number packs the side to move and the squares of the three pieces. It numbers any board state. It is not a place in a list of conditions (statement 5).
4. **Folding.** The representative of a fold class is the smallest number among eight symmetries. A move is brought back to the board as played by its two squares only.
5. **What is surveyed, and in what order.** Every number is gone through to find the representatives. Those surveyed are the ones the stronger side can win with that side to move, and those where the defending side can both hold the draw and give it up. They are ordered by distance to mate, nearest first.
6. **The judge.** Distances to mate are built back from the mates as working data and checked against Syzygy. The engine does not see them. They are not priors and not d, although the code names the variable that holds them `priors`.
7. **Each board state.** The count starts at zero, with no move history, search memory cleared, one thread and the engine's own use of tables off. The engine is asked in the representative's orientation. Its move is taken as it gives it. t is stood in for by a number of searched positions, a test value.
8. **The batch.** One line for each deviation, under a header that records the configuration.

---

## 3. What is not in the code, and what is to be resolved

### 3.1 Not in the code

1. Priors, and any entry.
2. A lookup of priors inside the engine's search.
3. A certification check, and d.
4. The condition and the child.
5. The list of conditions, the spigot function and its inverse.
6. A search bounded between a prior and its child.
7. Reuse of priors from one board state to the next (survey goal file, statements 21 and 26).
8. A survey applied agnostically of pieces (survey goal file, statement 25).
9. A calculation of the bit size of an entry, and a count of the conditions of a boundary.

The F/P code is recorded in `boundary_board_states_f_p_empirical_record.md`. Its one stored format for a prior holds d and an opaque index and no child (§2, item 4 there). A format used by the survey would be a new choice (statement 2).

### 3.2 To be resolved

Grouped as statement 9 gives them. The points under each are listed by the session.

**A. Generation and the spigot function.**

Specified (survey goal file, statements 27 to 31):
1. The set is both kinds of exit of one irreversible segmented boundary, exhaustive and numbered.
2. There is a spigot function and its inverse over that list.
3. The generation is architected so that both functions can easily be derived from it.
4. The test of viability: what the machinery stores comes to less than what the positions it replaces would take as entries in the priors. Terminal mates can give a saving. Moves off the boundary give none. The exits are enumerated either way. The comparison is made for each boundary on its own. Where the Syzygy solution comes out ahead, using it is optimal relative to what is available, and the work moves to the next boundary or considers other integrated specification options for that one, because the pool of approaches is not proven to be exhaustive (cost model file, §1, item 10).
5. The composition is fitted to each boundary. What generalizes is the way of finding each solution.

Open:
1. The composition: how the exhaustive list is generated so that the spigot function and its inverse follow from it.
2. How the work goes back from a condition to the board states behind it.
3. The bit size of an entry, to be calculated.
4. The number of conditions of a boundary, to be counted. None has been counted.
5. Whether the engine's evaluator can aid in the generation, which the designer states he does not know (30 November 2026).

**B. Keeping, adding and omitting board states.**
1. Which board states are added, kept or omitted from the pool of a round.
2. How the priors as a whole are balanced for speed, storage and coverage.

**C. The engine with priors.**
1. How the search is bounded between a prior and its child, so that a mate the engine settles on is not taken as resolved.
2. How the d of the prior that was left is carried, so that the next one entered has a smaller d (bridge file, §3).
3. How the check shows that the child or the condition is reached against every reply, with no better resolution within d (survey goal file, statement 22; goals general file, statement 31).

**Left open on purpose, and not blocking planning.** The time t and the limit x (survey goal file, §3). How the key and the header are written is deliberately variable integrated specification (survey goal file, statement 34), and the calculation of the bit size does not wait on it. How a condition and a child are written in an entry belongs to what a prior holds and its data format, which are integrated specification (goals general file, statement 15). Whether the search ends at a prior it reaches, a Syzygy one or a constructed one, or continues from it, is the goal's decision (goals general file, statement 18).

---

## 4. Readings

The session's, offered for correction.

1. **What is numbered.** Statements 4 and 5, and survey goal file statement 27, number the conditions. Survey goal file statement 14 has the survey naming board states by number, statement 17 there writes the destination and child as full board state numbers, and the code numbers board states. This reads the later statements as governing what is numbered. How a child is then written is left open on purpose (§3.2).
2. **How far d reaches.** Since d certifies the board state, the child and the condition (statement 6), this reads d as reaching to the condition and not stopping at the child. The survey goal file's open point on a destination that lies downstream (§3) is not settled by this reading.
3. **What the third uncertainty covers.** This reads the third part of statement 9 as including both the bounding of the search between priors and the certification check.
4. **A mate in the engine's search.** Read from the source of one engine, as it stood unchanged on 30 November 2026. It scores a shorter mate higher among the lines it searches, and it goes on skipping moves after finding a mate. A mate it settles on therefore does not show that no shorter one exists. This bears on statement 8. Nothing was run for it.
5. **What the same engine's source offers for generation.** Read on 30 November 2026. It can set up a board state, list its legal moves and detect check, so it can test whether a board state is a mate or has a move off the boundary. Its table lookup turns a board state into a number over the placements of pieces, in that direction only. Nothing was found in it that turns a number back into a board state, steps backward from a board state, or lists mates. This bears on §3.2, A, open item 5. Nothing was run for it.

---

## 5. Status

| Element | Status |
|---|---|
| Survey code | Written on 29 November 2026. Measures the engine alone. Builds no priors, certifies nothing, writes no d |
| Bridge | Held in the bridge file. Not changed for the survey |
| Priors, check, condition and child | Not in the code |
| List of conditions, spigot and inverse | Requirements stated (survey goal file, statements 27 to 31). Composition open. Not created |
| Bit size of an entry | Not calculated. How key and header are written is deliberately variable, and the calculation does not wait on it |
| Survey goal file | Statements 27 to 34 added on 30 November 2026 |
| Search bounded between priors | Not planned in detail |
| Plan for the code | Not agreed. The points of §3.2 are to be resolved |

---

## 6. Provenance

The statements of §1 are the designer's, of 30 November 2026, made while the code was being read toward a plan of implementation. Statements 4 to 8 were written into the survey goal file later on 30 November, within its statements 27, 32 and 33, at the designer's approval. §3.2 A was revised, reading 1 revised and reading 5 added the same day, after his further statements (survey goal file, statements 27 to 31). §2 was read from the goal files of 29 November. §3.2 groups the session's points under the designer's three, apart from what is marked as specified, which follows his statements. §4 is the session's. Nothing was built or run in making this record. After the designer's statement on the encoding (survey goal file, statement 34), §3.2 and the status table were corrected the same day, at his approval. Later that day, at his approval, two further points of §3.2 were moved to what is left open on purpose (goals general file, statements 15 and 18). The outcome of a comparison that the Syzygy solution wins was then added to §3.2 A, at his approval (cost model file, §1, item 10).
