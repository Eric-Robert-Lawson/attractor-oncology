# F Goal: The Survey

**Status.** A working record, 27 to 29 November 2026, of the designer's statements on the survey of irreversible segmented boundaries, as a goal of F. It takes `boundary_board_states_f_p_construction.md` as its base and does not change it. It adds no primitive, does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11), and belongs to the protective belt. It is stated in general terms, apart from words the designer used in his own statements. All statements are the designer's, kept close to his words and offered for his correction. No readings are held. The list in §3 is the session's. Nothing has been run.

---

## 1. The designer's statements

1. **Survey the engine before considering any prior.** (27 November 2026) The designer states that the irreversible segmented boundaries are first surveyed relative to the evaluator, to find which are already resolved by its native choices, given an acceptable time t per board state. Those regions can then be certified as resolved. A d-depth limit can bound this to what is cared to be carried forward, which is an integrated specification that can be progressively calibrated.
2. **The survey runs back to front.** (27 November 2026) The designer states that resolution depends on what is downstream, and that the engine is progressively less calculable further upstream, so progression between boundaries follows the same gradient of difficulty. He states that this can be proven, and leaves the proof as an integrated specification.
3. **Syzygy can measure the engine where it reaches.** (27 November 2026) The designer states that it can be determined with certainty, relative to Syzygy, whether the engine's moves are optimal, and that equally optimal routes can exist. Syzygy can also handle the proof tree operation until storage becomes a problem, where storage management strategies are then needed. This measures the engine, and the program generalizes beyond the scope of Syzygy, where the pruned proof tree understanding integrates.
4. **Solved up to certainty within x.** (27 November 2026) The designer states that a move departing from Syzygy's certainty is provably sub-optimal, but is acceptable if the certainty it misses cannot be reached within the d-depth limit x, so a deviation at x+1 is acceptable. Where deviation occurs, it is still good to understand at what depth, and relative to what depth of chained dependencies downstream.
5. **The survey is an operation of F.** (27 November 2026) The designer states that surveying an irreversible segmented boundary can be composed as an operation of what F does, programmed as a goal. One possible approach is to put the Syzygy solution of the boundary within the priors and have the engines self-play, relative to whatever goal one wants, checking their moves against optimality to determine the native optimality of the boundary.
6. **What the survey outputs is variable.** (27 November 2026) The designer states that the batch of information can be whatever the integrated specification chooses, so it is not a restriction. What matters is how the process feeds into others, what is kept and what is left to rederive.
7. **A Syzygy table is not an irreversible segmented boundary.** (27 November 2026) The designer states that boundaries are defined by irreversible moves and reachability between segment units, while Syzygy defines its solution by piece combinations, which does not match the architecture 1:1. A pawn's position itself defines the boundary, so kpvk consists of a large set of boundaries, and a pawn move navigates to a new one. After promotion that irreversible nature is gone, and play stays in the same boundary, as in krvk, knvk, kbvk or kqvk.
8. **The priors front waits on the survey.** (27 November 2026) The designer states that the survey, as an operation of F, is an earlier dependency of resolving how P outputs priors with the engine as evaluator, since that integration depends on the downstream native resolution relative to ground truth and the acceptable boundary within which that certainty is understood.
9. **Depth gained through chaining is kept and used.** (27 November 2026) The designer states that the limitation stays the same while certainty at a greater depth can be derived with the limitation still below it, with a fresh window of proof size at each prior arrived at with directionality. This emergent efficiency of the architecture is how certainty is reached with bounded storage, and it is not to be removed. In the survey, the d-depth limit x does not cap the depth of certainty that chaining reaches.
10. **The survey as parameters of F.** (28 November 2026) The designer states that the Syzygy priors informing the boundary under evaluation go in the priors parameter, the engine under test goes in both slots with the same time threshold per board state, and the goal defines the operation, programmed with speed, coverage and storage in view. The designer states that this depends on the Syzygy integrated specification and does not exclude other approaches.
11. **A different move is not by itself sub-optimal.** (28 November 2026) The designer states that the batch output that matters is any deviation proven sub-optimal, and that a move differing from Syzygy is not the same as a move whose chain of optimal responses is longer than optimal routing. The designer states that this depends on the Syzygy integrated specification and does not exclude other approaches.
12. **A measurement is read with its configuration.** (28 November 2026) The designer states that a metric from an engine means nothing without the calibration configuration it emerged under, including the time t per board state and the engine's strength settings, since priors are constructed within that understanding. This is considered in an engine agnostic way, without specifying every compatible engine.
13. **The survey must account for priors.** (29 November 2026) The designer states that the survey is not bounded to a case with no priors: it is a program with variable goals, and no approach is specified. Uncertainty can be surveyed relative to known prior coverage, so the survey will include priors, and their future implementation is to be considered explicitly when the survey is approached. Past the scope of exhaustive coverage there may be no Syzygy to rely on, and the survey would then depend on existing priors instead. That is an integrated specification for when the point is reached. Approaching with Syzygy is sufficient for now. This is not a blocker.
14. **The survey names board states by number.** (29 November 2026) The designer states that generating a board state from its number, with a spigot function (unranking), is how the survey should approach, if viable, since it is piece agnostic and generalizable. He identifies it as a potentially major and scalable way to mitigate storage, by rederiving the board state in place of keeping it. It is considered with the specification of the child field and the d-depth field.
15. **The survey is considered by destinations.** (29 November 2026) The designer states that the survey is considered from the conditions in the d-depth metric. Where there is a pool of solutions, one is chosen. A deviation that is not otherwise resolved constructs a new point for a prior, with closure toward full coverage.

---

## 2. Statements it rests on, held elsewhere

In the goal work file (`boundary_board_states_f_p_goal_work.md`, §2): item 13 (whether the engine resolves a boundary without priors, found by comparison with pruned proof trees), item 16 (the time given to the engine) and item 18 (that time as a variable of the class of each boundary). They stay there because the priors front needs them too.

In the goals general file (`boundary_board_states_f_p_goals_general.md`): statements 23 (where a destination can lie), 27 (forced draws and boundary board states), 28 (the board state before each optimal exit) and 29 (downstream resolution is baked in and need not be in the storage window).

---

## 3. What is open

Listed by the session, to resolve with the designer.

- Which irreversible segmented boundary comes first (statements 2, 7).
- The time per board state: seconds, depth or board states searched (statements 10, 12).
- Which board states to start from (statements 1, 10).
- The limit x (statement 4).
- What the batch keeps (statements 6, 11).
- Whether the two sides share search memory, and how the 50-move rule is handled (bridge file, §3).
- For later, not a blocker: how existing priors serve as the reference where Syzygy does not reach, and whether the engine under test uses them in its own search (statement 13).
- What numbering saves over a packed board state, and what it costs to compute (not measured; statement 14).
- Where a destination lies downstream, whether d counts to the capture or to the final condition (goals general statement 23).
- Whether win and draw ever need telling apart where a goal looks ahead instead of following: a search that stops on an entry, or a check of the other side's priors (goals general statements 24 and 28). A goal that needs it adds it.
- Building looks ahead, so win and draw must be known there, in working data and not in the priors. Whether building needs only the next boundaries down is not shown.

Two technical points, put by the session and confirmed by the designer:

- In the Syzygy approach, the tables judge the moves while the engine's own search does not use them.
- Syzygy does not generally give distance to mate, only win, draw or loss and distance to the next capture or pawn move. This bears on statements 4 and 11.

On testing goals general statement 29, put by the session:

- Syzygy stores values, so choosing a move means looking up what moves lead to, across captures too. A prior holding the choice already made does not need that lookup.
- The gain depends on how large downstream is compared with the boundary itself: likely modest without pawns, potentially large with pawns, where each pawn square is its own boundary.
- It could fail through too many exits to hold, landings that cannot be judged without going deeper, or choices that take more storage than they save.
- Suggested first test, not yet chosen: KPvK, built back to front, then played with only the current boundary loaded.

Before any run, F has to be written as goal code.

---

## 4. Provenance

The statements of §1 are the designer's, of 27 November 2026, except items 10 to 12, of 28 November 2026, and items 13 to 15, of 29 November 2026. Items 1 to 7 were first recorded in the goal work file, as its items 19 to 22 and 24 to 26, and were moved here at the designer's direction. Item 8 is also in the goal work file, as its item 27. Item 9 was added the same day. Construction file statements 20, 21 and 26 hold the fixed window of proof size and its reset at chaining points.
