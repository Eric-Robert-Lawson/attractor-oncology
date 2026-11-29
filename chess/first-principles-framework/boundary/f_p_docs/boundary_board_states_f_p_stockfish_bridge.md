# The Stockfish Bridge

**Status.** Approved by the designer as a basis on 28 November 2026, to be corrected as the work gains resolution. A working record of the bridge with Stockfish: the integrated specification in which the priors and the goal are brought inside the evaluator. It takes `boundary_board_states_f_p_construction.md` as its base, changes no other file, and can be set aside or deleted without affecting them, so that the work can pivot if needed. It adds no primitive, does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11), and belongs to the protective belt. It names Stockfish because the designer directed this file to focus on it. Choosing this does not rule out other approaches or other engines. §1 holds the designer's statements, kept close to his words. §2 holds the session's readings, which are not his statements. No bridge has been built, and no code has been changed for it.

---

## 1. The designer's statements

1. **A file of its own.** (28 November 2026) The designer states that the bridge has its own file, focused on Stockfish and on this integrated specification approach, so that the main objective can progress without contaminating other files, and so that it is possible to pivot if something requires it. The additions already made to the general files stay there.
2. **The main objective is the bridge.** (28 November 2026) The designer states that mapping the F and P code into the bridge is itself the task. It is not reasonable to progress with explicit goal definitions without considering what working within the evaluator would actually give. The bridge comes first, then the understanding of how the goal can be programmed within the evaluator source and how the priors can be integrated as the program specifies. A documentation basis, modularity and the architecture's disciplined approach come before checking the code with respect to Stockfish.
3. **The F and P code is the logic for what the bridge must accomplish.** (28 November 2026) The designer states that the lower level architecture of the current F and P code essentially comes to reside within the evaluator, and the programmable front of the goal within the bridge.
4. **F and P can be programmed into the engine source.** (28 November 2026) The designer states that F is self-play and can happen in the evaluator source itself, that the source can be programmed to produce the output of F for priors to be built from, and that goals can be programmed into the source to serve as P and output the new optimized priors.
5. **Goals can be distinct.** (28 November 2026) The designer states that there can be goals programmed into the evaluator, and goals by which the engine itself plays and collects and outputs the batch. What happens outside the engine's search can also be programmed within the engine, as the same goal programming.
6. **Inside the source or outside it is an integrated specification.** (28 November 2026) The designer states that a piece can be programmed into the source or done outside it, and that this is an integrated specification chosen on the opportunity costs between the two.
7. **Outside the evaluator, work is repeated and the engine's capacities are lost.** (28 November 2026) The designer states that when priors are applied after the engine's evaluation, the evaluator finishes its work and hands it to a process outside that does what could have been done natively inside, without the evaluator's capacities in consideration of the priors. He expects speed to increase when such operations are moved inside, from removing the redundant work and from other efficiencies that can emerge. This is an expectation and has not been measured.
8. **With zero priors the bridge is the native engine.** (28 November 2026) The designer states that it is an obvious architectural requirement that, with zero priors, what is bridged equals the native engine.
9. **The goal shapes what the depth searches through.** (28 November 2026) The designer states that the goal front can use the d-depth metric and the condition to inform the trajectory of how Stockfish uses its depth, and can state the depth measurements that fit the program's architecture, so that the evaluator uses that architecture to navigate the priors to resolve an irreversible segmented boundary. With the depth window fixed, what is optimized is the time to resolve board states, and pruned proof trees help show the proof tree size and fit, and the d-depth required for priors to be reachable within that depth (goals general file, statement 21).
10. **The source as it stands is the base, and its gaps are to be examined for modification.** (28 November 2026) The designer states that the session's assessment of the F and P code against the Stockfish source is likely correct and is the basis of the source as it stands, to work from. He still wants to examine whether the engine itself can be modified to resolve the gaps.
11. **A prior is relied on once it is reached.** (28 November 2026) The designer states that priors are constructed on the fixed depth that is chosen, and that a prior is added only once it has been certified within the depth scope in which it can be certified, so that an added prior is consequential to providing certainty that mitigates search. Once a prior is reached, its information can inform move decisions without exhaustive search depth, storage and time spent proving it again, while the fixed depth serves the search between certified priors. The search relies on the certification of that prior to resolve the rest, since the next search space is already bound and reachable within the fixed depth.
12. **The bridge is built on Stockfish 19.** (28 November 2026) The designer states that version 19 works as the version to build the bridge on.
13. **What the engine looks up and gets back.** (28 November 2026) The designer states that an entry in the priors is a certified board state with a d-depth metric that holds the d-depth and the condition. Priors exist relative to the current board state, and the nearby reachable ones inform the d-depth search. Priors are to be constructed so that they are reachable within the fixed depth, so the engine searches to that depth and sees what resolves with the existing priors. Otherwise it uses its native processes while it builds up a proof tree toward any reachable priors.

---

## 2. The session's readings

These are offered for correction. They decide nothing. Readings 1, 6, 7 and 8 were first read from `sf_16` and were revised on 28 November 2026 after the parts they rely on were rechecked against `sf_19` (statement 12).

1. **What the Stockfish 19 source shows.** Read from the `sf_19` source, not run.
   - No command of its protocol takes priors in the program's own form, and its table slot takes Syzygy, organized by piece combination. A bridge for the program's priors is therefore a modification of the source.
   - The search keeps two separate numbers: `depth`, a budget that is shortened on some lines and extended on others, and `ply`, the actual moves from where the search started.
   - It looks up Syzygy tables inside the search (the step named "Tablebases probe"), under conditions, and can end a line there. This is a working example of where a lookup can sit, not a statement of where the program's lookup goes.
   - It skips and shortens moves (razoring, futility and null move pruning, pruning at shallow depths, late move reductions) and extends others.
2. **Stockfish's depth is not d.** The goal would keep its own count of moves from the last prior. For steering, the skipping and shortening can stay. For certainty, no opponent reply can be left unexamined, so either the goal turns this off inside the window or the exact check confirms the result afterwards.
3. **Opportunity costs of placement.** Not measured.

| Piece | Inside the source | Outside it |
|---|---|---|
| Acting during a search | required for the bridge | the approach without a bridge |
| Self-play and the batch | less handing back and forth | easier to change |
| P | direct access if it needs searches | easier to change |

4. **Programmability.** Stockfish is compiled, so a goal written directly into the source means rebuilding it for every change. Keeping the goal front programmable may require the bridge to take in goals without that.
5. **Related work, from a quick web search.** Stockfish derivatives generate self-play data inside the engine (a `gensfen` command, and data generation tools in a dedicated branch), for training its network. Some derivatives load stored positions with a best move, depth and score (experience files). Neither is the program's priors, and neither certifies anything.
6. **Where the F and P code stands relative to the source, 28 November 2026.** Read from the code and from `sf_19`. Nothing was built or run, and this describes the source as released, which can be modified. No piece of the F and P code acts inside a search: every goal hook runs before or after one. Using priors during a search therefore has no logic in the code yet.

| F and P piece | In the source |
|---|---|
| Self-play | the engine is a self-contained object that can be given a position, set searching and report its move; the `bench` command already runs searches in a loop |
| A goal choosing or limiting a move | the root moves can be restricted, limits set for each move, or the final choice overridden |
| Collecting the batch | new code that writes it out |
| Ending a game | the search knows no legal moves, repetition and the 50-move rule, and no ending for insufficient material was found |
| Segments and board states | built from the position's own pieces; the source's hashed codes do not by themselves tell segments apart |
| The proof tree goal | could be written like the `perft` command, which walks every legal move to a depth without the search's skipping |
| P | a separate function; the stored goals for P need no search |
| Loading priors | a setting read while running, as the Syzygy path is |
| Using priors during a search | the place where Syzygy is looked up is a starting point, and is not enough by itself (reading 7) |

7. **What a lookup placed as Syzygy's is would not do by itself, 28 November 2026.** Each is a property of the source as released, to be examined for modification (statement 10).
   - The stretch at the end of each line (`qsearch`) has no table lookup. Any move that ends the main search leads into it. It tries captures, or replies when in check, and can stop on a static evaluation without trying any move. A lookup for the priors would need to come first, on entering a board state. The stretch is not a check of the irreversible segmented boundaries: it exists to keep the evaluation from being taken in the middle of an exchange.
   - The search's memory (the transposition table) is consulted before the table lookup. For a win or loss found at a lookup, it keeps the count of moves from the board state to that lookup and adjusts it on reuse, except that a count too long for the 50-move rule is discarded. A draw carries no count, and results that depend on repetition depend on the path.
   - An engine object has one such memory and its own move histories, so both sides of self-play would share them if one object played both. F treats the two sides as separate engines.
   - The memory tells board states apart by shortened codes, so the priors need their own store that matches board states exactly.
   - The 50-move rule is in at least four places: the draw check, the reuse of stored wins and losses, the memory's early return and the evaluation.
8. **What supports the work, 28 November 2026.**
   - Zero priors being the native engine (statement 8) can be tested: `bench` reports the number of board states searched, and with one thread the total should match the unmodified build.
   - A count of moves from the last prior has a natural place beside `ply`.
   - A certified prior has meaning to hand to the search: a winning line is discoverable within d (construction file, item 87). An entry that marks only the outer bound gives nothing to conclude.
   - Ordinary evaluation is kept out of the range of values used for table wins and losses. In the parts traced, the skipping can make the search miss such a result and none was found that invents one. This is not a proof.
   - The engine being a self-contained object, a second object may give each side its own memory. This was not tried, and the Syzygy tables are shared between objects.
   - The source already eases some skipping when it is deep and sees a very large advantage, a working example for easing it inside a window.
   - No way to load new code into the running program was found, so a new kind of goal means rebuilding unless the bridge adds one.
9. **Points to keep straight as the bridge is built, 28 November 2026.** Put by the session, and confirmed by the designer on the same day as true to his understanding.
   - The tablebase setting is an example, not a slot. It only reads Syzygy tables. The priors need their own setting and lookup, modeled on it, and also placed in the extra stretch at the end of each line (reading 7).
   - Reachable means forced. One path to a prior is not enough: the winning side has to reach one against every reply.
   - Using a prior differs from adding one. The search can rely on existing entries to play. A new entry still needs certification that no reply was skipped.
   - Reachability within the fixed depth applies from one prior to the next. The total d through chaining can be longer.

---

## 3. What is open

Listed by the session. None of these is decided.

- Which pieces go inside the source and which stay outside.
- How goals are taken in so that the goal front stays programmable.
- How certainty is held inside the depth window (reading 2).
- How a draw is certified. An unresolved draw resorts to the native engine's evaluation (goals general file, statement 25).
- How the d of the prior that was left is carried, so that the next one entered has a smaller d (goals general file, statement 22).
- How move history and the move count rules are handled at a lookup. The search applies the 50-move rule, while the start selection document removes it and the 75-move rule.
- Whether the two sides of self-play share the search's memory.

---

## 4. Held elsewhere

- Construction file, item 99: the bridge, which itself fixes nothing.
- Goals general file: statement 16 (an engine's integration of priors is an integrated specification), 17 (the bridge as the preferred choice), 18 (the search between anchoring points, where whether a prior ends the search is the goal's decision), 19 (the cost of using priors), 20 (every prior as an opportunity cost), 21 (fixed depth, coverage spread across the boundary), 22 (direction from a smaller d), 23 (a prior points only within its own boundary), 24 (each side's priors record its forced wins, and both sides use both), 25 (draws are left unresolved unless certified as draws).
- Goal work file, statement 28: feeding the priors back into the evaluator through a bridge.
- Empirical record, §2 item 3: the engine slot in the code as it stood on 28 November 2026.

---

## 5. Provenance

The statements of §1 are the designer's, of 28 November 2026. The readings of §2 and the list of §3 are the session's. The file was begun at the designer's direction on the same day.
