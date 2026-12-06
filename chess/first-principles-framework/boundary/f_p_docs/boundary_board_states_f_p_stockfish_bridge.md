# The Stockfish Bridge

**Status.** Approved by the designer as a basis on 28 November 2026, to be corrected as the work gains resolution. A working record of the bridge with Stockfish: the integrated specification in which the priors and the goal are brought inside the evaluator. It takes `boundary_board_states_f_p_construction.md` as its base, changes no other file, and can be set aside or deleted without affecting them, so that the work can pivot if needed. It adds no primitive, does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11), and belongs to the protective belt. It names Stockfish because the designer directed this file to focus on it. Choosing this does not rule out other approaches or other engines. §1 holds the designer's statements, kept close to his words. §2 holds the session's readings, which are not his statements. Where the build stands is in the plan block at the end of §3. Statements 9 and 13 of §1 were revised on 30 November 2026, at the designer's direction. On 1 December 2026, at his approval, reading 2, reading 9 and one open item were reworded where they let d be read as a count of moves or as something added up through chaining. Later that day, at his approval, statements 9 and 13 were revised so that an entry holds a child reference and the distance in plies to it, and no condition.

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
9. **The goal shapes what the depth searches through.** (28 November 2026, revised 30 November and 1 December 2026) The designer states that the goal front can use the distance in plies to the child, which has replaced the condition (survey goal file, statement 56), to inform the trajectory of how Stockfish uses its depth, with the child bounding the search between two priors, and can state the depth measurements that fit the program's architecture, so that the evaluator uses that architecture to navigate the priors to resolve an irreversible segmented boundary. With the depth window fixed, what is optimized is the time to resolve board states, and pruned proof trees help show the proof tree size and fit, whether the priors are reachable within that depth, and the certification depth required (goals general file, statement 21). Where the d-depth metric and the child are integrated in this way, d is the certification depth that is checked to determine the optimal move, which the optimality of the child is based on. It is not the distance between the child and the board state (a distance that cannot be more than the depth certified, revised 1 December 2026: survey goal file, statement 57), and the trajectory of the search is not taken from it. A different integrated specification may do otherwise.
10. **The source as it stands is the base, and its gaps are to be examined for modification.** (28 November 2026) The designer states that the session's assessment of the F and P code against the Stockfish source is likely correct and is the basis of the source as it stands, to work from. He still wants to examine whether the engine itself can be modified to resolve the gaps.
11. **A prior is relied on once it is reached.** (28 November 2026) The designer states that priors are constructed on the fixed depth that is chosen, and that a prior is added only once it has been certified within the depth scope in which it can be certified, so that an added prior is consequential to providing certainty that mitigates search. Once a prior is reached, its information can inform move decisions without exhaustive search depth, storage and time spent proving it again, while the fixed depth serves the search between certified priors. The search relies on the certification of that prior to resolve the rest, since the next search space is already bound and reachable within the fixed depth.
12. **The bridge is built on Stockfish 19.** (28 November 2026) The designer states that version 19 works as the version to build the bridge on.
13. **What the engine looks up and gets back.** (28 November 2026, revised 30 November and 1 December 2026) The designer states that an entry in the priors is a certified board state with a d-depth metric that holds the d-depth, a reference to its child and the distance in plies to it (survey goal file, statements 55 and 56). Priors exist relative to the current board state, and the nearby reachable ones inform the search. Priors are to be constructed so that they are reachable within the fixed depth, so the engine searches to that depth and sees what resolves with the existing priors. Otherwise it uses its native processes while it builds up a proof tree toward any reachable priors. The d-depth that an entry holds is the certification depth checked to determine the optimal move. It is not the depth the engine searches to, and not a distance to a prior.
14. **A goal loader, inside by default.** (29 November 2026) The designer states that a goal loader is the way forward, rather than editing and rebuilding by hand, since progressing priors requires chained changes of goals, and goals are already kept in their own files to be loaded. F and P are built into the engine and goals are loaded as C++ files, with the Python F and P code as the basis for the logic. He agreed that the same goal code can be loaded during progression and built in for play. Inside the evaluator is the default, batch collection included, for efficiency, which may help the balance of speed, storage and coverage, and because information inside the evaluator that affects the priors is not visible or measurable from outside. Work outside is not excluded: it is a departure from the default made for a reason, such as independent checking. A loaded goal has access to all of the engine's internals.
15. **The costs accepted with this default.** (29 November 2026) The designer states that the default brings more work. A bug in a loaded goal can take the engine down, so more rests on goal logic being sound. Other engines need their own bridges and builds. Goal files are tied to a version of Stockfish and need porting between versions, a manageable and understood cost. Independent checking is not blocked: nothing restricts using the priors to check, and a counterexample to them can emerge as a game run against the priors within the evaluator with a new goal.
16. **The programmable front reaches wherever the engine has access.** (29 November 2026) The designer states that the engine's internals are the places where the engine can call a goal if one is specified. The bridge can give the programmable front access wherever it can have access, and that front is variable: one goal file can specify reaching all of the surfaces at which the engine can query. He states that he cannot say in advance what passes when a crash happens, since that depends on the variable front and can itself be a consideration of the goal.
17. **Games may repeat, and the front can account for it.** (29 November 2026) Games repeating is a potential point of improvement for integrated specifications, which the programmable goal front can possibly account for, especially with the batch inside the evaluator. This is why inside is the default: defaulting to outside would have excluded this approach architecturally, through premature specification.
18. **A pool of goal files under a protocol.** (29 November 2026) One goal file can serve both sides if goals can depend on whose move it is. Goals could be chained into one build: a pool of goal files used by an ordered protocol, a mapping of which goals are used when and which inputs and outputs depend on what. The program should allow this. It relates to smart compression of generative pruned proof trees for part-wise certification.
19. **The bridge ends at the goal front.** (29 November 2026) Stage 3 is removed from the bridge requirements, since the rest depends on integrated specifications. The variable goal front and the formation of the priors are outside the scope of the bridge specification. A null game with the final patch is the sanity test that takes stage 3's place.
20. **How the goal pool operates.** (29 November 2026) The designer architected it on purpose: a master goal file orchestrates the process, imports or depends on the reachable goal files it integrates, and dictates what is going on.

---

## 2. The session's readings

These are offered for correction. They decide nothing. Readings 1, 6, 7 and 8 were first read from `sf_16` and were revised on 28 November 2026 after the parts they rely on were rechecked against `sf_19` (statement 12).

1. **What the Stockfish 19 source shows.** Read from the `sf_19` source, not run.
   - No command of its protocol takes priors in the program's own form, and its table slot takes Syzygy, organized by piece combination. A bridge for the program's priors is therefore a modification of the source.
   - The search keeps two separate numbers: `depth`, a budget that is shortened on some lines and extended on others, and `ply`, the actual moves from where the search started.
   - It looks up Syzygy tables inside the search (the step named "Tablebases probe"), under conditions, and can end a line there. This is a working example of where a lookup can sit, not a statement of where the program's lookup goes.
   - It skips and shortens moves (razoring, futility and null move pruning, pruning at shallow depths, late move reductions) and extends others.
2. **Stockfish's depth is not d.** The goal would keep its own count of moves from the last prior. That count is not d either. For steering, the skipping and shortening can stay. For certainty, no opponent reply can be left unexamined, so either the goal turns this off inside the window or the exact check confirms the result afterwards.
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
   - Reachability within the fixed depth applies from one prior to the next. The certainty reached through chaining can be deeper than that depth.
10. **What a change of goal takes in Stockfish 19, 29 November 2026.** Read from the source, not built or run. It has no place for a goal and no way to load new program logic while running. Goal logic inside the engine needs a rebuild to change unless a loader is added. Goal logic outside changes without one, but acts during a search only if the engine calls it. A priors file, and values made into settings, change without a rebuild. The F and P code loads a goal while running, which is lost inside the engine without a loader. Rebuild time and a loader's speed cost are unmeasured. One option, not chosen: a play build with its goal built in, and a separate progression build that can change goals.
11. **Access and connection points, 29 November 2026.** Access is what a loaded goal can see and change once called. A connection point is a moment at which the engine calls it. Full access adds no moments, so optional points are built into the engine through the search and the game. A missing point takes one engine rebuild. The speed cost of unused points is not measured.
12. **Surfaces for connection points, the current scope, 29 November 2026.** Put by the session and held, at the designer's direction, as an integrated specification, as a protective belt. It is the current scope and is acceptable to proceed from. It is variable, and is revised as understanding progresses or something else emerges, such as a new version of the engine. It is meant to be complete in the sense that matters to the program: the bridge supports applying the variable front to the surfaces that affect progression. It was checked against the source files of `sf_19` and the F and P code, judging each file by what it is for. The source was not read line by line, built or run.

    | Surface | In the `sf_19` source | In the F and P code today |
    |---|---|---|
    | Loading goals and priors, and commands | `engine.cpp`, `uci.cpp`, `ucioption.cpp` | `load_goal`, for goals |
    | Priors held, handed on and written out | new code | passed along unread |
    | Producing a batch and deciding it is complete | new code (`benchmark.cpp` has a loop of searches) | `batch`, `done` |
    | A game: where it starts, how it ends, what it adds to the batch | new code, with the rules in `position.cpp` | `start`, `unit`; ending a game is F's own |
    | Which move is played | `search.cpp`, `thread.cpp` | `move`, the engine slot |
    | P: from a batch to priors | new code | P's goal, the structure builder |
    | Telling board states and segments apart | `position.cpp` | `fp/identify.py` |
    | Draws by rule inside a search | `position.cpp`, `search.cpp` | none |
    | The moves a search starts with | `thread.cpp` | none |
    | Arriving at and finishing a board state, in the main search and at the end of a line | `search.cpp`, and the Syzygy lookup in `syzygy/` | none |
    | Choosing, ordering and skipping moves | `movegen.cpp`, `movepick.cpp`, `search.cpp` | none |
    | How deep and how long to search | `search.cpp`, `timeman.cpp` | the limit given to the engine slot |
    | Evaluation and scores | `evaluate.cpp`, `nnue/`, `score.cpp`, `types.h` | none |
    | Search memory | `tt.cpp`, `history.h` | none |

    - Each surface is optional. Left unfilled by a goal, the engine behaves natively, as F does today with a hook that a goal does not give.
    - F and P hand on the batch and the priors without reading them, as the code does now, so the engine fixes no format for them.
    - The remaining files are supporting machinery in which no decision for a goal was identified. A loaded goal still has access to them (statement 14).
    - A goal that collects information during a search has to handle the engine searching with several threads.
13. **Repeated games, 29 November 2026.** On the designer's MacBook Air, the same start at depth 10 (a test value), one thread and cleared memory gave the same game twice. F drops repeats. The designer approved this for now, with the understanding that it can be variable under constraints for storage closer to the limit.
14. **What statement 18 builds on, 29 November 2026.** Statement 18 builds on goals general 13, EC 28 (survey goal file §5), construction 67 and `goals/chain.py`, which chains in a line. The protocol is read as goal code, so the engine fixes no order. One goal file can include several pieces (tested here with a made-up network). A master goal file needs no engine change (statement 20).
15. **F and P under statement 19, 29 November 2026.** Statements 3 and 14 describe F and P as built into the engine. Under statement 19 the patch holds no F, P or loop. They can run inside the engine as goal code, and none is written yet. The session's reading is that their base logic does not depend on integrated specifications.

---

## 3. What is open

Listed by the session. None of these is decided.

- How certainty is held inside the depth window (reading 2).
- How a draw is certified. An unresolved draw resorts to the native engine's evaluation (goals general file, statement 25).
- How move history is handled at a lookup. The move count is settled: the program follows the 50-move rule, as the search does, with no limit as a calibration choice (`boundary_board_states.md` §7, revised 29 November 2026).
- Whether the two sides of self-play share the search's memory.
- How entries on the two sides of an irreversible change are compared. Held for the process of applying the bridge.

**Build plan and where it stands, 29 November 2026.** Approved by the designer. This block is overwritten as the work moves, and not added to.

| Stage | Change | Check | State |
|---|---|---|---|
| 0 | none, the unchanged release | `bench` 2497913 | done 29 November, designer's MacBook Air: 2497913, 1869695 nodes/second, one run |
| 1 | `GoalFile` setting, goal outline, loader, empty goal | 2497913 | done 29 November: goal loaded on the MacBook Air, 2497913, 1825959 nodes/second, one run |
| 2 | calls at the search surfaces (reading 12), counting goal | 2497913, and the count shows calls | done 29 November, with `stage2_r2.patch`: MacBook Air, 2497913 without a goal (1799649 nodes/second) and with the counting goal (1793189), counts shown, one run each |
| 3 | null sanity game with `bridge_stage_final.patch` | 2497913, and a game reaches its end | done 29 November: MacBook Air, 2497913 (1824626 nodes/second, one run); from king and rook against king at depth 10 (test values), drawn by the 50-move rule after 100 half moves, the same game both times |

- Code so far: `bridge_stage_final.patch` against unchanged `sf_19`, which includes stages 1 and 2, held by the designer. A goal that cannot be loaded stops the engine, as does a goal that picks an illegal move. A goal file changed after loading is refused under the same name. The goal's points and their limits are written in `goal.h`.
- Choices: private parts of the engine are opened to goals. The progression build is made without whole-program optimization, and a play build with the goal built in comes later. Goals are switched while running by loading a new file, and old ones are not unloaded. Search memory is cleared on a switch unless the goal says otherwise. A goal built for a different engine build is refused.
- Held for later: applying the priors, certainty inside the fixed depth, certifying draws. No goal yet adds entries to the priors. No number for the fixed depth is chosen, and the code's default limits are not choices of the designer.
- Unchecked: the figure in the designer's example in goals general statement 25.
- The counting goal is a sanity check of the calls and of speed, not a goal of the program. One run each showed a negligible change in speed, which does not exclude a change within the window of acceptable deviation between runs.
- Chosen by the session, not specified by the designer: where a goal leaves out every move in a board state, the engine uses its evaluation, or a draw value in check, and does not save the result.
- The patch holds no F, P, loop or priors. A missing call point would take an engine rebuild. The call for a finished board state was added on 29 November as a correction to stage 2. It can change the result handed back (the session's choice).

---

## 4. Held elsewhere

- Construction file, item 99: the bridge, which itself fixes nothing.
- Goals general file: statement 16 (an engine's integration of priors is an integrated specification), 17 (the bridge as the preferred choice), 18 (the search between anchoring points, where whether a prior ends the search is the goal's decision), 19 (the cost of using priors), 20 (every prior as an opportunity cost), 21 (fixed depth, coverage spread across the boundary), 23 (a destination can lie in a downstream boundary), 24 (each side's priors record its forced wins, and both sides use both), 25 (draws are left unresolved unless certified as draws), 26 (using priors and progressing them have different costs and tolerances).
- Goal work file, statement 28: feeding the priors back into the evaluator through a bridge.
- Empirical record, §2 item 3: the engine slot in the code as it stood on 28 November 2026.

---

## 5. Provenance

The statements of §1 are the designer's, of 28 and 29 November 2026. The readings of §2 and the list of §3 are the session's. The file was begun at the designer's direction on the same day. Statements 9 and 13 were revised on 30 November 2026, at his direction, where they read d as steering the search or as a reach.
