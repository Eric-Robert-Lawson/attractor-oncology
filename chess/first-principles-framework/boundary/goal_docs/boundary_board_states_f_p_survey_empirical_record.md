# F Goal: The Survey, Empirical Record

**Status.** A developmental record of constructing the survey, begun on 30 November 2026, as a companion to `boundary_board_states_f_p_survey_goal.md`. It holds the general protocol beside the demonstration's boundary, the designer's statements on constructing it, what the code fixes, what is not in the code, and what is still to be resolved. It takes `boundary_board_states_f_p_construction.md` as its base and changes no other file. It adds no primitive, does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11), and belongs to the protective belt. It is stated in general terms. The statements in §1 are the designer's, kept close to his words and offered for his correction. The readings in §4 are the session's. No program code has been written from the statements of 30 November. A scratch demonstration has been run on the demonstration's boundary, and §0 holds what it showed.

---

## 0. The general protocol beside the demonstration's boundary

The session's compilation of the designer's statements, in a shape he confirmed on 30 November 2026, offered for correction (§1, statement 13). The general case is the method, run on any irreversible segmented boundary. The demonstration's boundary is KRvK, where several steps reduce. Numbers in brackets are statements of the survey goal file unless another file is named.

| Step | Any boundary | KRvK |
|---|---|---|
| 1. The boundary | What irreversible moves have fixed, such as the material, where the pawns stand and the castling rights. It is the first integrated specification and informs the pool of conditions (7, 27, 36; construction file, items 83 and 86) | One piece besides the two kings, no pawns, no castling rights |
| 2. Conditions | Two kinds, numbered: terminal mates and stalemates, and every irreversible move out of the boundary. A capture, a pawn move and the loss of a right are exits of the same kind, and a pawn move needs no mechanism of its own (7, 27, 36; construction file, item 86) | 216 mates and 68 stalemates, counted over every orientation. The one way out is a capture the rules already decide as a draw, so it is redundant and not generated (§1, statement 11) |
| 3. Generation and the spigot function | Composed together, with the nets built in, fitted to the boundary, and folded by the symmetry the boundary allows. The structure of the generation is the addressing. It can be held off the window and fetched part-wise (28, 31, 35, 40 to 42, 45, 47; construction file, items 83, 86 and 95) | One composition of nets, folded by eight symmetries, all held in the window and said to be (§1, statement 10) |
| 4. Back to front | The work goes back from the conditions, not from a list of board states, and every board state is covered by the end. What lies past an exit is already resolved downstream (2, 17, 27, 44; goals general file, statements 7 and 29) | From the mates. Nothing downstream |
| 5. Priors | d, the child and the distance in plies to it (survey goal file, statements 55 and 56), for either side. The engine evaluates between priors. The child marks the line of optimal play and gives progression. Priors are added to full coverage first, and the orientation of all of them is then optimized (32, 33, 48, 49; goals general file, statements 19, 20, 24 and 27; §1, statements 17 and 18; cost model file, §1, statements 18 and 19) | The same, with the choice of §1, statement 14. The side with only the king cannot win, so its priors are forced draws with a destination not reached natively |
| 6. Use | What play needs is fetched, and downstream priors need not be in the window. This is a different front from progression (38, 46; goals general file, statement 29) | The same, with nothing downstream to fetch |

**Certification, within step 5** (§1, statement 15). The session's compilation, offered for correction, under the integrated specification of that statement.

| | Any boundary | KRvK |
|---|---|---|
| Where a line of a proof tree ends | A terminal condition, an exit to a board state already certified downstream or one the rules decide, a prior or a recorded certification, or the limit, where it is uncertain | Mate, stalemate, the capture the rules decide, a certified board state, or the limit |
| What is composed | Trees from board states at various depths, overlaid and chained, including across exits | The same, with nothing downstream |

**Scope** (survey goal file, statement 53). The survey is the loop and the orientation calculations for priors and board state understanding, and it generates initial priors for later goals. Part-wise certification, with its chaining of partial certifications, is outside it and stays recorded. The chaining of board state priors is part of it (survey goal file, statement 54). The survey's operation ends at the fixed point of its own loop under its calibration. Later goals can load its priors and progress them with other aims, and a survey can itself be given a prior to start from, to see whether improvements can be made from the state of another prior (survey goal file, statements 58 and 59). Play through the finished priors is navigation between certified priors and makes no choice by an engine, and cost is a measurement between speed, storage and coverage (survey goal file, statements 60 and 61).

**What has been shown so far.** From a scratch demonstration on KRvK, `krvk_child_priors_demo.py`. It is not program code, it uses no engine, and what it shows holds under its own choices.

- Steps 2 and 3: the mates and stalemates were generated and counted, the spigot function and its inverse agreed for every number, and part-wise fetching under a byte limit was simulated with a stand-in for storage outside the window. The size of the generator against what it replaces was not measured.
- Step 4: shown in part. Layers were built outward from the generated mates, but over a list of every board state made at the start. Going back from a condition to the board states behind it was not shown.
- Step 5: shown in part. Every board state with the stronger side to move resolved optimally from the priors, and every child trail ended at its condition, checked separately for windows of one to three moves of that side. As the window widened, fewer priors were needed and each use searched more. The priors took more bytes than the Syzygy tables for this boundary. The d field held the distance to mate, so d as a certification limit was not shown. Priors were removed on coverage alone, so speed and storage did not decide what was kept.
- Step 6: simulated with the demonstration's own search.
- No step has been run with the engine. The survey code of 29 November measures the engine alone (§2).

**What KRvK cannot show.** It never generates an irreversible exit, since its only one is redundant, and it never depends on a downstream boundary. Those parts of steps 2 and 4, and the storage window claim of goals general statement 29, stay untested by it (16).

---

## 1. The designer's statements (30 November and 1 December 2026)

1. **Nothing unspecified is settled by assumption.** Where something is not specified well enough, it is asked about. The session does not make a decision of its own to resolve it in order to deliver something, because the approach has to consider the logic of specifying, and of integrated specification, so that viable approaches are not excluded from the architectural design.
2. **An implementation choice is recorded as a choice.** Implementation choices have to be made. The documents state that each is a choice of integrated specification and can be programmed variably.
3. **The work leads to implementation.** The work builds up to knowing enough to plan code that satisfies what is specified. Code and documents are changed only when the designer approves and confirms.
4. **The conditions are numbered.** The conditions are generated and referenced in numbered form, from the output of the generated solution that provides the pool of these conditions. The work goes back to front from them, to resolve the irreversible segmented boundary and the board states to add to the priors.
5. **The list of conditions, and the two directions of its numbering.** A process generates all the mates and the conditions under which moves leave an irreversible segmented boundary, giving an exhaustive list of these conditions, output as an array or list. The index of an entry in that list is its number. For this ever to be efficient there must be a spigot function and an inverse spigot function. The full list takes a long time to produce on demand and carries storage concerns, and it does not need to be enumerated every time. Sometimes the number is in hand and the board state it stands for is derived. Sometimes the board state is in hand and its number is found. This has been put to him as a viable approach. It has not been created.
6. **What an added board state carries.** A board state added to the priors has the d-depth metric and the child. The child links a downstream board state to another board state prior. The d-depth limit denotes the certification d-depth required to certify the board state, the child, and the condition in the index. The condition is the one that results either in mate or in a change of irreversible segmented boundary. The condition informs the direction of the chaining of the priors, and the child bounds the search space between two priors. Revised on 1 December 2026: the entry holds the child as a reference and the distance in plies to it, in place of the condition (survey goal file, statements 32, 55 and 56).
7. **The engine evaluates between priors.** The engine evaluates between two priors. The board state prior and the child bound the search space, so what is evaluated is the gap between understood and certified priors.
8. **A mate the engine settles on is not enough.** The engine's behaviour of choosing a mate once it resolves one, with no consideration of optimality, is not kept. The search space is bounded by the priors, between two board states. This has to be integrated into the approach, since leaving the engine's behaviour in produces bad results.
9. **Where the uncertainty is.** The uncertainty lies in the generation and spigot logic; in the logic of keeping, adding or omitting board states from the priors, which concerns not only the pool in each round but the priors as a whole, balanced for speed, storage and coverage; and in the explicit logic of how the engine is handled with priors, both Syzygy and the ones being constructed. The rest he takes to be documented appropriately. The integrated specification of the numbered conditions is his to resolve, in the way he has in mind.
10. **The KRvK example keeps its stored outputs in the storage window, and says so.** The designer states that in working out the KRvK example, for documentation, what holds the outputs outside the window can be kept an integrated specification: the generated outputs are stored, with all of it in the burden of the storage window, so that the principle of what is being done and how it works is articulated while it is clearly denoted that this is being done. It is a choice of integrated specification for the example (statement 2), where the storage outside the window is deliberately variable (survey goal file, statement 47).
11. **In the KRvK example, a condition the rules already decide is redundant.** (30 November 2026) The designer states, of the boundary taken for the demonstration, that its only irreversible event short of a terminal condition leads to a draw the rules already decide. That condition is redundant and is not generated: the evaluator sees it natively, and it can arise only after a sub-optimal move. This holds within the integrated specification of the survey approach and the choice of the d-depth metric and the child (survey goal file, statement 32), and does not exclude other approaches.
12. **The demonstration goes ahead even where Syzygy comes out ahead.** (30 November 2026) The designer states that KRvK is to be demonstrated even if the cost model shows the result to be inferior to the Syzygy solution (survey goal file, statement 20; `boundary_board_states_cost_model.md` §1, item 10). This holds within the integrated specification of the survey approach and the choice of the d-depth metric and the child (survey goal file, statement 32), and does not exclude other approaches.
13. **An example is specified with its general case.** (30 November 2026) The designer states that KRvK is specified in detail while the general case is documented beside it: the nuances of the terminal conditions and of irreversible segmented boundaries, which reduce in complexity when applied to KRvK, are carried forward in the documents so that the approach can be generalized. The general case is reflected in the method, with generation and the spigot function, and in the work used to progress. As long as the example progresses with the general case in view, the work does not have to be rederived for the program to progress.
14. **For the KRvK example, coverage and a time allowance are held, and storage is minimized.** (30 November 2026. The session's proposal, which the designer agreed to.) A prior is judged by trying it with and without it, relative to the other priors, with the engine at time t. Full coverage and a time allowance for each board state in use are held. A prior is removed while both still hold, trying first those that save the most for the least added search, and this is repeated until nothing changes, since removing one changes what the others are worth. It is a choice of integrated specification for the example (statement 2). The value of the allowance is not set.
15. **Certification by proof trees.** (30 November 2026) The designer states that there is a protocol for understanding when to do proof tree checks for certification, that its behaviour is to follow as he states it and not approximately, and that this is for certification.
    - Where the engine chooses a sub-optimal move, and the optimal move from that board state can be resolved from a proof tree exhaustively covered within the d-depth limit, giving closure and certainty of optimality, that gives the proof tree for all its deviations too.
    - The proof tree covers radially from the d-depth limit, and may or may not cover existing priors.
    - Where it certifies optimality within the limit, it can still certify even where some branches are stated to remain uncertain. Any optimality that requires certification outside the d-depth limit is expected. This is what the d-depth limit denotes.
    - By expanding the d-depth limit, finding the proven optimal route within it and chaining together, there is an understanding of coverage from the composition of those proof trees overlaid.
    - He puts it that perhaps a composition of board states at various depths gives a partial certification that another partial certification can be combined with to provide full certification. A batch of board states with various d-depth limits together reveals optimal coverage that provides further certification when considered part-wise in composition.
    - That certification can be depended on, and even recorded as certifications that can be proven by regenerating them.

    Integrated specification it depends on: the d-depth metric and the child, configured this way (survey goal file, statements 32, 48 and 49), with d as the certification depth checked to determine the optimal move (§4, reading 2). It does not exclude other approaches. The proof tree statements of the goal front are in the exact check goal file (§4, reading 6).

    Combining partial certifications is part-wise certification. It is outside the scope of the survey goal and is kept here as progress (survey goal file, statement 53).
16. **Priors are decided by their orientation under a time cost.** (30 November 2026) The designer states that priors can be placed in a smart way to reduce the burden of having to regenerate the entire proof tree to reach the child prior, which can be used to segment the work, and that this is why there is a benefit to adding priors neither at the immediate neighbour of a board state nor at the extreme end of the proof tree. The cost required to resolve the search space of a board state relative to its child is a time cost of the evaluation of each board state, so there is an explicit cost in speed to be understood in the balance, because it is a matter of fitting constraints. What is costly to rederive depends on where the priors are placed and on the cost of bounding the search between priors, so it is about the orientation of the board state priors for the optimality of the cost model. This is what entirely informs decisions about priors in reality.

    Integrated specification it depends on: the d-depth metric and the child (survey goal file, statement 32). It does not exclude other approaches.
17. **The child gives progression.** (30 November 2026) The designer states that the child metric informs the next prior, and that the next child reached, sharing the same condition, is progression. This was given in answer to how a search tells that a prior it reaches moves it forward. Revised on 1 December 2026: the entry no longer holds a condition (statement 24), so progression is the next child reached.

    Integrated specification it depends on: the d-depth metric and the child (survey goal file, statements 17, 32 and 48). It does not exclude other approaches.
18. **Priors are for both sides.** (30 November 2026) The designer states that priors are both Black and White priors, that there is no reason they should be only White, and that the generalized understanding integrates priors being able to be added for both sides (goals general file, statements 24 and 27).

    Integrated specification it depends on: priors for each side as goals general statement 24 gives them. It does not exclude other approaches.

19. **A better line past the limit is accepted.** (30 November 2026) The designer states that any recorded prior must resolve an optimal route to mate. It need not resolve all lines, and a more optimal route may be found later because not all branches are resolved. An optimal route can be resolved within a d-depth limit with some branches left unresolved because the window is reached. That is a partial depth certification and not a complete one, which is why the d-depth limit is carried forward in the prior. A more optimal line past the limit is expected and is the accepted threshold of certifying the board state as a prior in the first place. The limit exists because of storage window limitations. The chaining of priors informs reachability, resolving certainty beyond reach that is pre-certified as optimal within the storage window's limit. This is a deliberate architectural choice, part of full coverage with limited depth as against exhaustive coverage.

    Integrated specification it depends on: the d-depth metric and the child, with d as the certification depth (survey goal file, statements 32, 44 and 49; §4, reading 2). It does not exclude other approaches.

20. **The condition is the anchor of the optimal route.** (30 November 2026) The designer states that the conditions allow an entire optimal line to be connected when priors are chained, and that the terminal condition informs the direction of the search toward optimality when chaining. The child metric bounds the search space between priors. The condition, when the chained priors are followed, helps inform how to focus the search for the mate or condition, and how one knows one is closer and not farther. It is a meta-informative piece of a prior, the anchor point of the optimal routing from back to front, and a surface for integrated specifications to query if anything more is built on it. Otherwise it may be only a storage burden that can be removed to reduce what each entry stores. He raises that as a possibility. Superseded on 1 December 2026 by statement 24: the condition is not held, and the distance in plies to the child takes its place.

    Integrated specification it depends on: a condition and a child held in the prior (survey goal file, statements 17 and 32), as they stood before statement 24. It does not exclude other approaches.

21. **What is done with stored search results depends on the goal.** (30 November 2026) The designer states that what is done with stored search results depends on the integrated specification that is best for the goal. It is left until it is understood which conditions matter for when to clear and when not to, and resolving it needs detailed specification. Taken further on 1 December 2026 for typical use and for progression (survey goal file, statement 50).

    Integrated specification it depends on: the goal that is chosen. It does not exclude other approaches.

22. **The first search between priors.** (1 December 2026) The designer confirms that full coverage in the search between priors means switching off the engine's shortcuts that skip or reduce replies. A set depth starting at 4 is fine, and it is always a variable knob that can be calibrated.

    Integrated specification it depends on: survey goal file, statement 51. It does not exclude other approaches.

23. **The child is a reference, not a board state.** (1 December 2026) The designer states that the child metric should not in itself be the board state, since a board state is costly in storage. A child that is referenced exists as a board state prior and so has an index, such as a row, which the metric can reference. A child from the generated set is denoted differently, to show where it comes from.

    Integrated specification it depends on: survey goal file, statements 32 and 55. It does not exclude other approaches.

24. **The condition becomes the distance in plies to the child.** (1 December 2026) The designer states that the condition can be replaced by the distance, in plies, between the board state prior and its child, since the chaining of priors can resolve navigation of optimality and the condition no longer serves a purpose in the prior. The distance scopes the proof size requirement between the two and guides rederivation. The condition idea shifts to this understanding. The board states the work goes back from can still be generated, and serve as children, in the generated set where they are not priors. This changes the storage requirement of each entry.

    Integrated specification it depends on: survey goal file, statements 32 and 56. It does not exclude other approaches.

25. **The d-depth limit and the distance to the child are different things, and the distance is within the certified depth.** (1 December 2026, revised later that day) The designer states that the two are not to be blended. The d-depth limit bounds what can be certified as optimal and reachable. It states that the child is the optimal choice when the proof tree at the d-depth limit size is considered. The distance to the child is another proof tree, created during play to arrive at optimal navigation between priors. It is the depth required to resolve the board states properly and find the route to the child, the precise number of plies required, no more and no less, and the composition of the moves that make it up is not known from the number. The orientation of the priors bounds the search space, and the depth required, to resolve the gap between them. This is a critical part of the integrated specification choice. Revision: earlier on 1 December 2026 this read that the distance is not bounded by the d-depth limit. The designer states that this was residual, from a confusion in which the d-depth limit had been taken as the distance between the child and the board state, and that it should not stand. In principle the distance between a prior and the child it denotes cannot be more than the certified distance from the proof tree that exhausts coverage, denoted by the d-depth ply proof tree limit certification.

26. **Exhaustive coverage, and full coverage at limited depth.** (1 December 2026) The designer states that exhaustive coverage is as Syzygy understands it, each board state resolved into storage to the depth required to resolve everything under force. Full coverage at limited depth is that the priors, and the children their proofs navigate to, are bounded to a depth at which the engine searches to navigate between priors anyway, and that depth is variable, dependent on the board state and the distance to the child prior. Where a board state lies in a gap, the proof tree is constructed until the path resolves. Coverage is bounded by the distance to the child or by the irreversible segmented boundary (survey goal file, statement 62).

27. **A board state that is not a prior, resolved by a proof tree no deeper than the maximum distance.** (1 December 2026) The designer states that the proof tree needed to resolve a position that is not a prior is no deeper than the maximum distance between a prior and its child among the priors, provided full coverage is certified. The routing it finds covers that board state, the prior reached and its child, and play continues along it (survey goal file, statement 63).

28. **Resolving the tree is ruling out by pruning, and a tree in which no prior resolves under optimality is a draw.** (1 December 2026) The designer states that the proof tree, which may cover several priors, is analysed for optimality by pruning it, as in the exact check understanding (survey goal file, statement 64).

29. **Candidates that resolve optimally are equally viable within the certified bound, and the trail sum is not required.** (1 December 2026) The designer states that several priors resolving within the pruned proof tree are equally viable if they navigate the priors optimally to the outcome the priors dictate, and that the trail sum is not required for the survey, though it can be held as an integrated specification (survey goal file, statement 65).

30. **The pruned proof tree is for use, progression is separate, and an unresolved board state draws by repetition.** (1 December 2026) The designer states that the pruned proof tree is used to search between priors and that the progression of priors, with its changing d-depth limit, is a different thing, and that where no candidate resolves the engine can play an outcome it is uncertain about, which emerges as a draw under repetition (survey goal file, statement 66).

    Integrated specification it depends on: survey goal file, statements 32, 56 and 57. It does not exclude other approaches.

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
4. The child and the distance.
5. The list of conditions, the spigot function and its inverse.
6. A search bounded between a prior and its child.
7. Reuse of priors from one board state to the next (survey goal file, statements 21 and 26).
8. A survey applied agnostically of pieces (survey goal file, statement 25).
9. A calculation of the bit size of an entry, and a count of the conditions of a boundary.

A scratch demonstration, which is not program code, shows parts of items 1, 4 and 5 for the demonstration's boundary (§0).

The F/P code is recorded in `boundary_board_states_f_p_empirical_record.md`. Its one stored format for a prior holds d and an opaque index and no child (§2, item 4 there). A format used by the survey would be a new choice (statement 2).

### 3.2 To be resolved

Grouped as statement 9 gives them. The points under each are listed by the session.

**A. Generation and the spigot function.**

Specified (survey goal file, statements 27 to 31, and the later statements cited in the items):
1. The set is both kinds of exit of one irreversible segmented boundary, exhaustive and numbered.
2. There is a spigot function and its inverse over that list.
3. The generation is architected so that both functions can easily be derived from it.
4. The test of viability: what the machinery stores comes to less than what the positions it replaces would take as entries in the priors. Terminal mates can give a saving. Moves off the boundary give none. The exits are enumerated either way. Where the Syzygy solution comes out ahead for a boundary, using it is optimal relative to what is available, and the work moves to the next boundary or considers other integrated specification options for that one, because the pool of approaches is not proven to be exhaustive (cost model file, §1, item 10). Which solution a segment uses also changes, in progression, the storage window cost of the chain it sits in (cost model file, §1, item 13).
5. The composition is fitted to each boundary. What generalizes is the way of finding each solution.
6. The nets, as calculation-emergent compositions within the boundary with programmable attributes for their conditions, resolving interdependently, are built into the generation and the spigot functions (survey goal file, statement 35).
7. The boundary is the first integrated specification and informs the pool of conditions. The terminal conditions include stalemates as well as mates (survey goal file, statement 36).
8. A condition the rules already decide is redundant and is not generated, as the designer stated of the demonstration's boundary (§1, statement 11).
9. The structure of the generation is the addressing: a location gives its board state without producing the list, and a board state is located generally, with the parity of the two directions used to check the specifics. There is room to optimize this (survey goal file, statement 40).
10. What is stored is the generator and its configuration, a variable compression shaped per boundary and per region, and specific regions of the generation space can be generated and searched (survey goal file, statements 41 and 42).
11. In progression, segmented dependency units need not fit in the storage window, where the program's priors are deployed (survey goal file, statement 43).
12. Every exit is covered, and certified only to limited depth (survey goal file, statement 44).
13. The conditions can be held off storage, ordered for fetching, and fetched part-wise, so that in progression the dependency network does not have to fit within storage (survey goal file, statement 45).
14. Only what is being worked on has to be in the storage window. What the storage outside it is, and how it is connected, is deliberately variable, to be solved for so as to exploit the generate and spigot operation (survey goal file, statement 47).

Items 9 to 14 depend on the integrated specification named in each of those statements.

Open:
1. The composition: how the exhaustive list is generated, with the nets built into it, so that its structure is the addressing and the spigot function and its inverse follow from it. One composition has been shown for the demonstration's boundary (§0).
2. How the work goes back from a condition to the board states behind it.
3. The bit size of an entry, to be calculated, and the cost of the generator and its configuration against what it replaces (cost model file, §1, item 14).
4. The number of conditions of a boundary, to be counted for each. It has been counted for the demonstration's boundary (§0).
5. Whether the engine's evaluator can aid in the generation, which the designer states he does not know (30 November 2026).
6. Whether a stalemate condition justifies its storage, or the evaluator resolves it without a prior. The designer states that the functional requirement of the spigot may make this not matter, and that his logic for that will follow (30 November 2026).
7. Whether a fetch from off storage can be relied on from where the evaluator runs, which the designer states he is not sure of. Not built or tested.

**B. Keeping, adding and omitting board states.**
1. Which board states are added, kept or omitted from the pool of a round.
2. How the priors as a whole are balanced for speed, storage and coverage.

Specified: what informs items 1 and 2 is the orientation of the priors under the time cost of each board state, as a matter of fitting constraints (§1, statement 16).

The order, full coverage first and then the optimization of orientation over all priors, and the testing of priors on another machine, are stated in the cost model file, §1, statements 19 and 20.

For the demonstration's boundary a first choice is made (§1, statement 14). It does not settle items 1 and 2 in general. How the arrangements are searched is a choice put in the plan for the code, which is not approved.

**C. The engine with priors.**
1. How the search is bounded between a prior and its child, so that a mate the engine settles on is not taken as resolved. Progression along the child is stated (§1, statement 17). A deviation departs from the child line and resolves in fewer moves than the child to a prior already resolved that fulfills it (survey goal file, statement 48), so it need not lie on the child line it left. A first approach to the search is stated (survey goal file, statement 51; §1, statement 22), and any other is integrated specification.
2. Removed, 30 November 2026, at the designer's direction.
3. How the check shows that the child or the destination is reached against every reply, with no better resolution within d (survey goal file, statement 22; goals general file, statement 31). What a check certifies is stated in §1, statement 15. How it is carried out is in the plan for the code, which is not approved.
4. Removed, 30 November 2026, at the designer's direction. Left open on purpose, below.
5. Removed, 30 November 2026, at the designer's direction. Left open on purpose, below.

The child marks the line on which the defending side is assumed to play optimally, and a deviation resolves in fewer moves than the child to a prior already resolved (survey goal file, statement 48). A choice between equally optimal priors holds as far as it is certified, so d is tracked (survey goal file, statement 49).

The routing of the coverage race and the chained dependencies is viewed through the search bounded between priors and the navigation of the priors, which is a different front from progressing them (survey goal file, statement 38). This bears on item 1 and does not say how the search is bounded.

In use, what a d-depth condition or child requires is fetched from off storage when required, so generation and the spigot are used on this front as well (survey goal file, statement 46).

**Left open on purpose, and not blocking planning.** The time t and the limit x (survey goal file, §3). How the key and the header are written is deliberately variable integrated specification (survey goal file, statement 34), and the calculation of the bit size does not wait on it. How a child and a distance are written in an entry belongs to what a prior holds and its data format, which are integrated specification (goals general file, statement 15). Whether the search ends at a prior it reaches, a Syzygy one or a constructed one, or continues from it, is the goal's decision (goals general file, statement 18). What the storage outside the window is and how it is connected is deliberately variable (survey goal file, statement 47). How part-wise certification extends is an integrated specification the designer has not fully worked out (30 November 2026). It is part of the part-wise certification process, left open on purpose, and not a blocker. It covers what d records for a board state that only a composition of partial certifications certifies (statement 15), and which inputs are enough to regenerate a certification (exact check goal file, statement 28). It is outside the scope of the survey goal, with its chaining of partial certifications (survey goal file, statements 53 and 54). The chaining of board state priors is part of the survey. An entry no longer holds the condition (survey goal file, statement 56).

---

## 4. Readings

The session's, offered for correction.

1. **What is numbered.** Statements 4 and 5, and survey goal file statement 27, number the conditions. Survey goal file statement 14 has the survey naming board states by number, statement 17 there wrote the destination and child as full board state numbers, which was revised on 1 December 2026 to a child that is a reference (statement 55 there), and the code numbers board states. This reads the later statements as governing what is numbered. How a child is then written is left open on purpose (§3.2).
2. **What d denotes.** Revised on 30 November 2026, at the designer's direction. The designer states that d is the certification depth that is checked to determine the optimal move, which the optimality of the child is based on, and that it has nothing to do with the distance between the child and the board state. Direction is not taken from d where the d-depth metric and the child are integrated in this way. A different integrated specification may do otherwise, since the goal front is variable. This reads it with construction file, item 28. The earlier wording, that d reaches to the condition, is withdrawn. The distance in plies to the child is its own field of an entry (survey goal file, statement 56), and d is not it, though the distance cannot be more than the depth the proof tree of the board state is certified to (statement 25, revised).
3. **What the third uncertainty covers.** This reads the third part of statement 9 as including both the bounding of the search between priors and the certification check.
4. **A mate in the engine's search.** Read from the source of one engine, as it stood unchanged on 30 November 2026. It scores a shorter mate higher among the lines it searches, and it goes on skipping moves after finding a mate. A mate it settles on therefore does not show that no shorter one exists. This bears on statement 8. Nothing was run for it.
5. **What the same engine's source offers for generation.** Read on 30 November 2026. It can set up a board state, list its legal moves and detect check, so it can test whether a board state is a mate or has a move off the boundary. Its table lookup turns a board state into a number over the placements of pieces, in that direction only. Nothing was found in it that turns a number back into a board state, steps backward from a board state, or lists mates. This bears on §3.2, A, open item 5. Nothing was run for it.

6. **Where statement 15 sits with the proof tree file.** The exact check goal file holds the proof tree statements of the goal front. Statement 5 there gives a worked case in which the evaluator's moves are checked at each board state of the tree and priors from the tree resolve the differences. Statement 6 gives partial certification, statement 10 the proof tree as the certification, composed part-wise where it does not fit, with the check separate from writing entries, and statement 28 part-wise certification as its own segment, regenerated from its inputs. The copy available lacks statements 13 to 27 and its findings section. The goal work file, §3 reading 1, reads statements 24 to 26 of it. The exact check statements 1 to 29 predate the bridge and give general ideas. Where they differ from the current approach, the current approach holds.

---

## 5. Status

| Element | Status |
|---|---|
| Survey code | Written on 29 November 2026. Measures the engine alone. Builds no priors, certifies nothing, writes no d |
| Bridge | Held in the bridge file. Not changed for the survey |
| Priors, check, child and distance | Not in program code. Shown in part in a scratch demonstration (§0) |
| List of conditions, spigot and inverse | Requirements stated (survey goal file, statements 27 to 31, 35, 36 and 40 to 47; §1, statement 11). Composition open in general. Shown for the demonstration's boundary in a scratch demonstration (§0). Not in program code |
| Bit size of an entry | Not calculated. How key and header are written is deliberately variable, and the calculation does not wait on it |
| Survey goal file | Statements 27 to 47 added on 30 November 2026, 48 and 49 later the same day, and 50 to 66 on 1 December 2026. Statements 37 and 39 moved to §1 here, as statements 11 and 12 |
| KRvK example | Not built in program code. Shown in part by a scratch demonstration (§0). Its generated outputs are to be stored and counted wholly in the storage window, denoted as a stand-in for storage outside it (§1, statement 10) |
| Search bounded between priors | Progression along the child is stated (§1, statement 17), and a first approach to the search (§1, statement 22). In the plan for the code, which is not approved for coding |
| Plan for the code | Put to the designer, not approved. His review resumes from its first step, laid out on the six steps of §0 |
| General protocol | Compiled in §0 on 30 November 2026, in a shape the designer confirmed, offered for correction |
| Keep and remove | What informs it is stated (§1, statement 16). A first choice for the demonstration's boundary (§1, statement 14). How arrangements are searched is open |
| Certification by proof trees | Stated (§1, statement 15). How its part-wise composition extends is left open on purpose (§3.2), and it is outside the survey's scope. In the plan for the code, which is not approved. Not in program code, and not run |

---

## 6. Provenance

The statements of §1 are the designer's, of 30 November 2026, made while the code was being read toward a plan of implementation. Statements 4 to 8 were written into the survey goal file later on 30 November, within its statements 27, 32 and 33, at the designer's approval. §3.2 A was revised, reading 1 revised and reading 5 added the same day, after his further statements (survey goal file, statements 27 to 31). §2 was read from the goal files of 29 November. §3.2 groups the session's points under the designer's three, apart from what is marked as specified, which follows his statements. §4 is the session's. Nothing was built or run in making this record. After the designer's statement on the encoding (survey goal file, statement 34), §3.2 and the status table were corrected the same day, at his approval. Later that day, at his approval, two further points of §3.2 were moved to what is left open on purpose (goals general file, statements 15 and 18). The outcome of a comparison that the Syzygy solution wins was then added to §3.2 A, at his approval (cost model file, §1, item 10). Later again, at his approval, §3.2 A and C and the status table took in survey goal file statements 35 to 38, and the comparison with the Syzygy solution in §3.2 A was reworded to sit with the storage window cost of the chain (cost model file, §1, item 13). After that, at his approval, §3.2 A and the status table took in survey goal file statements 40 to 44 (cost model file, §1, item 14). Later, at his direction, progression and use were separated in §3.2 A, item 11, and survey goal file statements 45 and 46 were taken into §3.2 A and C and the status table. Survey goal file statement 47 was then taken into §3.2 and the status table, and wording that read the off-window storage as a server was adjusted, at his direction. Statement 10 of §1, on the KRvK example, was added after that, at his approval. Statements 11 and 12 of §1 were first recorded as statements 37 and 39 of the survey goal file, and were moved here at the designer's direction. Later again on 30 November, at his approval, §0 was added as the session's compilation, statements 13 and 14 were added to §1, and §3, the status line and the status table took in survey goal file statements 48 and 49 and what the scratch demonstration showed. Reading 2 was revised the same day, at his direction, after his statement on what d denotes. Later the same day, at his direction, direction taken from d was removed from §3.2 C, and reading 2 was restated after his further statement. Later on 30 November, at his approval, statement 15 was added to §1 with the integrated specification it depends on, its general case was added to §0 beside the demonstration's boundary, and §3.2 C, reading 6 and the status table took it in. After his statement that the exact check statements 1 to 29 predate the bridge, the last sentence of reading 6 was replaced, at his approval. Later on 30 November, at his approval, statement 16 was added to §1, and §3.2 B and the status table took it in. Later on 30 November, at his direction, statements 17 and 18 were added to §1, and §0, §3.2 and the status table took them in with cost model statements 18 to 20. Later the same day, at his approval, the sentence in §3.2 C that gave the condition after a deviation as not stated was replaced from survey goal file statement 48. After his statement on how part-wise certification extends, items 4 and 5 of §3.2 C were moved to what is left open on purpose, and the status table took it in, at his approval. On 1 December 2026, at his approval, statements 19 to 21 were added to §1 from his review of the evening of 30 November. Later on 1 December 2026, at his approval, statement 22 was added to §1, and §0, statements 15 and 21, §3.2 and the status table took in survey goal file statements 50 to 53. Later again on 1 December 2026, at his direction, §0, §3.2 and the status table took in survey goal file statement 54. On 1 December 2026, at his approval, statements 23 and 24 were added to §1, and §0, statements 6, 17 and 20, §3, the readings and the status table took in survey goal file statements 55 and 56. Later on 1 December 2026, at his direction, statement 25 was added to §1, and reading 2 and the status table took in survey goal file statement 57. Later again on 1 December 2026, at his approval, §0 took in survey goal file statements 58 and 59, and the status table took in their range. Later again on 1 December 2026, at his direction, §0 took in survey goal file statements 60 and 61. Later again on 1 December 2026, at his direction, statement 25 was revised, since the distance cannot be more than the certified depth, statement 26 was added to §1, and reading 2 and the status table took in survey goal file statements 57 (revised) and 62. Later again on 1 December 2026, at his direction, statements 27 and 28 were added to §1, and the status table took in survey goal file statements 63 and 64. Later again on 1 December 2026, at his direction, statements 29 and 30 were added to §1, and the status table took in survey goal file statements 65 and 66.
