# F Goal: The Survey Operation, in the General Agnostic Case

**Status.** Written on 5 December 2026, at the designer's direction, as one place in which the protocol and procedure of the survey operation can be read, followed and tested as the general agnostic approach, from the principle of the operation. It is the session's compilation from the designer's statements, offered for his correction. It adds no statement of the designer's, changes no other file, adds no primitive and does not touch the hard core (`boundary_board_states.md` §14 items 7 to 11). It belongs to the protective belt. Where it differs from a statement in another file, the statement holds and this file is corrected. It is stated in general terms. KRvK and KRvKR are labelled examples, and nothing here is fitted to either.

**How to read it.** Square brackets give where a line comes from: `[survey n]` is statement n of `boundary_board_states_f_p_survey_goal.md` (§5 there holds the statements ported from the retired exact check file, as `EC n`); `[goals general n]`, `[cost model n]` and `[chaining n]` are statements of those files; `[plan Cn]` is a numbered choice of `boundary_board_states_f_p_survey_implementation.md`; `[record reading n]` is a reading of `boundary_board_states_f_p_survey_empirical_record.md`; `[code: file]` is where the code shows a fixed choice. The code is the bare bones framework that shows what zero integrated specifications looks like, so any real deviation from this file can be read from how the code was implemented [chaining 34]. Statement 34 of the chaining file says that every integrated specification fixed in code is to be marked there as a variable front, and the code written before 5 December 2026 marks few of them.

---

## 1. The principle

1. **What the program is for.** The program surveys the landscape of the combinatorial compositions of integrated specifications, in order to expand the frontier of certainty for the weak solution of chess. Syzygy is a single composition with given integrated specifications. The program varies the configuration of the priors to see whether the frontier can change when the integrated specifications are optimized. It is a disciplined Lakatosian program that tests systematically. It does not claim that any composition will beat Syzygy, and no composition is a pass or a failure of the program [goals general 33]. A boundary where Syzygy wins is a usable result, and the work moves to the next boundary or to other compositions, because the pool of approaches is not proven exhaustive [cost model 10].
2. **What the survey is.** The survey is an operation of F over an irreversible segmented boundary. It creates the base initial prior set from whatever window is available, and builds out from there, back to front, to the calibration wanted. Its output is a prior set that later goals can progress with other aims [survey 58, 59, 53]. The survey is not a catalog of certified board states. A prior is kept where keeping it costs less than regenerating it [survey 81].
3. **What an integrated specification is.** Choosing one excludes other viable approaches from what is built, while the others are not ruled out. The choices are recorded as variable fronts, balanced under the cost model (storage, speed, coverage), and the composition of the choices determines the frontier that can actually be reached [goals general 14, 33].
4. **The machine is part of the composition.** Whether a composition extends the frontier can depend on the machine that runs it, since the speed side of the cost model depends on t, which varies with the machine [goals general 30, 31, 33; cost model 20].

---

## 2. The procedure, in the general case

**Input:** an irreversible segmented boundary, with its metric conditions; a setting for every front of §4.

**A. The boundary.** A boundary is written kxvky, x and y being sets of pieces, together with its own predefined metric conditions M (castling rights, en passant, pawn placement and the like). The boundary defines M, and M can bound the placement of pieces. If M is null, the boundary has no metric conditions. Boundaries that differ in piece combination or in M are different boundaries, and reachability between them is directed by irreversibility: a boundary with more rights reaches the ones with fewer, never the reverse [survey 36; chaining 10, 19 to 21].

**B. The exits and the generator.** The boundary has three classes of exit, and the generator's goal is exhaustive coverage of them. Each exit is identified by the destination the generator produces [chaining 11, 13, 35].
- *Terminal exit:* a game ending board state inside the boundary, derived from the boundary's conditions together with M. The destination is the last, terminal, board state.
- *Capture exit:* one piece is captured, so (x,y,M) goes to (x',y,M), (x,y',M), (x',y,M') or (x,y',M'). A capture need not change M. The neighbours reached by capture are one for each distinct kind of capturable piece on each side, kings never being captured. The destination is the board state after the capture [chaining 17, 33].
- *Metric exit:* a change of M inside the same piece combination, (x,y,M) to (x,y,M'), such as a pawn move, a rook or king move that removes castling rights, or en passant, which lasts one ply. A capture can change M in the same move [chaining 18].

The conditions are one numbered list, produced by the generator composed with the spigot function and its inverse. Generation can be held off the storage window and fetched part-wise [survey 27, 28, 40 to 47, 67]. The classes are fixed. How a generator produces them for a boundary, and what its metric conditions are, is chosen when the boundary is taken up [chaining 32].

**C. Order.** The work runs back to front across boundaries as well as within one: a boundary is resolved after the neighbours its exits enter. A boundary with only terminal exits needs nothing downstream. A boundary whose downstream has priors from Syzygy only, and none from the survey, waits for them [chaining 32, 37]. The generator reads the downstream's resolution of each exit, which is an open front (§4, row 5) [chaining 36].

**D. Within the boundary: priors, back to front.** The work goes back from the conditions [survey 2, 27].
1. *Entry:* a prior is a board state of the side that holds the priors, with its key, its child (a reference to the next prior on the line of optimal play, or a condition), the distance in plies to the child, and d, the depth to which the choice is certified. Each size is derived from the counts and is not fixed [survey 30, 32, 55 to 57; plan §3].
2. *Certification:* optimality is certified by a pruned proof tree to the depth d. Optimality that needs more than d is expected, and this is what the limit denotes. A board state that cannot be certified within the window is at the frontier of certainty [survey 32, 64, 72; EC 10, EC 30].
3. *Two ways to construct:* truth rooted, where the priors are rooted in exhaustive certainty and carry no d, and depth built, where no truth source is used and each prior carries d [survey 73].
4. *Placement:* priors that must exist, whatever the spacing, are placed lowest layer first, so that deviations are informed; spacing is a starting orientation and not a rule [survey 74, 76, 83, 86].
5. *Orientation:* with full coverage held, each prior is tried for removal, and the change is kept only if coverage holds and the bits fall [plan C24, C47].
6. *End:* the loop ends at the fixed point of its calibration and the frontier of certainty. Board states not resolved get no prior, and draws are not certified [survey 53, 71, 72].

**E. Use.** Play follows the priors. Between a board state and its child a pruned proof tree is searched with the move generator, and its results are dumped after each move. Nothing of the downstream is loaded in play, since construction and progression already did that work. Progression and use are two fronts with different costs [survey 46, 66; chaining 15; plan §4].

**F. Measure and compare.** A run reports its bits, the count of board states a play resolves (the difficulty, reproducible), the time (emergent from the machine), and coverage. Cost is not one number. A configuration is compared with another on the cost model, never confirmed best absolutely [survey 61, 80, 84; plan C12, C50].

**G. Downstream change.** A downstream change is required only if the soundness of the survey is compromised, and then the work is to recalculate or reconfigure. If the back to front construction is shown sound, no downstream change is needed [chaining 38; survey 75].

---

## 3. What the chaining adds

Each boundary is a segmented dependency unit with neighbours reached through the generator's exits. There are two fronts of back to front: within one boundary (§2 D), and across boundaries (§2 C), and the second has its own cost model. What the generator carries for each exit, where it is held and who does the work and when is an open variable front, balanced between holding information off-host (fetched part-wise, resolved before the survey, in the generator's own window) and rederiving it in working memory at each iteration (loading downstream priors and doing work between them). What is carried may be nothing, a classification (forced win, forced loss, draw or uncertain), the proof tree, or a graded value that ranks priors against each other [chaining 14, 26 to 30; cost model 15].

---

## 4. The integrated specifications

Each row is a front. *Fixed in the examples* is what the code holds to run KRvK (stages A to C) and KRvKR; *left open* is the range the designer has left variable; *where* says where to read the choice. A row's choice changes what the rows after it can reach, so a cost is stated for the choice made [chaining §4, "How the integrated specifications compose here"].

| # | Front | Fixed in the examples | Left open | Where |
|---|---|---|---|---|
| 1 | The boundary and its metric conditions M | KRvK, and KRvKR, both without pawns and with M null | Any piece combination and any M the boundary defines; which M cases are built | `segment.h`; chaining 17 to 21 |
| 2 | The generator's composition and coverage of exits | KRvK: two nets (mate, stalemate) as a placeholder; KRvKR: the conditions enumerated by going through every board state | The composition of a generator is a variable front fitted to each boundary; the coverage of terminal, capture and metric exits is required | `conditions.h`, `krvk.h`, `segment.h` of KRvKR; survey 67, 69; chaining 13 |
| 3 | How an exit is identified | The destination (KRvKR: numbered by the downstream board state it enters) | A setting | chaining 35 |
| 4 | What the generator carries for an exit | An exit counts as a condition only where the downstream resolves it as won; decided once at construction and not carried in the entry | Nothing, a classification, the proof tree, a graded value | chaining 26 to 30; `krvkr_c.cpp` |
| 5 | How the downstream is read | The downstream priors built in the same process, held in memory | In the generator before off-host storage, or during storage; from priors the survey built, or from a reference such as Syzygy | chaining 36 |
| 6 | Where the generator and conditions are held | All in memory in one process; nothing is hosted off the window, and the ledger reports where each part would sit | In the window, or off-host and fetched part-wise | `conditions.h` header; survey 45, 47; cost model 15 |
| 7 | The mode of construction | Truth rooted and depth built, both built; KRvKR in depth built only | Either, per boundary | `construct_truth.h`, `construct_depth.h`; survey 73 |
| 8 | The window W | Test values (2 to 16) | Variable, each configuration with its own t constraints | survey 87; plan C13 |
| 9 | The spacing | 1, 2, 3 and 5 moves of the side holding the priors | A starting orientation; may be violated where chains do not inform an optimal line | survey 74, 76 |
| 10 | d and the largest distance | Derived from the window and the placement; none when truth rooted | The depth of search between priors follows the distance or is fixed | survey 70, 73 |
| 11 | The key, the child and the distance | Own number under folding; a pointer to a row, or a class index with a marker bit; distance of the largest count | How a key and header are written is deliberately variable | `priors.h`; survey 34, 55 to 57; plan C38 |
| 12 | The metric of a value | KRvK: plies to mate. KRvKR: plies to the first exit, downstream distance not added | Plies to the exit, plies to the end of the downstream chain, or a certified bound on each | `segment.h` of KRvKR; chaining §4 |
| 13 | Which side's priors are held | The side that wins is held; for KRvKR White's, with Black's the colour mirror | Whether the mirror is taken; valid only where both sides hold the same pieces; to be stated when priors are presented | chaining 1 |
| 14 | Folding by symmetry | The eight board symmetries (which do not hold with pawns or castling) | Per boundary | `boundary.h`, `segment.h`; survey 17 |
| 15 | The certification check | Walks every move to the depth checked; shallow first, deepened to the window | Part-wise certification and what a record holds, outside the survey | `certify.h`; plan C16 to C19; EC 28 to 30 |
| 16 | Orientation, phase 2 | Removal only, with a cap on tries as a setting; built for KRvK, not built for KRvKR (not needed there, by the designer's judgement) | Moving, replacing, adding | `orient.h`; plan C47; record reading 8 |
| 17 | Selection of a configuration | A sweep reporting each point, and a target given as constraints with the closest point presented | How a target shape of the cost model is given | `krvk_c.cpp`; survey 87; plan C50 |
| 18 | The machine and t | t settled last, recorded with the machine and configuration; priors built on a weaker machine serve a stronger one | The most variable constraint | goals general 30, 31; cost model 20 |
| 19 | The storage outside the window | A stand-in: everything in the window | What the storage is and how it is connected (a disk, a server, other) | cost model 15 |

---

## 5. Applying it to a boundary, step by step

1. State the boundary, its piece combination and its metric conditions M, and say whether M is null.
2. Define the generator so that it produces every terminal, capture and metric exit as a destination, for that boundary's M, and number them as conditions. The classes are fixed; how they are produced is not.
3. Resolve the order: list the neighbours the exits enter, by the counting of §2 B. Their priors must exist first, from the survey or from a reference; a boundary with only terminal exits is first.
4. Choose a point on every front of §4, and mark each choice in the code as a variable front. The choice for fronts 4 and 5 is a balance between off-host storage and rederivation, under the cost model.
5. Run the survey back to front (§2 D), and record the settings, the machine and the configuration with the result.
6. Measure bits, difficulty, coverage and time, and compare with other configurations, and with Syzygy where a table exists, as one composition.
7. Change one front and run again, to see how the frontier moves. A result holds for the configuration under which it was obtained, and is not evidence for or against the approach under another.

---

## 6. How it is tested

- **Independent checks.** Each check shares no code with the goal. `check.py` and `check_b.py` check stages A and B (numbering and conditions; the certification against Syzygy). `check_c.py` checks stage C's priors as board states against Syzygy: that each prior is a won board state, that the chain of distances is the Syzygy distance, that the child is reached on a line of best play, that the bits recomputed from the counts are the goal's, and that a pruned proof tree written in the check resolves a sample to the Syzygy distance. `check_survey.py` runs the three on the composed goal. `check_krvkr_self.py` checks the KRvKR result without any KRvKR table, and `check_krvkr_syzygy.py` compares it with the KRvKR tables on every board state.
- **Syzygy as a composition.** The Syzygy result can be reproduced from the program by specifying the integrated specifications to match the approach that implements it, which shows whether that configuration is optimal [goals general 33]. At the other end of the spacing range the survey stores a prior for every resolved board state: with spacing 1, the KRvKR build held 392,459 priors, one for each resolved White-to-move board state (the session's observation from the sweep, not a statement of the designer's).
- **A sweep.** Settings are read at run time, a sweep over configurations reports each point, and a target given as constraints presents the closest configuration [plan C49, C50].
- **A result is read under its configuration.** The run says what it ran and which statements it follows before it is run, and a result under a configuration the designer did not choose is not offered as evidence for or against his approach [onboarding rule 13].
- **Failed attempts count.** If Syzygy remains best, the failed attempts are collected as load bearing evidence that the limitation Syzygy states is the real one, and why an attempt fails informs how the program proceeds. A composition that extends the frontier past those limits means the program has succeeded in one of its goals outright [goals general 33].

---

## 7. What has been shown so far

Stated as dated results, with where each is held, and not as claims about other segments.
- **KRvK** (stages A to C, composed, 5 December 2026). The priors agree with Syzygy at every won board state under every configuration of the sweep, with the three checks passing, in both modes [plan §6; record reading 7].
- **KRvKR, depth built, no KRvKR table read when it was built** (5 December 2026). Compared on every board state with the KRvKR tables: no wrong resolution, no missed forced win, and the unresolved board states are draws and the colour mirror of White's wins, which is the expected uncertainty. No phase 2 is needed for it [record reading 8; goals general 34].
- **Limits of these results.** One segment in the null metric case, with the conditions enumerated and not generated, nothing hosted off the window, and the chaining of exit information not built. The designer states that the survey is not proven agnostic until the bridge between the generator and the agnostic approach is resolved [goals general 34; chaining 22 to 38].

---

## 8. Open, and left open on purpose

Left open on purpose: what the generator carries for an exit, where it is held, and the downstream reading (§4 rows 4 to 6) [chaining 26 to 30, 36]; the metric condition logic and the pawn, to be specified when a boundary that defines them is taken up, and before the survey is called agnostic [chaining 12, 16, 19]; the first point on the front for a chosen boundary [chaining 32]. Not built: stage D, the general generator as code (no code is approved for it); hosting off the window; metric conditions and pawns; chains of more than two boundaries in code; phase 2 for KRvKR; part-wise certification (outside the survey) [chaining §5; plan §8, §9].

---

## 9. Where each thing is held

| File | Holds |
|---|---|
| `onboarding_protocol.md` | How a session works with the designer, and a description of each file |
| `boundary_board_states_f_p_goals_general.md` | Statements about goals in general, including the program's purpose (33) and the first blind test (34) |
| `boundary_board_states_f_p_survey_goal.md` | The designer's statements on the survey (1 to 87) and the statements ported from the retired exact check file (§5, EC) |
| `boundary_board_states_cost_model.md` | The cost model |
| `boundary_board_states_f_p_survey_segment_chaining.md` | The chaining of segmented dependency units, the exit classes, the metric conditions, the open variable front and the composition of the specifications |
| `boundary_board_states_f_p_survey_implementation.md` | The plan for the code, its choices (C-numbers) and what is built |
| `boundary_board_states_f_p_survey_empirical_record.md` | What was run and read |
| `boundary_board_states_f_p_stockfish_bridge.md`, `boundary_board_states_f_p_goal_work.md` | The Stockfish bridge, and goal work that depends on linking priors to an evaluator |
| `boundary_board_states.md` and the construction file (in the repository) | The hard core and the F/P architecture |

---

## 10. Provenance

Written on 5 December 2026 by the session, at the designer's direction, from the documents named in the brackets and from the code of stages A to C and the KRvKR run (`survey_composed.zip`, `krvkr_survey.zip`). It is a compilation and is offered for correction. Nothing was run or built to write it.
