# F Goal: The Survey, Code Implementation

**Status.** Begun on 30 November 2026 at the designer's direction, as the file the code implementation accumulates in. The plan in it is under review. Stages A and B are approved, built and run (2 December 2026, §6). Stage C is approved, was built in two parts and composed into one goal (C43), and was finished on 5 December 2026 as `survey_stage_c.zip` with its independent check (§6). The three stages were then composed into one goal, `survey_composed.zip` (§6, C51). What is not built is listed in §6. Nothing beyond stage C is approved for coding. Stages are judged one at a time (§6). It is a companion to `boundary_board_states_f_p_survey_goal.md` and `boundary_board_states_f_p_survey_empirical_record.md`. It changes neither, adds no primitive and does not touch the hard core. §7 notes the choices held against survey statements 60 to 65.

**Naming.** This file names the engine, Stockfish 19, and the pieces of the example, because it is the implementation of that example in that engine.

**Terms,** as in the core file (`boundary_board_states.md`). A boundary board state is an equilibrium position under optimal play: a draw is available, any deviation loses, and both sides are materially live. An irreversible segmented boundary is the segment the survey works in. The frontier of certainty is what the proof size window allows. The two ways of constructing priors are truth rooted and depth built [spec: survey 73].

**What the survey is** [spec: survey 58]. The survey creates the base initial prior from within whatever window is available, builds up from that point, and optimizes the priors systematically through a closed loop to emerge with the calibration wanted. When the loop gives no emergent change, the priors are optimized to what they were set to calibrate to. In this plan that is two phases [agreed]. Phase 1 starts from the conditions and the first spaced priors, with no use of what the engine resolves natively [spec: survey 77], and adds priors back to front from the conditions (mates, stalemates, exits) until every board state the survey can resolve is covered, each prior certified only to a limited depth d. That is the depth built mode; the truth rooted mode is below [spec: survey 72, 73]. Phase 2 holds that coverage and tries moving, replacing, removing and adding priors, keeping a change only if the entries or the search become cheaper, until no change is kept. The calibration is the settings of §5 (the window, the depth of the navigation, the allowance and the limit for judging coverage), so another calibration is another fixed point [agreed]. The priors cover the space fully at a limited depth whatever the engine natively resolves, and play through them is navigation between certified priors, with no shortcuts and no choice made by an engine [spec: survey 60]. The depth of a search between priors follows the distance to the child, and from a gap it is built until the path resolves, which takes no more than the largest distance among the priors where full coverage is certified [spec: survey 62, 63]. A survey can also be given a prior to start from, to see whether improvements can be made from the state of another prior [spec: survey 59].

**Where the survey ends** [spec: survey 53, 58, 59]. The survey's operation ends at the fixed point of its own loop under its calibration, and at the frontier of certainty: board states that need more than the proof size window, and equilibrium draws beyond d, are reported and not resolved, and part-wise work on them is not the survey [spec: survey 72]. Past that, later goals, composed in the variable goal front, can load its priors and progress them with other aims, and play uses the finished priors (step 6). Loading a prior into a survey, to see whether improvements can be made from the state of another prior, is not excluded, and that is deliberate. In this file "progression" means changing priors toward a calibration [agreed]. The survey's loop does this for its own calibration, and a later goal does it for its own.

**Scope of the survey** [spec: survey 53]. The survey is the loop of §4 and the orientation calculations for priors and board state understanding, as a surveying operation. It generates initial priors. Later goals, composed in the variable goal front from F and P, can load them and progress them with other aims. Part-wise certification, with its chaining of partial certifications, is not in its scope, and what was worked out on it is kept in §9. The chaining of board state priors, which reaches mate beyond one window, is part of the survey and the survey depends on it: lines of a check end at certified priors, a fresh window starts at each, and play follows child to child [spec: survey 9, 54].

**Marks.**
- **[spec]** the designer's statement, cited.
- **[agreed]** the session's proposal that the designer agreed to.
- **[C1], [C2]** and so on: the session's choices, listed in §7, not yet confirmed.
- **[source]** read from the engine source and not run.
- **[left open]** deliberately left open as integrated specification. Not a blocker.

Citations: "survey" is the survey goal file, "record" the survey empirical record, "goals general" the goals general file, "construction" the construction file, "cost model" the cost model file, "exact check" and "EC" the statements of the retired exact check goal file, held in survey goal §5, "engine integration" the engine integration file.

---

## 0. How this file is used

The session's proposal, for the designer to correct.

1. The designer's statements stay in the goal files and the record. This file holds how the code is to carry them out.
2. The plan follows the six steps of record §0. Each step gives the general case, how it reduces in KRvK, what the code does, and what shows it works.
3. A choice stays marked until the designer confirms it. It is then marked agreed.
4. Code is written only for what the designer has approved, one stage at a time (§6).
5. An integrated specification fixed in the code is marked in its comments as a variable front, which can be changed depending on the irreversible segmented boundary [spec: chaining file 34, 5 December 2026]. The code written before that date marks few of them (chaining file 34, the session's note), and the marks are to be added as the code is next touched and approved.

---

## 1. What gets written

New files in their own folder, `src/goals/priors/` [C1], run through the bridge. No change to the engine or the bridge is expected [source].

| File | Holds | Steps |
|---|---|---|
| `boundary.h` | The boundary configuration (the unit is a setting), board state numbers, folding | 1 |
| `conditions.h` | The numbered condition list, which is the generated set, nets as programmable attributes, spigot and inverse, as its own part | 2, 3 |
| `krvk.h` | The only file particular to KRvK: its configuration and net composition | 1 to 3 |
| `walk.h` | The walk back from the conditions | 4 |
| `priors.h` | The entry, the store, fetch counting, child trails | 5 |
| `between.h` | The navigation between priors: the pruned proof tree built with the move generator, its own part so another approach can take its place [confirmed 4 December 2026] | 5, 6 |
| `certify.h` | The certification check | 5 |
| `engine_runs.h` | What the goal does with priors during play, the navigation of `between.h`. Progression and use share it, so progression measures what use does | 5, 6 |
| `survey.h` | The progression pass: measuring, changes to the arrangement, reports | 4, 5 |
| `krvk.cpp` | The master goal file for progression, with its settings. In stage A a thin version that runs the checks | 1 to 5 |
| `segment.h`, `construct_truth.h`, `construct_depth.h`, `orient.h`, `measure.h`, `krvk_c.cpp` | Stage C as built (4 December 2026): the seam of C42, truth rooted construction, depth built construction, phase 2, the measures, and the master goal for stage C with its settings. `survey.h` and `engine_runs.h` are not built as files: their parts sit in these and in `between.h` | 5 |
| `krvk_use.cpp` | The master goal file for use. It loads the finished priors and carries the search between priors with its pruning, and cannot reach the check, the working distances or Syzygy [C25] | 6 |
| `check.py` | An independent check outside the engine | all |

The survey is applied agnostically of pieces, and bounds are configuration knobs [spec: survey 25]. The composition is fitted to each boundary [spec: survey 31].

---

## 2. Engine behaviour the plan relies on

All [source], tag `sf_19` with the final bridge patch.

1. The goal is not asked about the root on arrival. It is given the root when a search starts, where it can look up the prior there.
2. The goal can end a line on arrival, in the main search and at the end of a line, with its own value. What value reaching a prior is given is in step 5, under how play follows the child.
3. Removed on 30 November 2026. The child is read from the tree of the certification check.
4. The shortcuts found that leave a reply unsearched or search it less deeply can be switched off by the goal, except mate distance pruning and the ordinary cut-off of item 7.
5. The engine's own table probe is off when its probe limit is zero. The goal can still read the tables to check.
6. The engine's draw check covers the 50-move rule and repetition, and not insufficient material.
7. The search stops trying moves at a board state once one reaches the upper value it was given, and the goal cannot switch this off. Its search therefore does not give complete branches.
8. The search keeps results from one search to the next, and those that came through a prior depend on which child was the target. A goal can stop a kept result from being returned. The kept value also adjusts the evaluation, which that switch does not stop. A goal that drives its own searches can clear all of the kept results between them with the engine's own clear, the one a new game uses.
9. A goal that drives its own searches can set the depth of each. At the end of a line the engine goes on with captures and replies to check, and a goal can end a line itself on arrival there.

---

## 3. What a prior holds

| Field | Bits in KRvK | Mark |
|---|---|---|
| Its own board state number, folded, with the side to move | 16 | [C2]. How a key is written is deliberately variable [spec: survey 34] |
| d | from the certification limits that occur; none when truth rooted [spec: survey 73] | [spec: survey 32; construction 28; record reading 2] |
| Child | the bits of a row index plus a marker bit, or a class index of the generated set with its symmetry bits plus the marker (in general log2 of the orientations; KRvK: 36 classes, 3 symmetry bits, 9 bits) | [spec: survey 17, 32, 55]. A row index is one way to write it [C38] |
| Distance to the child, in plies | the bits of the largest count that occurs. The count follows from where the priors are placed, and cannot be more than the depth that prior's proof tree is certified to, which d denotes | [spec: survey 32, 56, 57]. How it is found is a choice [C39] |

An entry is its own board state number, d (not when truth rooted), the child and the distance. The code derives each size from the counts and the limits and does not fix them [spec: survey 30]. The child is smaller than the 18 bits of a full board state number wherever the rows number fewer than 262,144, which holds for KRvK, where the folded board states number 50,015 in all. The distance has no width fixed here: it takes the bits of the largest count that the arrangement of priors produces.

- **d** is the certification depth that is checked to determine the optimal move, and the optimality of the child is based on it. It is not the distance between the child and the board state, and it is not the engine's search depth. The certification check sets it, as the depth checked from that board state [spec: record reading 2; construction 28]. Optimality that requires certification outside that depth is expected, and this is what the limit denotes [spec: certification protocol, item 4]. It is tracked because a deeper check may show another choice better, which changes the child and the depth it is certified under [spec: survey 49]. Direction is not taken from d [spec: record reading 2]. The distance to the child is a different thing, and it cannot be more than the depth that the proof tree of that prior is certified to, which d denotes [spec: survey 56, 57].
- **Child:** the next prior on the line on which the defending side plays optimally, or the mate itself [spec: survey 17, 48]. It is held as a reference, to a row of a prior or to an item of the generated set, and not as a board state [spec: survey 55]. A change to the arrangement of priors can change the child of other priors [C26].
- **Distance:** the precise number of plies required to reach the child, held as a count and not as the moves [spec: survey 56, 57]. It is the depth of the proof tree that is created in play to navigate between the two priors, and it scopes the proof size between them. It replaces the condition, which an entry no longer holds. It is not d: d is the certification depth under which the child is the optimal choice, and the distance cannot be more than it [spec: survey 57]. It is not the working distance of step 4. How far apart priors sit follows from their placement, which the orientation of the priors decides under the time cost [spec: record statement 16]. How the distance is found is a choice [C39].
- **Destination:** what the child trail ends at, which is not held in an entry [spec: survey 17, 56]. For a side that can win, a mate. For a side that cannot, a forced draw with a destination, kept where it is not reached natively [spec: goals general 27]. It is found by following children to an item of the generated set.
- **Both sides** can hold priors. Each side's priors record its forced wins, forced losses are not recorded, and both sides use both [spec: record statement 18; goals general 24].

---

## 4. The six steps

### The loop

How the steps connect. Steps 1 to 3 give the conditions.

```
Conditions (mates, stalemates, exits)
   |  walk back, nearest first (distances only judge moves)
   v
MEASURE: the proof tree between priors, priors so far <-------+
   |  covered: nothing to do                                 |
   |  otherwise:                                             |
   v                                                         |
CERTIFY: every move walked to the limit d                    |
   |  lines end at a condition, a prior, or the limit        |
   |  (uncertain). No check's result is stored               |
   v                                                         |
PHASE 1: add priors until there is full coverage ------------+
   |
   v
PHASE 2: holding full coverage, re-evaluate every prior
         (move, replace, remove, add), measure, repeat

All of this is the survey's own progression, to the fixed point of its calibration.
Later goals can load the priors and progress them with other aims.
Then use: the finished priors only.
```

### Step 1. The boundary

- **General:** what irreversible moves have fixed, such as material, pawn squares and castling rights. It is the first integrated specification [spec: survey 36].
- **KRvK:** king and rook against king, no pawns, no castling rights.
- **Code:** a configuration the goal reads [spec: survey 25]. Numbering, the allowed folding and which moves leave the boundary follow from it. KRvK folds by eight symmetries [spec: survey 17].
- **Shows it works:** every number converts back to its board state, and folding and unfolding agree.

### Step 2. Conditions

- **General:** terminal mates and stalemates, and every irreversible move out of the boundary, in one numbered list [spec: survey 27, 36]. A pawn move is an exit like any other. The board state before each optimal exit is held, and a condition the rules show, such as mate, is not [spec: goals general 28].
- **KRvK:** 216 mates and 68 stalemates over every orientation. The rook capture is not generated, since the rules already decide it [spec: record statement 11]. In general, an exit needs no entry where the rules or the engine alone judge it [spec: goals general 28].
- **Code:** one list, with the index of a condition as its number [spec: survey 27].
- **Shows it works:** 216 and 68, each verified as mate or stalemate by the engine.

### Step 3. Generation and the spigot function

- **General:** generation and the spigot function are composed together, with nets as programmable attributes of the conditions, and the structure of the generation is the addressing [spec: survey 28, 35, 40]. Specific regions can be generated [spec: survey 42]. The conditions can be held off the window and fetched part-wise [spec: survey 45, 47]. What is fixed for any boundary is what a composition has to give: the numbered conditions, a spigot function and its inverse composed with the generation, and less storage than what they replace [spec: survey 27 to 29]. How the parts are composed is an integrated specification, an optimizable front fitted to each boundary, for whatever approach works best [left open; spec: survey 28, 31, 40 to 42, 67; the designer, 30 November and 2 December 2026].
- **KRvK:** a first composition, which is a placeholder under an integrated specification and not a decision [C5; spec: survey 67]. Two nets: a mate, where the defending king is attacked, and a stalemate, where it is not. A region for each net and defending king square. Within it, for each attacking king square, the rook squares from which the rook covers every square the attacking king leaves to the defending king, without standing on one of them. Everything is held in the window, said to be, and fetches are counted [spec: record statement 10].
- **Code:** the generator is its own part, so another composition can take its place. Counts for each region, found by generating it once, give the spigot function without holding the list. The inverse finds the region and confirms by the other direction.
- **Shows it works:** every number survives the round trip. The size of the generator is measured against the entries it replaces [spec: survey 29], and reported. At this scale its efficiency is left to be improved after the code implementation [spec: survey 67].

### Step 4. The walk back

- **General:** the work goes back from the conditions [spec: survey 27]. What lies past an exit is already resolved downstream [spec: survey 2; goals general 29], and the walk starts from those exits as well as from mates.
- **KRvK:** the walk for White's wins starts at the mates.
  - Layer 1 is the board states with White to move that have a move into a mate.
  - A board state with Black to move joins when every reply is already resolved.
  - The board states with a White move into it, not yet reached, form the next layer.
- **Code:** only reversible moves are stepped backward, since an irreversible one is an exit. The engine cannot step backward from an arbitrary board state, so the goal does it and confirms each step by playing it forward in the engine [C6].
- **Both sides:** the side with only the king cannot win. Its move is judged by whether it keeps the draw, which the same working data shows. Draws with no destination are left unresolved [spec: goals general 27].
- **Working data:** the layer is the distance to mate, used only to judge moves. It is not d, and it is not the distance to the child that a prior holds (survey 56), which the certification check finds. It is not stored in priors. In the example it is a table over every board state, kept apart in the ledger as scaffolding. This is the depth built mode. Truth rooted, it is the truth the priors are rooted in [spec: survey 73].
- **Shows it works:** all 21,959 folded board states with White to move are reached [spec: survey 17, 44], the longest at 31 plies (32 counting Black to move), in agreement with Syzygy.

### Certification: the protocol

This is for certification. It serves steps 5 and 6.

**As the designer states it** (review of 30 November 2026, kept close to his words; record statement 15 and EC 30 (survey goal §5) hold it closer, and are the reference)

1. Where the engine chooses a sub-optimal move, a proof tree from that board state, exhaustively covered within the d-depth limit, resolves the optimal move, with closure and certainty of optimality.
2. That proof tree also gives the proof tree for all its deviations.
3. The tree covers radially to the d-depth limit, and may or may not cover existing priors.
4. Optimality can be certified within the limit while some branches remain uncertain. Optimality that requires certification outside the limit is expected. This is what the d-depth limit denotes.
5. By expanding the limit, finding proven optimal routes within it and chaining them, the overlaid proof trees compose into an understanding of coverage.
6. Partial certifications from board states at various depths can be combined with others to give full certification.
7. Certifications can be depended on, and recorded as certifications that are proven by regenerating them.

His earlier statements on the same: EC 6 (partial certification), EC 10 (part-wise where the full tree does not fit) and EC 28 (trees regenerated from their inputs, with a catalog of inputs outside the priors' storage), all in survey goal §5, and goal work file §3 reading 1, which reads EC 24 to 26, not held. These predate the bridge and give general ideas.

Combining partial certifications into a full one (item 6) is part-wise certification. It is outside the survey and kept in §9 [spec: survey 53, 54].

**When a check is run**
- A play may be sub-optimal [item 1]. The check shows whether a better route can be certified within the limit, and if one can, that board state is not covered [C30]. In KRvK this is any move that does not keep the shortest working distance.
- Where it does not certify, the limit is expanded, up to the window [item 5; C16].
- A prior is removed or moved: the certifications that ended on it are checked again [C19, C26].
- To verify a recorded certification, and otherwise it is not repeated [goal work file §3 reading 1].

**The check** [C17]
- **General:** from the board state, every move of both sides is walked to the limit. None is skipped, including after one that works. A line ends at a condition, which is a terminal condition or an exit to an already certified downstream board state or one the rules decide, at a prior or a recorded certification, or at the limit, where it is uncertain. A recorded result, a prior's included, ends a line only where it answers for the plies the check has left, so that nothing better than what it shows can be found within them. One checked less deeply than that does not end the line, and the check walks on [C17; spec: survey 22].
- **KRvK:** mate, stalemate, the rook capture, a certified board state, or the limit.
- The engine's move generator makes the moves. Its evaluator does not enter. Its part is in play, which is what triggers a check.

**What one check gives**
- For the board state: the route shown within the limit with every reply covered, if there is one, and the branches left uncertain [items 1 and 4].
- For every board state in the tree: the same, to the depth checked from it, which is less than the depth of the whole tree [item 2; C18].
- Which existing priors the tree reached [item 3].

**Certified within the limit, and full**
- **Within the limit:** a route with every reply covered, and no better one that can be certified within the limit. Uncertain branches do not prevent it. A better one that needs more than the limit is expected [item 4], and a deeper check can revise the choice [spec: survey 49].
- It is not accepted while a better resolution within the limit exists [spec: survey 22]. In KRvK the working distances check the code: a mate of no more plies than the limit that the check missed means the check is wrong, and a shorter one that needs more does not reject the certification [C22].
- **Full:** no uncertain branch can hold a better route. Showing it by combining parts from several checks is outside the survey (§9).
- **Why there is a limit:** the storage window. Chaining priors reaches certainty beyond it, each step certified as optimal within the limit. Every prior resolves a route to mate, or to its destination, while a better one may lie past the limit. This is a deliberate architectural choice, full coverage with limited depth in place of exhaustive coverage [spec: construction 20, 21; survey 4, 9, 44; the designer, 30 November 2026].

**Part-wise certification records, outside the survey** [C19; spec: survey 81]
- The survey keeps no catalog of certified board states. Storing them forces full coverage and is Syzygy's storage limit. A board state that is not a prior is generated from the priors when needed.
- Records matter only for part-wise certification, where a board state needs several parts of several proof trees and a record lets the certification be derived again [spec: EC 28, survey goal §5]. That is a different goal that works from what the survey outputs.
- Which inputs are enough to regenerate such a certification is left open [spec: EC 28, survey goal §5]. None is built.

**d in the survey.** Each prior is made from a single check of its board state, and d is the depth checked from it. What d records where only combined parts certify a result is kept in §9.

### Step 5. Priors, arranged

The survey and the construction of priors are one pass [spec: survey 21]. All of it is the survey's own progression of priors, to the fixed point of its calibration ("Where the survey ends", at the top).

**Two ways to construct priors** [spec: survey 73; the designer's terms, 4 December 2026]. *Truth rooted:* the priors are rooted in exhaustive certainty, such as a tablebase, so the entry has no d. Coverage is complete from the start and there is no phase 1. Construction goes back to front from the conditions, as in the depth built mode: a set distance is chosen for the child metric, priors are placed that distance from the conditions, and each next set that distance further back, with the child and distance taken from the truth. The truth already holds every prior in exhaustive form, so this converts them into spaced priors [spec: survey 74]. Pruning then follows, where pruned proof trees re-derive a prior, which is the orientation logic of phase 2. In KRvK the truth is the stage B working distances, which agree with Syzygy. The truth source is itself a burden on storage, so it is fetched part-wise from outside the window as the conditions are, and in the ledger it is progression scaffolding and not carried in use. A White-to-move board state reaches a mate in an odd number of plies and a prior reaches its child in an even number, so the first distance from the conditions and the spacing are two settings [session note]. *Depth built:* no ground truth. Certainty comes from pruned proof trees to d, chaining priors back to front and raising d. Phase 1 and phase 2 below are this mode, and the rule for adding applies. The orientation logic exists in both. Where an approach decoupled from exhaustive coverage later certifies full coverage by exhaustive chaining over all priors that are not boundary board states, d is redundant for those priors, with a proof linked from outside the prior and no storage added to it [C19, open]. Stage C is calibrated for both, as a setting for the source of truth.

**What decides a prior** [spec: record statement 16]
- Resolving the search between a board state and its child is a time cost of evaluating that board state. It is part of the balance, because the matter is fitting constraints.
- What is costly to rederive depends on where the priors are placed and on the cost of bounding the search between them. What is decided is the orientation of the board state priors for the cost model.
- A prior placed well, neither at the immediate neighbour nor at the far end of a proof tree, segments the work, so the child is reached without regenerating the whole tree.
- Existing priors are evaluated for whether they would benefit from change, after full coverage is established [spec: cost model 19].

**Earlier statements that bear on it** (the construction and engine integration ones were recorded before the bridge)
- Keeping or omitting is decided by the cost to derive the certainty (construction 34).
- For speed, distance is the proof size between two points of resolution, and not a count of moves (construction 37).
- The fewest board states that close the gap are added (construction 33).
- Reachable as a proof tree does not mean the engine resolves it at an effective speed (construction 38).
- Removal always costs. What is not difficult to derive is removed and what is difficult is kept (engine integration 13).
- A prior is judged relative to the others (goals general 19, 20).

**Constraints, and what is minimized** [agreed: record statement 14; spec: cost model 19]
- Full coverage and a time allowance for each board state are held. Storage is minimized.
- Cost is a measurement between speed, storage and coverage, and is not one number [spec: survey 61; cost model 18, 19]. Storage: what entering a board state into the priors costs. Proof tree: what resolving optimal pathing to the child requires. Speed: the time to resolve that proof tree between priors in play. Coverage: what is lost if a change of orientation leaves full coverage out of reach of the priors alone. How each is measured in the code is C23.

**How play follows the child, and a deviation** [spec: record statement 17; survey 17, 32, 33, 48]
- The child informs the next prior. Reaching it, the next child is that prior's child. This is progression along the child line, and it needs no board state number held in a prior [spec: record statement 17, revised 1 December 2026].
- The child line is the one on which the defending side plays optimally. A deviation departs from it, and resolves in fewer moves than the child to a prior already resolved that fulfills it [spec: survey 48]. It has left the child line, so it need not lead where that line leads. From the prior it reaches, that prior's child is followed, toward that prior's destination.
- Where the opponent plays sub-optimally, the search for the child enumerates what follows from the move chosen [spec: survey 48].
- **Code** [confirmed 4 December 2026, replacing C27]: a board state is measured by the pruned proof tree between priors, built with the engine's move generator and with no engine search and no evaluation, as the certification check is. Lines end at a prior, which carries its child and distance, at a mate, or at a draw. It goes no deeper than the largest distance among the priors, is scoped by the distance and d of the priors, and takes the optimal route by plies. No target is held and nothing is scored by an engine's count. Draws with no destination are left unresolved and held for integrated specification [spec: goals general 27]. Nothing is stored for this and d is not used.
- **Which prior is taken** [C31, resolved 4 December 2026]. Where several priors resolve optimally in the pruned proof tree, they are equally viable and any may be taken, since tied optimal routes all resolve under the same d [spec: survey 65, 71]. No rule is built to choose, and the two rules once held are not built as a setting. In progression speed is not the concern, so the full pruned tree can be enumerated, every optimal route seen, and one child chosen among them, with the distance to the one chosen [C39]. The code needs some fixed order among equals so that runs repeat. That is an implementation detail and replaceable.
- Measuring shows where a board state is not covered [C29, C30], and the arrangement of priors is what answers it.
- **The distance** [spec: survey 56, 57]. The child bounds the search, and the distance to it scopes the proof size between the two, so the understanding between priors is in the entry. The chaining of priors through children carries the route to its end, so no stored reference back to the mate or exit is needed. The depth of the search between priors is variable and depends on the board state and the distance to its child prior. From a board state in a gap, the proof tree is built until the path resolves and the optimal routing is understood [spec: survey 62]. It needs no more depth than the largest distance among the priors, provided full coverage is certified, and the route it finds covers that board state, the prior reached and its child, and play continues along it [spec: survey 63]. The tree may cover several priors, so it is pruned for optimality as in EC 10 and EC 30 (survey goal §5), and where no prior resolves under optimality the board state is not denoted a draw and is treated as one [spec: survey 64; C41]. How the pruning is carried out in use is left open (§8).
- From a board state that is not yet on a child trail, it takes up a prior that its proof tree resolves to optimally [C28, C31; bridge file, statement 13].
- A step backward does not progress along the child line, so measuring along child trails catches it. Each board state is measured both as a fresh start and as reached along child trails, including after the defending side departs from one [C29]. With search results dumped after each move, what differs along a trail is the child being followed.

**Baseline.** Dropped on 4 December 2026 [spec: survey 77; C36 replaced]. The survey does not depend on the engine's native moves, so no baseline of the engine at time t is measured in it, and statement 1 was stated prematurely. Where play meets a board state that the priors and pruned trees do not resolve, any move that they show does not lose is played, as survey 66 says. That is play and not survey.

**The two ways the engine is run**
- **Play, the navigation between priors** [spec: survey 33, 51, 60, 62 to 64; confirmed 4 December 2026]. It is the pruned proof tree between priors, built with the move generator, and not an engine search. No measure of what to try first is hard-coded. The depth is not fixed. It depends on the board state and the distance to its child prior, and from a gap the proof tree is built until the path resolves, no deeper than the largest distance among the priors [spec: survey 62, 63]. A prior reached ends the line [spec: bridge file, statement 11]. A line is not to rest on the depth limit, and where one does, full coverage is not certified [spec: survey 63; C41]. The engine's search, its switches for shortcuts and the set depth of 4 plies agreed earlier belonged to an engine search and are not used by this measure. The depth is a setting that follows the distance or is fixed (survey 70; §5). The engine's own search does not appear in the survey [spec: survey 77]. Any other approach is an integrated specification, held in its own part [left open].
- **What the depth of the search bears on:** a prior's distance to its child is the depth that reaching the child takes in play [spec: survey 57], and the depth of the search follows it [spec: survey 62]. How far apart priors sit therefore bears on what the search between them costs, which is how the placement of priors is decided. Measuring shows it.
- **Search results** [spec: survey 50]. In use, the results of a search are dumped after each move and not kept to speed later work. The storage goes to the frontier of certainty, and the work is done again. The navigation clears what it visited between board states, and measuring in step 5 does the same. The child being followed is a prior's child and not a search result. What progression keeps about the search between priors, to compute orientation, is variable. The first build keeps, for each board state, the searched positions and the priors reached (phase 1, step 1).
- **Certification check:** the protocol above, to a limit of up to the window of W plies. It uses the engine's move generator and not its search [C17].

Each board state is judged on its own, from a count of zero, with nothing carried over from another board state's judgement [spec: survey 19]. It is the anchor point of its own calculation, with no consideration to upstream, as if no prior informed its start, so that optimality is found by the proof tree (the designer, 4 December 2026). It is judged in the representative's orientation with the move unfolded [spec: survey 17]. A check starts from a count of zero.

**The rule for adding.** Every prior undergoes its own depth certification before it is added [spec: bridge file, statement 11; the designer, review of 30 November 2026]. Without a check covering that board state's own proof tree there is no prior and no d. That tree may be a branch of a larger check, to the depth checked from that board state [C18]. In the depth built mode no child, d or distance is taken from the working distances or from play. Truth rooted, a prior is not added to reach coverage, which is complete, and the child and distance come from the truth [spec: survey 73].

**What every prior satisfies**
- Its child is on the line of best defence in the tree that certifies it, d is the depth checked from it, and the distance is the number of plies required to reach the child [spec: survey 32, 48, 56, 57].
- A deviation resolves in fewer moves than the child, to a prior already certified that fulfills it, which need not lie on the child line it left [spec: survey 48], or to a board state the engine is certified to play correctly without one [spec: survey 1; goals general 7; confirmed by the designer, 30 November 2026].
- Its move is not accepted while a better resolution within the limit exists [spec: survey 22]. One that needs certification outside the limit is expected [spec: certification protocol, item 4].
- Of equal choices one is kept, and d is recorded so it can be rechecked [spec: survey 15, 49].

**Covered** [spec: survey 62]. A board state is covered when the priors and the navigation between them resolve it, shown by the play process of survey 85 [C30]: it is a prior, or it lies in a gap between priors and the proof tree built from it resolves the path to a certified child. That is bounded by the distance to the child, or by the irreversible segmented boundary. The route is the optimal one within the limit the run certifies to, up to the window [spec: survey 22]. A board state whose pruned tree has no prior that resolves under optimality is not denoted a draw, and is treated as one [spec: survey 64; C41], met in play by any non-losing move, and a repeated state draws [spec: survey 66]. The bound of survey 63 holds only where full coverage is certified, so measuring also checks, for every board state in the resolvable region that is not a prior, that its proof tree resolves within the largest distance among the priors, and where it does not, coverage is not certified [C41]. For the side that cannot win, it is covered when the draw it holds is kept. In KRvK a move that keeps the shortest working distance needs no check to be counted, and any other is judged by the certification check [C30]. Full coverage within the allowance means that every board state in the region the survey can resolve is covered and that the searched positions each took are within the allowance. The allowance is judged against what a search took and does not cap it [agreed].

**Phase 1, full coverage (depth built mode). Layers nearest first**
The gaps are certified back to front [spec: survey 83]. Before a prior is placed further upstream, every board state in the gaps between the priors nearest the conditions is certified, since a gap that slips through upstream rests on gaps that could have been caught earlier. Where a gap holds an optimal line that no chain informs, the gap is not covered and a prior is added there. In truth rooted mode this is a check of the truth source. What needs more than the window stays in the frontier and is reported [spec: survey 72].
1. **Measure.** Play each board state, for the side to move, with the current priors, by the process of survey 85 [C30], and compare coverage with what it was before the change. For the winning side, a slower move counts against coverage only where a better route can be certified within the limit [spec: survey 4, 22, 44]. A better route that needs more than the limit is expected, and is reported. Record whether it is covered, the searched positions, and the priors its search reached.
2. **Certify.** The certification check certifies the entries of the candidates and of the existing priors, their d and their distance, expanding the limit up to the window [C16]. Its result is not stored. Where an entry does not certify within the window, board states further down are checked first, and then it is run again [C8]. Whether a board state is covered is not decided here. It is decided by the play of step 1 run on the arrangement as it stands, finished or not, so that every change is tested by play, and coverage is certified as progressed only when that play shows it [C30; spec: survey 85].
3. **Candidates.** The first candidates are placed by the set spacing along each branch of optimal lines, walking back from the conditions and the priors. Spacing is a starting orientation: a prior that violates it is a candidate wherever the measure shows an optimal line that the chains do not inform, and a whole branch may have to be enumerated to find it [spec: survey 76]. Board states throughout the tree are candidates, not only the one that failed. Each is certified by its own branch [C18, C21].
4. **Add.** Of the candidates tried, add the one that brings the most board states to covered for each added bit [C24]. As built, the priors that must exist are placed layer by layer instead, and adding one at a time by this rule is not built (C46, C49).
5. **Follow through.** Derive affected children and distances again, check again the certifications that leaned on what changed, through the whole chain upstream, and measure again the board states the change touches [C11, C26; spec: survey 75].
6. **Repeat** until every board state that certifies within the window is covered, or adding the prior would break the storage window or the allowance. What is left is recorded, in two kinds: board states that cannot be certified within the window (the frontier, survey 72) and board states left by a limit that was reached [C10].

**Phase 1 as built (depth built mode, 4 December 2026)** [spec: survey 76, 83, 86; C44 to C48, the session's choices below]. The priors that must exist are those that inform the deviations the pruned proof tree cannot reach from where it starts, and the code finds them in this way, which is stated in general and holds for any segment given to the workflow.
- The pruned proof tree to the window is run over the board states of the segment with the priors as its leaves, so every board state has a value to the window or none.
- Take a board state of the side holding the priors and a move of it whose replies are all resolved at the full window. The route that move gives is worked out from those full-window values. If it is better than the board state's own value, a better route is hidden: some reply is resolved at the full window but not within the two plies less that the tree has left to see it from here. The priors that must exist are the priors at those replies.
- The same is applied to a board state of the other side that the tree leaves unresolved, or resolves too high, though all its replies are resolved at the full window.
- Each round takes the lowest layer of hidden routes only, and the tree is run again. Spacing seeds are placed in each round only on board states whose values lie at or below that layer, where they are settled, so a spaced prior is never given a route that a lower layer is about to improve. Nothing is placed for a spacing's sake above it.
- After each round the entries already placed are made true again to the window (an entry is a claim, and it is only as good as the entries beneath it, C48). The rounds stop when no route is hidden and nothing is left to place.
- Covered, without a truth source: the board state is resolved by the tree and no route is hidden from it. The truth source of a segment judges the result and is not used to build it.
- What the spacing does here: it decides how many priors are placed beyond those that must exist. A spacing counted in moves of the side holding the priors spans twice as many plies, so a window shorter than that cannot hold a spaced prior, and a spacing past it gives the same arrangement as the largest the window allows. The window decides the largest distance of an entry.
- *The session's reasoning, offered for the designer's judgement and not yet a statement:* where every board state of the segment is resolved and none has a hidden route, the value of each is the best that can be had from it, by induction on the plies to the end of the line: a better route would need a reply resolved at a lower value, which the induction supplies, and the test shows it is seen at the full window. A won board state left unresolved within the window stays in the frontier (survey 72), and nothing is claimed for what lies beyond it. This is why a segment such as KRvK, covered without a gap, shows no deviation from the truth source [spec: survey 86].
- *Cost the session notes:* the construction as built sweeps all the board states of the segment in each round (working memory in proportion to the segment times the window). It is working data and is not stored, and it belongs in the ledger as progression scaffolding. For a segment too large to sweep, how the same placement is found part-wise is open (§8 item 21).

**Phase 2, orientation (both modes). Full coverage is held** [spec: cost model 19]
1. For every prior, the existing ones as much as the new, try moving it, replacing it or removing it, and try additions.
2. A change is kept only if full coverage holds within the allowance, and it takes fewer bits, or the same bits with fewer searched positions [C24].
3. Follow through as in phase 1.
4. Where a deeper check shows a better choice, the child and the depth it is certified under are revised [spec: survey 49; construction 26].
5. Repeat until no change is kept. Each kept change alters what the other priors are worth, so all are open to trial again.

**Phase 2 as built (4 December 2026)** [C47, C49]. Removal only: a prior is tried in turn, lowest value first, and taken out. The priors that pointed at it are pointed at its child, with the two distances added, only where the result stays within the depth of play. The change is kept only if no board state that was covered before is uncovered after and the bits are fewer. The set measured again is found on demand: the board states from which the prior is reached by the step back within the window plus two plies (two more, since the test for a hidden route reads the full-window values of replies), which is a superset in the sense of C26. Covered for this test is the play reaching the truth (truth rooted), or resolved with no hidden route (depth built). A cap on the tries per pass is a setting (0 for none, the default as finished; 3,000 in the first run). The table is kept as an incremental one: the value table applies a removal to the board states it changes, layer by layer, and can undo or redo it, so a try costs the board states it touches and not a sweep of the segment. It was checked to make the same decisions as the sweeping version (truth rooted, spacing 2: 40,170 tries, 2,945 removed, 358 s against 2.7 s). Moving, replacing for cost and adding as phase 2 operations are not built. Agreed on 4 December 2026 [C49]: adding to restore coverage and replacing to restore optimality are redundant where the priors that must exist are placed in phase 1, and phase 2 stays as the move toward a cost point. Moving and replacing for cost are built only if a configuration shows that removal leaves cost behind.

**Shows it works:** every board state that certifies within the window is covered or is reported, what needs certification outside the window is reported as such, and every child trail ends at its destination, a mate or an exit from the generated set.

### The configuration space and its selection [spec: survey 87; agreed 4 December 2026]

With the priors that must exist kept whatever the spacing, a run is a point in a space of configurations, and the rest of stage C is understanding the emergent options that make a viable solution and the cost of each.
- **Settings that vary:** the mode (truth rooted or depth built), the window, the spacing (and, truth rooted, the first distance from the conditions), the largest distance of an entry (the d-depth), the allowance that stands for t, and the tries of phase 2. Each configuration has its own t constraints.
- **What each run reports:** bits from the counts, the count of board states a play resolves (the difficulty, reproducible) and the time (emergent from it, the machine and its condition), coverage, and what phase 2 changed [spec: survey 61, 84; C12, C23]. Cost is not one number, and a configuration is compared with another on the cost model, never confirmed best absolutely [spec: survey 80].
- **Selection:** either several configurations are generated and compared, or constraints are set (a storage window, an allowance, a coverage held) so that the configuration sought emerges from set parameters where it can be configured, and the closest configuration possible is presented where it cannot [spec: survey 87].
- **Composition with the other fronts (5 December 2026):** these settings are one row of a chain of integrated specifications, with the boundary and its metric conditions, the generator's coverage of exits, what the generator carries for an exit, off-host storage and the symmetry choice, each of which changes what the next can reach and so the frontier that emerges. The chain is set out in `boundary_board_states_f_p_survey_segment_chaining.md` (§4, "How the integrated specifications compose here"), as the session's list for the designer's correction. Syzygy is one composition, and the program varies the configuration of the priors to see whether the frontier changes [spec: chaining file 31].
- **Built:** every one of those settings exists, and a run reports its point. They are macros at build time, so each configuration is a separate build.
- **Not built, and next [C49]:** the settings read at run time, a sweep over configurations that reports each point, a target given as constraints with the closest configuration presented, removal run without the cap on its tries, and the time reported against the machine and its condition.

### Progression and use

Two fronts with different costs and tolerances [spec: cost model 12, 17; goals general 26; survey 38, 46].

| | Progression of a prior | Using a prior for play |
|---|---|---|
| Purpose | Find, certify and arrange priors | Make move decisions with the finished priors |
| Direction | Back to front from the conditions | From the board state one is in |
| Work | Checks, trying placements, measuring | The engine searching between the board state and the child, with its results dumped after each move |
| Time | May be long, within what is allowed for progressing | Each evaluation fits its allowance |
| Storage | Generated and fetched part-wise, so dependencies need not all fit | The priors needed now. Downstream ones are fetched when play crosses. No search results are kept |
| Goal | Changes constantly | One arrangement, an understood fixed depth and a compatible engine |

- Progression is paid so that use fits its constraints. The allowance is a constraint of use, and progression arranges the priors until use meets it.
- The measuring in step 5 runs the engine as use would. Its time is a progression cost.
- The two costs are reported separately.
- The survey's loop is progression for its own calibration. A later goal progressing the same priors for another calibration is progression too, and is not part of the survey [spec: survey 53].

### Step 6. Use

- **General:** what play needs is fetched. Downstream priors need not be in the window. This is a different front from progression [spec: survey 38, 46; goals general 29].
- **KRvK:** nothing downstream to fetch.
- **Code:** its own goal file with only the finished priors, the generation and spigot needed to fetch them, the search between priors, and the engine [C25]. It certifies nothing for the arrangement and tries no placement. The move comes from the pruned proof tree between priors, with a depth that follows the distance, and where no prior resolves under optimality any non-losing move is played and a repeated state draws [spec: survey 62 to 64, 66]. It is run from every board state, clearing search results after each move.
- **Another machine** [spec: cost model 20; goals general 30, 31; survey 12]: t is coupled with the machine. Priors are tested again on the machine that hosts the engine, and may be adjusted for optimality there, which is phase 2 run on that machine. The settings and machine are recorded with each result. A certification walks every move, so more speed does not undo it. The depth setting is a knob there as well. Coverage within the allowance is confirmed again.
- **Shows it works:** use cost (searched positions, fetches, bytes) reported apart from build cost. Whether its moves were optimal is judged afterwards, outside it.

---

## 5. Runs, settings and report

| Setting | Values | Mark |
|---|---|---|
| Window W | 2, 4, 6, 8 plies | [spec: construction 20] |
| Spacing to the child | 2, 3 and 5 moves of the side holding the priors (4, 6 and 10 plies), and the first distance from the conditions | [spec: survey 74, 76]. Test values. A starting orientation, not a rule |
| Depth of the navigation between priors | Follows the stored distance to the child in the first build. A fixed distance between children is the alternative: it drops the distance from the entry, d stays with the prior, and it excludes resolving a deviation into another prior by the variance in distance. Not excluded in principle, and taken from a setting that can be either | [spec: survey 51, 62, 70]. Confirmed 4 December 2026. The 4 plies agreed earlier belonged to an engine search |
| Time t and allowance | t is the time given to each board state, emergent or capped, and places the priors. The allowance is the repeatable count of searched positions that stands for t in progression: 1,000, 10,000, 100,000, judged against what a search took. A test on the machine that hosts use converts between them | Test values [C12; spec: survey 78] |
| First run | W=4, depth following the distance, allowance 10,000 | [C13] |
| Limit for judging coverage | the limit the run certifies to, up to the window | [C30] |
| Mode | truth rooted (a truth source supplies the child and distance; scaffolding, not stored) or depth built (no truth source; d carried in the entry) | [spec: survey 73]. A setting of one goal [C43] |
| Phase 2 tries | The priors tried per pass, and the passes. 0 for no cap (the default); 3,000 in the first run | [C47, C49] |
| Configuration selection | A target shape of the cost model (most bits, most nodes per play on average, most in the largest play), the points that fit, and the closest presented where none does | [spec: survey 87]. Built as presenting, not choosing [C50] |

The report for each run:
- Priors, bytes against Syzygy, and generator size against what it replaces.
- Searched positions and fetches, for progression and for use, kept apart.
- For each board state of either side, whether it is covered and the searched positions it needs.
- Changes tried and kept in each phase, and board states left uncovered.
- Coverage, priors and searched positions.
- Bytes of an entry and of the priors, from the counts, with the child and distance fields, and the largest distance that occurs [C38, C39].
- What phase 2 changed in bytes, searched positions and certified depth.
- Checks run, certifications within the limit and full, and what was left uncertain.
- Each deviation: board state number, move, thrown away or slower, distance before and after [spec: survey 18].
- Slower moves whose better route needs more than the limit, listed apart from what counts against coverage.
- The ledger of every part, in bits, with where the example keeps it, where the approach puts it, and how it grows [spec: survey 68].
- Once for the run: t, the depth setting, settings, build, and the machine's specifications and condition [spec: survey 12, 84].

Priors and the measurements are saved after each pass, so that a run can resume and later goals can load them [C15]. A survey can also load a prior to start from [spec: survey 59]. How it enters the loop is left open (§8).

---

## 6. Stages, and what the designer runs

Each stage stops for the designer.

| Stage | Covers | Expected | Waits on |
|---|---|---|---|
| A | Steps 1 to 3 | 216 and 68, every number round-trips, generator size | Done, 2 December 2026 (below) |
| B | Step 4, the certification check | 21,959 reached, agreement with Syzygy, a recorded certification reproduced by regenerating it, checks per second, and a ledger of every part in or outside the window [spec: survey 68] | Done, 2 December 2026 (below) |
| C | Step 5 phase 1 and phase 2, short mates first as a trial, then all | Coverage by layer for both sides, priors and where they sit, the frontier counted apart, bytes of an entry from the counts, in both modes | Approved 4 December 2026. Built, run and checked, 5 December 2026 (below). Not built: loading a prior into a survey (survey 59), moving and replacing for cost, a derived condition beyond its hook |
| A to C composed | Stages A, B and C in one goal, in sequence | Each stage's result PASS in one output, and the three independent checks agree on it [C51] | Done, 5 December 2026 (below) |
| D | Step 6, the runs of §5, and the test on the hosting machine | Use cost against progression cost | Stage C, C25 |

**Stage A, built and run (2 December 2026).** `boundary.h`, `conditions.h`, `krvk.h`, a thin `krvk.cpp` and `check.py`, with a README, as `survey_stage_a.zip`. It holds no priors and starts no search. The generator and spigot are a demonstration of principle and not a requirement of the code, marked so in each file [spec: survey 67]. The unit (rook, queen, bishop or knight) is configuration, KRvK is the stage and the others serve the scaling rows. The output on the designer's machine and in the session was identical, and `check.py`, which shares no code with the goal files, agreed on all 65 figures: 399,112 legal board states and 50,015 folded (21,959 White to move, 28,056 Black to move); 36 conditions folded (27 mates, 9 stalemates), and 216 mates and 68 stalemates over every orientation, by the engine's rules, python-chess and the generator; the spigot function and its inverse without failure at every stored depth.

The goal prints a ledger: each part in bits, where the example keeps it and where the approach puts it. For KRvK, the full list is 648 bits and the configuration 10, 80 and 112 bits at depths 1, 2 and 3, with 130, 13 and 1 net resolutions to find one answer (930 with nothing stored). The numbering's king-pair table is 5,544 bits, more than the whole list, the same for all four boundaries, and it can be computed and not held (C2, replaceable). Across the four boundaries the depth 2 configuration stays between 60 and 140 bits while the list goes from 90 to 2,790, and depth 3 grows with the list (1,035 bits for KQvK). Four small points are a shape and not a scaling law.

**Stage B, built and run (2 December 2026).** `walk.h`, `certify.h`, `krvk_b.cpp` and `check_b.py`, with a README, as `survey_stage_b.zip`. Stage A's files are unchanged. It holds no priors and starts no search. The walk back starts from the 27 mates and confirms each of 524,335 steps back by the engine's own moves, reaching 21,959 board states with White to move and 25,260 with Black to move, the longest 31 and 32 plies. The check walks every move of both sides to the window, deepening from 1, and certified 189, 776, 1,260, 1,498 and 2,105 board states at windows 2, 4, 6, 8 and 10: exactly those whose working distance is within the window, with that distance and a first move one layer nearer, none missed or wrong. One that needs more plies than the window stays uncertain and is not counted wrong [C22]. With the placeholder catalog the answers were the same as with none, and window 6 took 0.3 s instead of 352 s. A sample of records and of the checks that began them was run again from their inputs and reproduced. The window is a setting (`STAGE_B_WINDOWS`); the run with no catalog is capped at 4 because it grows about thirteen times for each two plies. The output on the designer's machine and in the session was identical apart from time. His run found no table files, so the working distances were compared with Syzygy in the session, and again with the designer's own KRvK files. `check_b.py`, which shares no code with the goal files and takes distances from the tables, agreed on the layers, totals and certified counts for both outputs. Of six deliberately broken copies four failed, and two (a failed record answering one ply too widely, an exact record answering beyond the plies left) gave the same results, which is not a proof that they are harmless. Ledger [spec: survey 68]: the working distances are 283,314 bits (47,219 board states, 6 bits each), scaffolding of this boundary and not the approach's storage; the placeholder catalog, a record for every board state met, is 1,274,585 bits at the largest window, more than any other part of the example, which is a reason for C19 to stay open; the largest check tree held 11,342 board states, transient; the walk took 0.1 s. *Added 4 December 2026 [spec: survey 81]: the catalog in this stage serves part-wise certification, a different goal outside the survey, and is not carried into stage C. It was taken out of this stage's code on 4 December 2026 (revision 3 in `survey_stage_b.zip`): the check and its results at windows 2 and 4 are unchanged (189 and 776 certified on the rook, same node counts), the default windows are 2 and 4 because each check now stands alone, and windows 6 to 10 are out of reach at this size. The run time of a progression is not a concern of the survey, and the time that matters is t in play [spec: survey 81, 78].*

**Stage C, built, run and checked (5 December 2026).** `segment.h`, `priors.h`, `between.h`, `construct_truth.h`, `construct_depth.h`, `orient.h`, `measure.h`, `krvk_c.cpp` and `check_c.py`, with stage A and B files unchanged, a README, the output of the full sweep, a selection demonstration and the priors that demonstration saved, as `survey_stage_c.zip`. Everything particular to one segment sits behind `segment.h` [C42], including a hook for a derived condition for boundary board states (survey 79), built as a hook only because KRvK has none. Both modes run in one goal [C43]. KRvK with the rook is the example. The settings are read when the goal runs: the modes, the spacings, the windows, the tries and passes of phase 2, the allowance, the sample, a folder to save each point's priors in, and a target shape [C49, C50]. For each mode, spacing and window the goal reports the priors, the bits of an entry from the counts, the coverage, the priors judged against the working distances, the board states a play resolves, the changes phase 2 tried and kept, and a ledger that includes the machine (processor, threads, memory, load). The working distances, which agree with Syzygy, judge the result in both modes and build only the truth rooted one. The debug output of the first versions is taken out.
- *Result.* The sweep (modes truth and depth, spacings 1, 2, 3 and 5, windows 4, 6 and 8 for depth) is 16 points. It passes with no failures and agrees with Syzygy. At every point, before and after phase 2, all 47,219 won board states are covered, none resolves slower than the working distance, none faster (impossible), none is unresolved, and no prior has a wrong value or child. The depth built mode used no truth source in construction, at windows 4, 6 and 8.
- *Cost points (KRvK example), after phase 2 with no cap.* Bits of an entry 33 to 34 truth rooted and 36 to 38 depth built.

| Mode | Spacing | Window | Priors | Bits of entries | Nodes per play, average |
|---|---|---|---|---|---|
| Truth rooted | 1 | | 21,880 | 743,920 | 29 |
| Truth rooted | 2 | | 12,405 | 421,770 | 511 |
| Truth rooted | 3 | | 7,926 | 261,558 | 8,185 |
| Truth rooted | 5 | | 4,233 | 143,922 | 249,603 |
| Depth built | 1 | 4 | 12,308 | 455,396 | 502 |
| Depth built | 2 | 4 | 13,078 | 483,886 | 452 |
| Depth built | 3 and 5 | 4 | 13,249 | 490,213 | 437 |
| Depth built | 1, 2, 3, 5 | 6 | 8,440, 7,697, 8,434, 8,715 | 312,280, 277,092, 312,058, 322,455 | 7,461, 8,352, 7,813, 7,225 |
| Depth built | 1, 2, 3, 5 | 8 | 6,533, 4,762, 5,717, 6,246 | 248,254, 180,956, 217,246, 237,348 | 54,594, 68,419, 61,902, 59,441 |

The working distances are 283,314 bits, scaffolding of this segment and not the approach's storage. Several configurations now cost fewer bits than that table, the truth rooted spacings 3 and 5, the depth built window 6 at spacing 2 and window 8 at every spacing, and each pays for it in plays that resolve thousands to hundreds of thousands of board states. The window is a strong lever: window 8 gives 181,000 to 248,000 bits and 54,000 to 68,000 nodes per play, window 4 about 455,000 to 490,000 bits and 440 to 500. Phase 2 without the cap removes much more than with 3,000 tries (truth rooted spacing 2: 491,946 to 421,770 bits; depth built window 4 spacing 1: 772,274 to 455,396). With a target of at most 300,000 bits and 1,000 nodes per play on average no point fit, and the three closest were presented; with a target of 330,000 bits and 10,000 nodes per play, three of four points fit (truth spacing 3, depth window 6 at spacings 2 and 3). One segment does not show how any of this scales.
- *What the first versions showed.* Spacing alone left board states unresolved or slower, which is what survey 76 and 83 say. The first depth built version placed spaced priors over all layers at once and found priors only where the tree already resolved a line, and at window 4 and spacing 2 it left 36,822 board states unresolved and then 27,985 resolved slower than the working distance, none of which the window could see. Making the entries true again exposed that an entry is a claim (C48). Placing the priors that must exist, lowest layer of hidden routes first, removed all of it [spec: survey 86].
- *The check.* `check_c.py` shares no code with the goal files. It reads the saved priors as board states and takes every distance from the Syzygy files through python-chess. For each file it checks that every prior is a won board state with White to move, that the header's count is the file's, that a condition child is a checkmate and a prior child is in the file, that the chain of distances to a condition is the Syzygy distance, that the child is reached on a line of best play in the plies stored, that the bits of an entry and of the file worked out again from the counts equal the goal's lines, that a pruned proof tree written in the check resolves a sample of won board states to the Syzygy distance, and that the goal printed PASS with no slower, unresolved or impossible. It passed on the 32 files of the sweep and the 8 of the demonstration. Four deliberately broken copies (a distance changed, a printed bit count changed, the PASS replaced, a prior line removed) each failed.
- *A finding in the depth built mode, judged no issue by the designer (item 24, 5 December 2026).* The chain value of every prior equals the Syzygy distance, and the child of every prior sits at the Syzygy distance less the plies stored, so no entry resolves slower than the truth. In some entries the child named is not on a line of best play from its prior in the sense that each move of the line takes one ply off the distance: of 1,920 entries sampled across the 32 files, 34 depth built ones and no truth rooted one. The line is the one the window's table finds. The check allowed every equally optimal move and reply, so a choice among tied optimal moves is not what produces these. In the cases examined, a line needs at least one move of the side holding the priors that does not take a ply off the distance and at least one reply that is not the best, and the two offset, so the child is reached in the same plies at the same distance. The designer's judgement is that this is expected, since the child chosen is equally optimal in plies to the mate, and that Syzygy stores one move of several that are optimal. The choice of line among equals follows the engine's move order (C31) and is variable. The build is unchanged.
- *Not built:* loading a prior into a survey (survey 59, left open), moving and replacing for cost (built only if a configuration showed removal leaving cost behind, and none did here), a derived condition beyond its hook. KRvKR was run afterwards as a second segment (C52). A save folder must exist before the goal is run; the goal reports `save failed` where it does not.

**The stages composed (5 December 2026) [C51].** `krvk_survey.cpp` runs stage A, then stage B, then stage C, once each, in one goal. The three stage files are included as they stand, each in a namespace of its own with its own goal entry switched off, so no stage's code was changed (checked: byte for byte the same as the delivered stages). `check_survey.py` runs the three independent checks (`check.py`, `check_b.py`, `check_c.py`) on the one output and requires the goal's own `result PASS` of each stage. In the session the composed goal took 3.5 minutes at the defaults, printed PASS for each stage (stage A: 59,136 numbers, 27 conditions; stage B: 21,959 White-to-move board states reached, agreement with Syzygy; stage C: 16 saved files, all 47,219 won board states covered, none slower, unresolved or impossible), and `check_survey.py` passed. The package builds and runs from a clean unpack. It is packaged as `survey_composed.zip` with a README, the stage C README and the composed run's output.

*What the composition is not.* Stage B's certification check runs as it stands, with no priors, and stage C does not call it: stage C builds and judges its priors with its own code, against the working distances and Syzygy. So the priors are not certified by stage B's check, and no stage is run again with what another produced. The designer chose this on 5 December 2026, reasoning that stage C's back-to-front construction, each iteration covering its whole iteration space, may already do what a further loop of the check against the priors would do, and that nothing so far shows that loop to be required; it would be considered if another segment shows it to be (item 25). On KRvK, the priors agree with Syzygy at every won board state, which is the judgement available here and not a proof for other segments.

**A second segment, KRvKR, and the chaining of segments (5 December 2026) [C52].** The survey was applied to KRvKR in depth built mode with no KRvKR tablebase (`krvkr_survey.zip`), by a new `segment.h` and `krvkr_c.cpp` behind the seam of C42, with the workflow headers unchanged. What was found, and the points where the code chose because the survey had not decided, are in `boundary_board_states_f_p_survey_segment_chaining.md` (§2 for the run, §3 for the gap). The code's choices are dated placeholders awaiting the designer, and none is a decision: the priors held for White's wins with Black's as the colour mirror (valid where both sides have the same pieces, and appropriate by his statement 1 of the chaining file, to be stated when priors are presented); the conditions enumerated and not generated; an exit numbered by the downstream board state it enters; the value taken as the plies to the first exit; the downstream resolved from the priors built for it in the same process; and no phase 2, since the step back is not built for this segment. The run is the null metric case only (chaining file, statements 19 and 20). Compared on 5 December 2026 with the KRvKR Syzygy tables on every board state (the window 6 and spacing 2 file): no wrong resolution and no missed forced win, the unresolved board states being draws and the colour mirror (empirical record §4, reading 8). The designer judges that no second phase is needed for this segment, to be left unless another segment needs it. The designer states that the gap is the chaining of segmented dependency units, in which the generator produces the exits of a boundary (terminal, capture, metric), and that what the generator carries forward for each exit, where it is held and who does the work and when is an explicit open variable front of integrated specification, balanced under the cost model (chaining file, statements 8 to 31). It is the same kind of front as the configuration of stage C above: a choice among coverage, speed and storage whose configuration changes the frontier that can be reached. Nothing is built for the chaining and no stage is approved for it. The designer's scope for stage D, once approved, is stated in the chaining file (statement 32): the general agnostic approach applied to any boundary, with the metric conditions and the generator's open front chosen per boundary. As of 5 December 2026 the code does not explicitly consider hosting the generator or the information about exits off the storage window, and no example hosts anything off storage, since none of the code references and operates on off-host storage. That is the present state, to be revised when it is coded, and it leaves that front open. The program this serves is stated in goals general 33: a systematic test of compositions of integrated specifications, whose viability can depend on the machine through t, and not a claim that any composition will beat Syzygy.

**Generalization to other segments, to be considered [spec: survey 69].** The aim is that any irreversible segmented boundary can be given to the same workflow. Stages A and B demonstrate the specified process on KRvK, and the parts below are where KRvK's shape sits in the code. They are modular and replaceable. Several are in the workflow files and not only the boundary files, so those will change too. What separates a segment's parts from the workflow's was decided on 4 December 2026 as an implementation choice, replaceable [C42]: from stage C on, the survey code reaches the parts listed below only through named functions, each marked as particular to one segment. Moving to another segment replaces those functions and no workflow code.
- `boundary.h`: the board state as three squares and a side, the numbering by king pairs, the legality test, and folding by the eight board symmetries (which do not hold with pawns or castling).
- `conditions.h`, `krvk.h`: the generator's structure (netted king, other king, unit) and the nets.
- `walk.h`: the step back for exactly these three piece kinds, the board written out for the engine, no uncaptures, no irreversible exits.
- `certify.h`: the board state number from three pieces, the taken unit and the stalemate as draws, and one side only able to win.
- `krvk_b.cpp`: the KRvK constants and names.
- A fault in the stage B test logic, found by that run and corrected (revision 2, 2 December 2026): a drawn board state with White to move has no working distance and was read as within the window. KRvK has none, so its results stood. With a bishop it gave 24,178 missed and a failure; after the fix, 0 missed and a pass, identical on the designer's machine and in the session. The unit is now a setting. A boundary with both won and drawn White-to-move board states has not been run.
- Run with another unit, stage B gave the same agreement with Syzygy for KQvK (distances agreeing, none missed or wrong), and found no mates for KBvK and KNvK. This is a change of unit and not of the segment's shape.

Needed: the engine built with the final bridge patch and `goals=yes`, and `KRvK.rtbw` and `KRvK.rtbz` in one folder. The intended commands, to be confirmed when the files exist:

```
SF="$HOME/path/to/Stockfish"
TB="$HOME/path/to/tables"
cp -R goals/priors "$SF/src/goals/"
cd "$SF/src"
make goal GOAL=goals/priors/krvk.cpp goals=yes
make goal GOAL=goals/priors/krvk_use.cpp goals=yes
printf 'setoption name SyzygyPath value %s\nsetoption name GoalFile value goals/priors/krvk.so\nquit\n' "$TB" | caffeinate -i ./stockfish
# use, after progression has saved the priors
printf 'setoption name GoalFile value goals/priors/krvk_use.so\nquit\n' | caffeinate -i ./stockfish
```

A session can check building and logic with a made-up network. Move results mean something only on the designer's machine.

---

## 7. Choices awaiting the designer

Held against survey 60, 63, 64 and 65 (1 December 2026). C27 to C31 and C36 read play as an engine choosing a move, and survey 64 has a pruned proof tree decide among the priors it covers. The designer's statements are that no choice is made by an engine at all, that a board state that is not a prior is resolved by a tree no deeper than the largest distance, and that the tree is pruned for optimality. The definition of covered in step 5 is restated to match, and C35 is replaced. C28 and C31 rule (a) pick a prior by how soon it is reached, and survey 65 has candidates that resolve optimally equally viable within the certified bound. C25 stands with an addition: use carries its own pruned search between priors, and the certification check stays in progression [spec: survey 66]. The rest of their content is unchanged here until he has judged them. Confirmed by the designer on 4 December 2026: play is measured by the optimality of the navigation between priors, each prior certified optimal within its d, and no engine search is used. C27 and C35 are replaced, C28 to C30 are restated to it, C41 stands, C31 is resolved (4 December 2026, below), and the pruning of §8 item 18 stays open.

| Mark | Choice |
|---|---|
| C1 | A new folder, `src/goals/priors/`, so the files of the 29 November survey are not overwritten. Decided on 2 December 2026 by the designer as a practical choice and not a blocker |
| C2 | Own number from the 462 placements of the two kings under folding, 64 squares of the rook, and the side to move. Decided on 2 December 2026 by the designer as practical and replaceable |
| C5 | KRvK's first composition of the generator: two nets, mate and stalemate, a region for each net and defending king square, and the rook squares found for each attacking king square. This is a placeholder under an integrated specification and not a decision [spec: survey 67]. It names the conditions of this segment only, and can be replaced by any composition that gives the numbered conditions, a spigot function and its inverse, whether general or specific to the segment. Its efficiency is for improving after the code implementation |
| C6 | The goal does the backward step and the engine confirms it. Decided on 2 December 2026 by the designer as practical and replaceable. Built in stage B |
| C8 | Approved 4 December 2026. Where a board state does not certify within the window, check as few board states further down as will certify it, and run it again. A board state that cannot be reached within the window can become reachable once more of what lies downstream is resolved, so what stays uncertain after a pass may be certified in a later one [spec: survey 83] |
| C10 | Replaced 4 December 2026. A board state that certifies within the window can always be covered by a prior placed at it, so a board state is left uncovered in only two ways: it cannot be certified within the window (the frontier, survey 72), or adding the prior would break the storage window or the allowance. Both are recorded and reported, and nothing follows from them by a rule |
| C11 | Confirmed 4 December 2026 by the designer. After a change, measure again the board states whose pruned proof trees it touches: the same upstream set as C26 (the changed prior, the priors whose child chain passes through it, the priors within d plies upstream, and so on through the whole chain), and the board states in gaps whose pruned trees reach any of those priors. A larger set is safe. If tracking the set costs more than it saves, measure all again. It relies on each board state being judged on its own, so that the same tree gives the same result each time [spec: survey 19, 75] |
| C12 | Approved 4 December 2026 [spec: survey 84]. The count of board states the pruned tree resolves is the difficulty and is reproducible, so runs repeat. The time is emergent from the difficulty, the machine's specifications and the machine's condition. Both are measured and reported. The allowance may be set as a count or as a time, and set as a time the count the machine can resolve emerges. The machine's specifications and condition are written to the run's ledger line [spec: survey 12] |
| C13 | Approved 4 December 2026 as first-run test values, to be calibrated: W=4, navigation depth following the stored distance, and an allowance of 10,000. The set depth of 4 belonged to an engine search (survey 70) |
| C15 | Approved 4 December 2026. Priors and the measurements saved after each pass, for resuming and for later goals to load. No catalog is saved [spec: survey 59, 81] |
| C16 | The check starts shallow and deepens up to the window. Decided on 2 December 2026 by the designer as practical and replaceable |
| C17 | The check walks every move itself with the engine's move generator. A recorded result ends a line, and is not walked again there, only where it answers for the plies the check has left. Decided on 2 December 2026 by the designer as practical and replaceable. He notes it may prove redundant where it rests on the engine's own evaluation, since use rests on navigation between priors |
| C18 | A branch of a check is the own proof tree of the board state it starts from, certified to the depth checked from it. Decided on 2 December 2026 by the designer as practical and replaceable, as iterating the logic already stated. Stage B found no conflict |
| C19 | Part-wise certification records, what a record holds, outside the survey [spec: survey 81, 4 December 2026]. An open integrated specification for a different goal. Stage B's catalog placeholder was removed on 4 December 2026. Checking again what ended on a removed prior is C26 |
| C20 | The rules for combining parts, and reading them for a draw's destination. Outside the survey, and kept in §9 |
| C21 | A certified board state becomes a prior only where trying it shows it belongs in the arrangement, and otherwise is not stored, since the priors generate it [spec: survey 81; decided 4 December 2026] |
| C22 | The working distances check the certification code and do not reject a certification for what needs more than its limit. Decided on 2 December 2026 by the designer as the reading of the d-depth limit: a more optimal route that needs certification beyond d does not invalidate the optimality certified within it |
| C23 | How the first build is measured, as the designer stated on 4 December 2026 [spec: survey 78, 79]. *Speed* is the time it takes to resolve a board state, which emerges from the machine, with the searched positions of the search between a board state and its child as the repeatable stand-in, judged against the allowance and not capped by it. *Storage* is everything the procedure costs on the machine: the entries, the generator and fetching logic, the working memory and build-up during the process, the code, and each file the process needs, held within the storage window the machine allows for the segment. *Coverage* is the number of board states resolvable with priors, in the resolvable region, with the frontier reported apart [spec: survey 72]. Boundary board states join coverage once a derived condition certifies them [spec: survey 79]. Searched positions do not stand for the cost of a board state as a whole [spec: survey 61] |
| C24 | Approved 4 December 2026 [spec: survey 80]. One change at a time, by the rules of the two phases: in phase 1 (depth built only) the most board states covered for each added bit, in phase 2 (both modes) fewer bits, then fewer searched positions. It should find a good arrangement and is not shown to find the best, and no arrangement is ever confirmed the best. A change that helps only together with another is not found by this method. Other approaches can be tried at any time, and an improvement found is applied and verified against the arrangement that exists, and replaces it only if the cost model measures it better. The method is kept replaceable in the code |
| C25 | Use is its own goal file, which cannot reach the progression pieces: the certification check, the working distances and Syzygy. It carries its own pruned proof tree search between priors [spec: survey 66], which is a separate piece from the certification check. How that search finds the optimal path through a board state in a gap, reaching backward to a prior and forward to its child, is survey 85 |
| C26 | After a change, affected children and distances are derived again and certifications that leaned on it are checked again. Certifications exist only in the depth built mode (survey 73). Decided on 4 December 2026 by the designer, as the third way: the affected set is found on demand and nothing is added to the priors. It is the changed prior, the priors whose child chain passes through it, and the priors within d plies upstream of it by the walk back (which covers side lines that ended on it), and then the same again from each prior found, through the whole chain upstream, since each upstream calculation rests on the ones downstream [spec: survey 75]. A superset is safe, because re-checking an unaffected prior costs time and is never wrong. Stopping at a prior whose re-check leaves its child, distance and d unchanged is a possible saving, left open [session note] |
| C27 | Replaced on 4 December 2026: the goal holding the current child as a target and scoring by the engine's count of plies. Measuring is by the pruned proof tree between priors (step 5), with no engine search |
| C28 | Approved 4 December 2026, as the navigation only. From a board state not yet on a child trail, the proof tree built from it resolves to a certified prior. Which of several equally optimal priors is taken does not matter (C31, resolved). How the optimality of a board state with no prior is decided is the certification check, stated in C30 |
| C29 | Approved 4 December 2026. Board states are measured both as fresh starts, each the anchor point of its own calculation with no consideration to upstream, and as reached along child trails, including after a deviation |
| C30 | Approved 4 December 2026 [spec: survey 85, 62]. Covered means a board state is a prior, or it lies in a gap and the priors resolve an optimal path from it, shown by the play process of survey 85: the proof tree from it is deepened step by step, backward to a prior (every move within the segment is reversible) and forward to that prior's child, and the route through the board state takes the plies of the prior's stored distance, within the limit the run certifies to. Progression measures coverage by running that process on each board state, on the arrangement as it stands at each change, finished or not, and compares coverage before and after the change, which shows whether coverage was progressed upon. A change is not counted as progress without it. It relies on the priors' own certification being sound. For the side that cannot win, the draw is kept. A better route that needs more than the limit is outside coverage and goes in the frontier report [spec: survey 72]. The play process is in use as well as in progression (C25) |
| C31 | Resolved on 4 December 2026 by the designer: no rule chooses among priors that resolve optimally, since tied optimal routes are equally viable under the same d (survey 71). The two rules, the soonest forced and the child line, are not built as a setting. In progression the full pruned tree can be enumerated and one child chosen among the optimal routes |
| C35 | Replaced on 4 December 2026: the first search between priors, its extension switch and its depth for lines that reach it. The navigation between priors uses the move generator only. A line is not to rest on the depth limit, and where one does, coverage is not certified (C41) [spec: survey 63]. The question of the extension switch in the engine's source is dropped with it |
| C36 | Replaced on 4 December 2026: the baseline measured natively at t. The survey does not depend on the engine's native moves [spec: survey 77] |
| C38 | The child is a pointer to the row of the child prior, which already holds the child's board state, so the child is not stored twice. A child that ends the line is a class index into the generated set with its symmetry bits (3, or 1 where a pawn is in the segment), told apart by a marker bit [spec: survey 82]. The loop keeps the child as a stable reference and the ledger reports its bits from the counts. Decided on 4 December 2026 by the designer as practical and replaceable. The written form is variable |
| C39 | How the distance is found: the first build takes the number of plies to the child from the line to it that the certification check, a pruned proof tree, finds. That is the same tree that has to be generated to link one prior to another, so it is the scope of how many moves the optimal line takes between them. The distance is not d, and cannot be more than the depth its prior is certified to [spec: survey 57]. Where a child is chosen from equally optimal ones, it is the distance to the one chosen. Truth rooted, the truth supplies it. Decided on 4 December 2026 by the designer as practical and replaceable |
| C41 | Approved 4 December 2026 with a condition. The measuring of step 5 also checks that every board state in the resolvable region that is not a prior resolves, in a proof tree no deeper than the largest distance among the priors, to a prior that reaches its child. A board state that does not is not denoted a draw: it is simply not resolved in the priors, and it is treated as a draw unless the proof tree shows an optimal route from it. Certainty of certification that cannot be reached is treated the same as a draw, because a pruned proof tree cannot always cover the draw conditions to certify. Where one does not resolve, full coverage is not certified. It checks that the property of survey 63 holds in the arrangement |
| C42 | The segment-specific parts (the board state and its numbering, the legality test, folding, the conditions and the generator, the step back of the walk, the working distances, the unit and the derived condition for boundary board states of survey 79) are reached from stage C on only through named functions, each marked as particular to one segment. An implementation choice, replaceable and variable. Decided on 4 December 2026 by the designer [spec: survey 69] |
| C43 | Stage C is built in two parts, then composed, and tested as one. Part one: the segment seam, the play process, the priors table, truth rooted construction and the measures. Part two: depth built construction with both phases. The final is a composition of the two, run as a single goal with the mode as a setting. Decided on 4 December 2026 by the designer |
| C44 | Truth rooted spacing rule, the session's choice for judgement [survey 74]. Priors are placed in ascending order of truth distance. A board state of the side holding the priors becomes a prior when the moves of that side from it to the nearest prior or condition along its line are at least the spacing. Its child is that nearest prior or condition, and its distance is the difference of the two truth distances. The first distance from the conditions follows from the same rule and is not a separate setting in this build. Replaceable |
| C45 | Truth rooted completion, the session's choice for judgement [survey 83, 86]. Spacing alone leaves board states unresolved or slower, so, back to front and lowest layer first, priors are added at missing board states of the side holding the priors, at the unresolved replies of the other side's board states, and where a prior's own moves do not reach its truth, until all are covered. In truth rooted mode these are the priors that must exist, found against the truth source. Replaceable |
| C46 | Depth built placement of the priors that must exist, the session's choice for judgement [survey 76, 83, 86]. The rule of step 5 (hidden routes), the lowest layer of hidden routes in each round, spacing seeds only at or below that layer, and the first move and reply in the engine's move order among equals (C31). One addition at a time by the bits it costs (C24) is not built, since placing what must exist covers fully without it. Replaceable |
| C47 | Phase 2 as built, the session's choice for judgement. Removal only, with the priors that pointed at the removed one pointed at its child, a cap on the tries per pass as a setting, and the set measured again being the board states reaching the prior within the window plus two plies. In depth built mode covered means resolved with no hidden route. Replaceable [C24, C26] |
| C48 | An entry is a claim, the session's finding and choice for judgement [survey 75]. A prior's value is its distance plus its child's value, which holds as a bound only while the entries beneath it are true. When a prior is improved, the entries that point to it can fall below what their other branches justify, as the first run of replacing showed, giving values below the truth source. So the entries are made true again to the window after each round, lowest layer first, in both directions (a better route found, or a claim that the priors beneath no longer carry), and a route through the prior itself is not taken. Replaceable |
| C49 | Approved 4 December 2026 [spec: survey 86, 87]. The rest of stage C is understanding the emergent options and their costs. Adding to restore coverage and replacing to restore optimality are redundant once the priors that must exist are placed. Phase 2 stays as the move toward a cost point. In order: settings read at run time, the sweep over configurations and the fit to a target shape, removal without the cap, `check_c.py`, the README and `survey_stage_c.zip`. Moving and replacing for cost are built only if a configuration shows that removal leaves cost behind. Done 5 December 2026 except where stated in §6 |
| C52 | KRvKR is run as a second segment in depth built mode with the code's placeholders listed in the paragraph of that number (§6), and the chaining of segments is recorded in the chaining file and not built. The placeholders are the session's, for the designer's judgement; what the generator carries for an exit is an explicit open variable front of integrated specification, and nothing here chooses it [spec: chaining file 4, 26 to 31] |
| C51 | The three stages are composed as a straight sequence in one goal, unchanged and each judged as it was, with no use of stage C's priors by stage B's check. Decided on 5 December 2026 by the designer, who rejected certifying the priors with stage B's check unless another segment shows it is required. Replaceable, and revisited if it is [spec: survey 87; item 25] |
| C50 | Selection presents and does not choose, the session's choice for judgement [survey 87]. The target shape is given as settings (most bits, most nodes per play on average, most in the largest play) and any left out is not applied. The goal prints the points that fit, the points no other point beats on both bits and play, and, where none fits, the three closest by the excess over the limits, normalized. Which configuration to use is the designer's. Replaceable, and the form of the target shape stays open (item 23) |
| C3, C4, C7, C9, C14, C32 to C34, C37, C40 | Removed, and the numbers kept: C3 at the designer's direction; C4, the boundary as a configuration, on 2 December 2026, since it restated survey 25 and had no meaning to the designer without its context, to be taken up if it emerges; C7, replaced by the certification check; C9, step 5 follows survey statement 48; C14, coverage is judged within the certification limit (C30); C32, the survey does not combine parts; C33, no measure of nearness is hard-coded; C34, the distance in plies to the child replaces the condition field (survey 56); C37, answered by survey statement 54; C40, whether the first search reads the distance is answered by survey 62 and 63 |

---

## 8. Open, and left open on purpose

**Left open on purpose. Not blockers.**
- The values of t and the allowance, settled last [spec: goals general 30]. Runs use test values.
- What links a proof of exhaustive certification to a prior from outside it, with no storage added to the prior [spec: survey 73; C19].
- A condition derived from the segment that certifies boundary board states without enumerating the pruned proof tree, as KRvKR's 7 plies [spec: survey 79]. In general the condition is whatever the segment and its downstream resolution allow to be derived, and its form, a depth or a structural property, belongs to the segment. It is segment-specific and sits behind a named hook with the other segment-specific parts of the generalization block. It is the same open matter as the line above and C19. Stage C builds the hook only, because KRvK has no boundary board states, and no KRvKR derivation is written.
- Part-wise certification and how it extends, with its chaining of partial certifications [spec: the designer, 30 November 2026; survey 53, 54]. It is outside the survey (§9). This covers what d a result records when only combined parts certify it, and which inputs regenerate a certification (EC 28, survey goal §5). The session also counts under it whether a part holds beyond the count and history it was checked under. For the first run each board state is judged from a count of zero [spec: survey 19].
- What judges a move where no distance reference exists, left for after the survey [spec: survey 24]. KRvK uses the working distances.
- Whether a destination lies within the boundary or downstream, which is variable and not hard-coded [spec: goals general 23].
- What the generator carries for an exit into another segment, where it is held and who does the work and when, and the metric condition logic and the pawn, which are left open on purpose and kept in `boundary_board_states_f_p_survey_segment_chaining.md` (statements 8 to 31, §4, §5). They are to be resolved before code for the chaining and before the survey is called agnostic [C52].
- What the storage outside the window is and how it is connected [spec: survey 47].
- How the generator is composed, an optimizable front for each boundary [spec: survey 28, 31; the designer, 30 November 2026].
- How the search between a board state and its child is done beyond the first approach [spec: survey 51].
- What a part-wise certification record holds and which inputs are enough to regenerate it: outside the survey, open, none built [C19; spec: survey 81; EC 28, survey goal §5].
- How a segment's parts are separated from the workflow's for any irreversible segmented boundary, an open integrated specification [spec: survey 69; §6].
- How the child reference is written in an entry, a row or another form [spec: survey 55].
- Whether the distance is used in telling a deviation [spec: survey 56, 57]. That the depth of the search between priors follows the distance is answered by survey 62.
- What progression keeps about the search between priors [spec: survey 50].
- How a prior loaded into a survey enters its loop, to see whether improvements can be made from the state of another prior [spec: survey 59]. Nothing in §6 builds it.

**Not yet given, tried or measured.** Entries 1 to 4, 8 to 11 and 13 to 17 are removed, and keep their numbers: 1, 8, 9 and 10 are left open on purpose (above); 2 is left for after the survey (survey 24); 3 is variable on purpose (goals general 23); 4 is answered (goals general 28); 11 is answered (record statement 17); 13 is answered (survey 48); 14 is answered (survey 51); 15 is answered (survey 50); 16 is answered (survey 54); 17 is answered (survey 63).

5. Whether a stalemate condition justifies its storage. The designer states that his logic on it will follow (record §3.2).
6. Whether a fetch from storage outside the window can be relied on from where the engine runs (survey 45). KRvK holds all of it in the window.
7. Build time and the time of trying changes. Neither is measured.
12. Narrowing candidates, resolved 4 December 2026 [spec: survey 76]: the set spacing along each branch of optimal lines gives the first candidates, which bounds the entries needed to roughly one for each spacing step of the side holding the priors. Candidates beyond it come from what the measure shows is uninformed. The pruned proof tree then raises the distance at specific priors where that stays within the allowance.
18. How the pruning of survey 64 is carried out in use, as its own piece of the use goal file. It is left variable [spec: survey 51, 66]. Survey 65 has candidates that resolve optimally equally viable within the certified bound, so what picks between them is not a gap. C31 is resolved against it and C28 is restated.
19. Resolved 4 December 2026 [spec: survey 82]. In general, the orientations of the conditions are the symmetry factor times the classes (8 without a pawn in the segment, 2 with one), the index costs log2(orientations) = symmetry bits + log2(classes) either way, and the list hosted off storage keeps classes only, with the symmetry attached to the entry's index. The number of orientations is still reported, since the index width depends on it. KRvK is the example: 36 classes, 284 orientations, 9 bits. Stage A prints both.
20. Where a class has fewer orientations than the symmetry factor, several symmetry labels name the same orientation. Whether to fix one canonical label is an open choice, since the index width does not change [spec: survey 82].
21. The construction as built sweeps all the board states of the segment in each round. How the same placement of the priors that must exist is found part-wise for a segment too large to sweep, and what the sweep costs in the ledger as progression scaffolding, is open [spec: survey 86; step 5, phase 1 as built].
22. Whether the session's reasoning on exactness (step 5, phase 1 as built) holds in the general case, and what it needs of the segment: a window of at least two plies, every condition numbered, and a segment whose won board states all resolve within the window. Awaiting the designer's judgement.
23. How a target shape of the cost model is given, and how the closest configuration is presented where it cannot be met [spec: survey 87]. Built as three limits and a list of the closest (C50), as a choice for judgement; the form of the shape is still open.
24. In the depth built mode some entries name a child that is not on a line where every move takes one ply off the distance, though the chain value is exact and nothing is slower (§6). Closed by the designer's judgement on 5 December 2026: expected, the child is equally optimal in plies to the mate. Recorded with what was measured, which is that these lines contain a move of the side holding the priors that gives a ply away and a reply that gives it back, not only choices among tied moves. Not a blocker, and the build is unchanged.
25. Whether stage B's certification check is to be applied to the priors of stage C (a pruned proof tree whose leaves are the priors), which would change stage B's meaning. Not built, by the designer's decision of 5 December 2026 (C51): stage C's exhaustive back-to-front construction may cover what it would find. To be taken up if another segment shows it to be needed, and for a segment with boundary board states (such as KRvKR), where the expectation is that a depth built survey resolves the forced sequences up to the draws and does not certify the draws, to be checked against Syzygy. No such segment is written yet.

**What KRvK cannot show:** a generated irreversible exit, or any dependency on a downstream boundary (record §0), and boundary board states. KRvK has none, since a bare king cannot win and so condition 1, both sides materially live, fails. Where a segment has them, certifying a position as one, or its draw, can need a proof deeper than d or the window. Those get no prior and no child, and are left as a region of choice for the native engine until a forced draw emerges [spec: survey 66, 71, 72].

---

## 9. Outside the survey, kept for later goals

Part-wise certification is progress and stays on record. It is outside the scope of the survey goal and is not part of it [spec: survey 53]. Nothing in this section is built in the stages of §6.

**Combining parts** [C20]

How part-wise certification extends is an integrated specification the designer has not fully worked out. It is left open on purpose and is not a blocker [left open; spec: the designer, 30 November 2026]. What a result records when only combined parts certify it, and which inputs regenerate it, belong to that process. The rules below are one choice and can be programmed differently.

A part shows a mate within so many plies, or no mate within so many plies.

| Side to move | Mate within n | No mate within n |
|---|---|---|
| The certifying side | One move reaches a board state shown mated within n - 1 | Every move reaches one shown not mated within n - 1 |
| The defending side | Every reply reaches a board state shown to mate within n - 1 | One reply reaches one shown to have no mate within n - 1 |

- Parts from any checks combine. Where two speak of one board state, the shortest mate shown and the longest "no mate within" shown are kept.
- Certification is full where a mate within n and no mate within n - 1 are both shown. The certifying side, to move, mates in an odd number of plies, so none within an odd number is also none within the next.
- An end with no mate, such as stalemate or the rook capture in KRvK, has no mate within any number.
- The table is written for a mate. For a forced draw with a destination it is read with the draw's destination in place of the mate, and the sentence on odd numbers of plies does not carry over [C20].
- **A small case** (the session's): a check of X shows no mate within 5 plies. Separate checks show that after one move of X, every reply reaches a board state that mates within 5. Together X mates in exactly 7 plies and that move is optimal. No single check went to 7.

**What a chain of partial certifications certifies** [spec: survey 54]. Logic that chains partial certifications to certify fully, so as to reveal a better route, is still potentially certified exhaustively only up to the full coverage of the part-wise certification that fits the updating of the board state's d-depth limit. How the process carries this out is left open.

**d, where parts are combined.** What d records where only the combination of parts certifies a result, as in the small case, belongs to the part-wise certification process [left open]. So does the question of which inputs regenerate such a certification.

**The trail sum** [spec: survey 65]. Following children and adding the distances gives the total plies from a prior to its destination. It is not required for the survey or for use, since optimality is certified only to limited depth and candidates that resolve optimally within the pruned tree are equally viable. It stays as an integrated specification, for instance to test whether a deeper certification would change a choice. Used across several compositions, the check has to map down dependencies across segments, which needs storage management in the general sense, with fetching from off the window [spec: survey 45 to 47]. The survey's report does not carry it, as removed on 1 December 2026 at his direction. It is not built in the stages of §6.

---

## 10. Provenance

Written on 30 November 2026 by the session, at the designer's direction, from the survey goal file, the survey empirical record, the goals general file, the construction file, the bridge file and the engine source. Items marked [spec] restate the designer's statements and those marked [source] were read and not run. Everything marked C is the session's. Nothing was built or run in making the plan, and stage A was built and run on 2 December 2026 (§6). It was revised on 30 November, 1 December and 2 December 2026, at the designer's direction or approval, as his statements arrived. On 5 December 2026 it was revised for the finished stage C: the figures of the uncapped sweep, the settings read at run time, selection (C50), the incremental phase 2, `check_c.py` and its results, a finding on depth built entries judged no issue by the designer (item 24), and what is not built. On 4 December 2026 it was revised again, with stage C built in part: the description of phase 1 and phase 2 as built, the configuration space, the results of the run, and the choices C44 to C49 were added, the designer having asked that the documentation integrate what was built and the direction taken before the rest of stage C is built. C44 to C48 are the session's and await his judgement. On 5 December 2026 it was revised again for the second segment (KRvKR) and the chaining file (C52), the designer having asked that the open variable fronts and the composition of integrated specifications be understood in the documentation of stage C as of the chaining.
