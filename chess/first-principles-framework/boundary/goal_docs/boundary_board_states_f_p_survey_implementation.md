# F Goal: The Survey, Code Implementation

**Status.** Begun on 30 November 2026 at the designer's direction, as the file the code implementation accumulates in. The plan in it is under review. Stages A and B are approved, built and run (2 December 2026, §6). Nothing else in it is approved for coding. Stages are judged one at a time (§6). It is a companion to `boundary_board_states_f_p_survey_goal.md` and `boundary_board_states_f_p_survey_empirical_record.md`. It changes neither, adds no primitive and does not touch the hard core. §7 notes the choices held against survey statements 60 to 65.

**Naming.** This file names the engine, Stockfish 19, and the pieces of the example, because it is the implementation of that example in that engine.

**What the survey is** [spec: survey 58]. The survey creates the base initial prior from within whatever window is available, builds up from that point, and optimizes the priors systematically through a closed loop to emerge with the calibration wanted. When the loop gives no emergent change, the priors are optimized to what they were set to calibrate to. In this plan that is two phases [agreed]. Phase 1 starts from what the engine already resolves natively within the allowance, and adds priors back to front from the conditions (mates, stalemates, exits) until every board state is covered, each prior certified only to a limited depth d. Phase 2 holds that coverage and tries moving, replacing, removing and adding priors, keeping a change only if the entries or the search become cheaper, until no change is kept. The calibration is the settings of §5 (the window, the set depth, the allowance and the limit for judging coverage), so another calibration is another fixed point [agreed]. The priors cover the space fully at a limited depth whatever the engine natively resolves, and play through them is navigation between certified priors, with no shortcuts and no choice made by an engine [spec: survey 60]. The depth of a search between priors follows the distance to the child, and from a gap it is built until the path resolves, which takes no more than the largest distance among the priors where full coverage is certified [spec: survey 62, 63]. A survey can also be given a prior to start from, to see whether improvements can be made from the state of another prior [spec: survey 59].

**Where the survey ends** [spec: survey 53, 58, 59]. The survey's operation ends at the fixed point of its own loop under its calibration. Past that, later goals, composed in the variable goal front, can load its priors and progress them with other aims, and play uses the finished priors (step 6). Loading a prior into a survey, to see whether improvements can be made from the state of another prior, is not excluded, and that is deliberate. In this file "progression" means changing priors toward a calibration [agreed]. The survey's loop does this for its own calibration, and a later goal does it for its own.

**Scope of the survey** [spec: survey 53]. The survey is the loop of §4 and the orientation calculations for priors and board state understanding, as a surveying operation. It generates initial priors. Later goals, composed in the variable goal front from F and P, can load them and progress them with other aims. Part-wise certification, with its chaining of partial certifications, is not in its scope, and what was worked out on it is kept in §9. The chaining of board state priors, which reaches mate beyond one window, is part of the survey and the survey depends on it: lines of a check end at certified priors, a fresh window starts at each, and play follows child to child [spec: survey 9, 54].

**Marks.**
- **[spec]** the designer's statement, cited.
- **[agreed]** the session's proposal that the designer agreed to.
- **[C1], [C2]** and so on: the session's choices, listed in §7, not yet confirmed.
- **[source]** read from the engine source and not run.
- **[left open]** deliberately left open as integrated specification. Not a blocker.

Citations: "survey" is the survey goal file, "record" the survey empirical record, "goals general" the goals general file, "construction" the construction file, "cost model" the cost model file, "exact check" the exact check goal file, "engine integration" the engine integration file.

---

## 0. How this file is used

The session's proposal, for the designer to correct.

1. The designer's statements stay in the goal files and the record. This file holds how the code is to carry them out.
2. The plan follows the six steps of record §0. Each step gives the general case, how it reduces in KRvK, what the code does, and what shows it works.
3. A choice stays marked until the designer confirms it. It is then marked agreed.
4. Code is written only for what the designer has approved, one stage at a time (§6).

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
| `between.h` | The search between priors: its set depth and what it switches off, its own part so another approach can take its place [C35] | 5, 6 |
| `certify.h` | The certification check and the certification catalog | 5 |
| `engine_runs.h` | What the goal does with priors during a search. Progression and use share it, so progression measures what use does | 5, 6 |
| `survey.h` | The progression pass: baseline, measuring, changes to the arrangement, reports | 4, 5 |
| `krvk.cpp` | The master goal file for progression, with its settings. In stage A a thin version that runs the checks | 1 to 5 |
| `krvk_use.cpp` | The master goal file for use. It loads the finished priors and carries the search between priors with its pruning, and cannot reach the check, the catalog, the working distances or Syzygy [C25] | 6 |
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
| d | from the certification limits that occur | [spec: survey 32; construction 28; record reading 2] |
| Child | the bits of a row index plus a marker bit, or the 9 bits of a generated-set index (284 items in KRvK) plus the marker | [spec: survey 17, 32, 55]. A row index is one way to write it [C38] |
| Distance to the child, in plies | the bits of the largest count that occurs. The count follows from where the priors are placed, and cannot be more than the depth that prior's proof tree is certified to, which d denotes | [spec: survey 32, 56, 57]. How it is found is a choice [C39] |

An entry is its own board state number, d, the child and the distance. The code derives each size from the counts and the limits and does not fix them [spec: survey 30]. The child is smaller than the 18 bits of a full board state number wherever the rows number fewer than 262,144, which holds for KRvK, where the folded board states number 50,015 in all. The distance has no width fixed here: it takes the bits of the largest count that the arrangement of priors produces.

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
MEASURE: the engine to the set depth, priors so far <---------+
   |  covered: nothing to do                                 |
   |  otherwise:                                             |
   v                                                         |
CERTIFY: every move walked to the limit d                    |
   |  lines end at a condition, a prior, an earlier          |
   |  certification, or the limit (uncertain)                |
   v                                                         |
CATALOG: what every check showed,                            |
   |  proven again by regenerating                           |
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
- **Working data:** the layer is the distance to mate, used only to judge moves. It is not d, and it is not the distance to the child that a prior holds (survey 56), which the certification check finds. It is not stored in priors. In the example it is a table over every board state, kept apart in the ledger as scaffolding.
- **Shows it works:** all 21,959 folded board states with White to move are reached [spec: survey 17, 44], the longest at 31 plies (32 counting Black to move), in agreement with Syzygy.

### Certification: the protocol

This is for certification. It serves steps 5 and 6.

**As the designer states it** (review of 30 November 2026, kept close to his words; record statement 15 and exact check statement 30 hold it closer, and are the reference)

1. Where the engine chooses a sub-optimal move, a proof tree from that board state, exhaustively covered within the d-depth limit, resolves the optimal move, with closure and certainty of optimality.
2. That proof tree also gives the proof tree for all its deviations.
3. The tree covers radially to the d-depth limit, and may or may not cover existing priors.
4. Optimality can be certified within the limit while some branches remain uncertain. Optimality that requires certification outside the limit is expected. This is what the d-depth limit denotes.
5. By expanding the limit, finding proven optimal routes within it and chaining them, the overlaid proof trees compose into an understanding of coverage.
6. Partial certifications from board states at various depths can be combined with others to give full certification.
7. Certifications can be depended on, and recorded as certifications that are proven by regenerating them.

His earlier statements on the same: exact check 6 (partial certification), 10 (part-wise where the full tree does not fit) and 28 (trees regenerated from their inputs, with a catalog of inputs outside the priors' storage), and goal work file §3 reading 1, which reads exact check 24 to 26, not in the surviving copy. These predate the bridge and give general ideas.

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

**The certification catalog** [C19]
- It is kept outside the priors, which do not carry the derivation [spec: exact check 28; goal work file §3 reading 1].
- A record holds the board state number, the depth checked from it, what was shown and by which move, the priors and records its lines ended on, and the settings of the run.
- Which inputs are enough to regenerate a certification remains to be found [left open; spec: exact check 28]. What a record holds here is one choice, a placeholder in stage B [C19].
- Its size is reported apart from the priors.

**d in the survey.** Each prior is made from a single check of its board state, and d is the depth checked from it. What d records where only combined parts certify a result is kept in §9.

### Step 5. Priors, arranged

The survey and the construction of priors are one pass [spec: survey 21]. All of it is the survey's own progression of priors, to the fixed point of its calibration ("Where the survey ends", at the top).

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
- **Code:** the goal holds the current child as its target over the moves until it is reached [C27]. A line of the search can end at the target, or at another resolved prior of the same side, which is how a deviation resolves. A line that ends at either is given a winning value, and a sooner win is better by the search's own count of plies within that search. A line that ends at a drawing destination is given the draw. Draws with no destination are left unresolved and held for integrated specification [spec: goals general 27]. Nothing is stored for this and d is not used.
- **Which prior is taken** [C31]. A prior holds the distance in plies to its child [spec: survey 56], and nothing in it says on sight whether the defending side has departed, or whether a prior it reaches fulfills the deviation. For winning lines, two rules are built as a setting and both are measured. The distance is available to a rule that uses it, and whether to build one is open (§8):
  - (a) Whatever the search forces soonest is taken, the child on a tie. This follows "fewer moves than the child". Where there was no deviation, a quicker prior can still pull play off the child line.
  - (b) Another prior is taken only where the search does not force the child. This keeps to the child line. Where a deviation leaves the child forced but more slowly, it takes the slower way.
- Under either rule, measuring shows where a board state is not covered [C29, C30], and the arrangement of priors is what answers it.
- **The distance** [spec: survey 56, 57]. The child bounds the search, and the distance to it scopes the proof size between the two, so the understanding between priors is in the entry. The chaining of priors through children carries the route to its end, so no stored reference back to the mate or exit is needed. The depth of the search between priors is variable and depends on the board state and the distance to its child prior. From a board state in a gap, the proof tree is built until the path resolves and the optimal routing is understood [spec: survey 62]. It needs no more depth than the largest distance among the priors, provided full coverage is certified, and the route it finds covers that board state, the prior reached and its child, and play continues along it [spec: survey 63]. The tree may cover several priors, so it is pruned for optimality as the exact check does, and where no prior resolves under optimality it is a draw [spec: survey 64]. How the pruning is carried out in use is left open (§8).
- From a board state that is not yet on a child trail, it takes up the prior its search reaches soonest [C28; bridge file, statement 13].
- A step backward does not progress along the child line, so measuring along child trails catches it. Each board state is measured both as a fresh start and as reached along child trails, including after the defending side departs from one [C29]. With search results dumped after each move, what differs along a trail is the target the goal holds.

**Baseline.** The engine is first surveyed with no priors at time t [spec: survey 1]. It is measured natively, limited to t, and also with the search between priors and no priors, so both are on record [C36].

**The two ways the engine is run**
- **Play, the search between priors** [spec: survey 33, 51]. No measure of what to try first is hard-coded. The first approach is the engine searching with full coverage: the goal switches off the shortcuts that skip or reduce a reply [agreed; source, not run]. The depth is not fixed. It depends on the board state and the distance to its child prior, and from a gap the proof tree is built until the path resolves, no deeper than the largest distance among the priors [spec: survey 62, 63]. A set depth starting at 4 plies, a knob to calibrate, was agreed earlier [agreed]. Its place under a depth that follows the distance is [left open]. A prior reached ends the line [spec: bridge file, statement 11]. What happens to a line that reaches the depth of the search before it meets a prior, a mate or a draw is a choice [C35]. Under survey 63 no line is to rest on it. The ordinary cut-off of §2, item 7, and mate distance pruning remain, since the goal cannot switch them off [source]. By how those methods work they leave out only what cannot change the value settled on, which has not been tested here. Any other approach is an integrated specification, held in its own part [left open].
- **What the depth of the search bears on:** a prior's distance to its child is the depth that reaching the child takes in play [spec: survey 57], and the depth of the search follows it [spec: survey 62]. How far apart priors sit therefore bears on what the search between them costs, which is how the placement of priors is decided. Measuring shows it.
- **Search results** [spec: survey 50]. In use, the results of a search are dumped after each move and not kept to speed later work. The storage goes to the frontier of certainty, and the work is done again. The goal clears them with the engine's own clear between searches (§2, item 8). Measuring in step 5 does the same. The target the goal holds (C27) is the child of a prior and not a search result. What progression keeps about the search between priors, to compute orientation, is variable. The first build keeps, for each board state, the searched positions and the priors reached (phase 1, step 1).
- **Certification check:** the protocol above, to a limit of up to the window of W plies. It uses the engine's move generator and not its search [C17].

Each board state is judged from a count of zero with memory cleared, one thread and the engine's own table use off [spec: survey 19], in the representative's orientation with the move unfolded [spec: survey 17]. A check starts from a count of zero.

**The rule for adding.** Every prior undergoes its own depth certification before it is added [spec: bridge file, statement 11; the designer, review of 30 November 2026]. Without a check covering that board state's own proof tree there is no prior and no d. That tree may be a branch of a larger check, to the depth checked from that board state [C18]. No child, d or distance is taken from the working distances or from play.

**What every prior satisfies**
- Its child is on the line of best defence in the tree that certifies it, d is the depth checked from it, and the distance is the number of plies required to reach the child [spec: survey 32, 48, 56, 57].
- A deviation resolves in fewer moves than the child, to a prior already certified that fulfills it, which need not lie on the child line it left [spec: survey 48], or to a board state the engine is certified to play correctly without one [spec: survey 1; goals general 7; confirmed by the designer, 30 November 2026].
- Its move is not accepted while a better resolution within the limit exists [spec: survey 22]. One that needs certification outside the limit is expected [spec: certification protocol, item 4].
- Of equal choices one is kept, and d is recorded so it can be rechecked [spec: survey 15, 49].

**Covered** [spec: survey 62]. A board state is covered when the priors and the navigation between them resolve it: it is a prior, or it lies in a gap between priors and the proof tree built from it resolves the path to a certified child. That is bounded by the distance to the child, or by the irreversible segmented boundary. The route is the optimal one within the limit the run certifies to, up to the window [spec: survey 22]. A board state whose pruned tree has no prior that resolves under optimality is a draw [spec: survey 64], met in play by any non-losing move, and a repeated state draws [spec: survey 66]. The bound of survey 63 holds only where full coverage is certified, so measuring also checks, for every board state that is not a prior, that its proof tree resolves within the largest distance among the priors, and where it does not, coverage is not certified [C41]. For the side that cannot win, it is covered when the draw it holds is kept. In KRvK a move that keeps the shortest working distance needs no check to be counted, and any other is judged by the certification check [C30]. Full coverage within the allowance means that every board state is covered and that the searched positions each took are within the allowance. The allowance is judged against what a search took and does not cap it [agreed].

**Phase 1, full coverage. Layers nearest first**
1. **Measure.** Play each board state, for the side to move, with the current priors. For the winning side, a slower move counts against coverage only where a better route can be certified within the limit [spec: survey 4, 22, 44]. A better route that needs more than the limit is expected, and is reported. Record whether it is covered, the searched positions, and the priors its search reached.
2. **Certify.** For each board state where the move may be sub-optimal, and so is not yet counted covered, run the certification check, expanding the limit up to the window [C16]. The check settles whether it is covered. Everything it shows goes into the catalog. Where it does not certify within the window, board states further down are checked first, and then it is run again [C8].
3. **Candidates.** Board states throughout the tree are candidates, not only the one that failed. Each is certified by its own branch [C18, C21].
4. **Add.** Of the candidates tried, add the one that brings the most board states to covered for each added bit [C24].
5. **Follow through.** Derive affected children and distances again, check again the certifications that leaned on what changed, and measure again the board states the change touches [C11, C26].
6. **Repeat** until every board state that certifies within the window is covered, or no addition helps. What is left is recorded [C10].

**Phase 2, orientation. Full coverage is held** [spec: cost model 19]
1. For every prior, the existing ones as much as the new, try moving it, replacing it or removing it, and try additions.
2. A change is kept only if full coverage holds within the allowance, and it takes fewer bits, or the same bits with fewer searched positions [C24].
3. Follow through as in phase 1.
4. Where a deeper check shows a better choice, the child and the depth it is certified under are revised [spec: survey 49; construction 26].
5. Repeat until no change is kept. Each kept change alters what the other priors are worth, so all are open to trial again.

**Shows it works:** every board state that certifies within the window is covered or is reported, what needs certification outside the window is reported as such, and every child trail ends at its destination, a mate or an exit from the generated set.

### Progression and use

Two fronts with different costs and tolerances [spec: cost model 12, 17; goals general 26; survey 38, 46].

| | Progression of a prior | Using a prior for play |
|---|---|---|
| Purpose | Find, certify and arrange priors | Make move decisions with the finished priors |
| Direction | Back to front from the conditions | From the board state one is in |
| Work | Checks, the catalog, trying placements, measuring | The engine searching between the board state and the child, with its results dumped after each move |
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
- **Another machine** [spec: cost model 20; goals general 30, 31; survey 12]: t is coupled with the machine. Priors are tested again on the machine that hosts the engine, and may be adjusted for optimality there, which is phase 2 run on that machine. The settings and machine are recorded with each result. A certification walks every move, so more speed does not undo it. The set depth is a knob there as well. Coverage within the allowance is confirmed again.
- **Shows it works:** use cost (searched positions, fetches, bytes) reported apart from build cost. Whether its moves were optimal is judged afterwards, outside it.

---

## 5. Runs, settings and report

| Setting | Values | Mark |
|---|---|---|
| Window W | 2, 4, 6, 8 plies | [spec: construction 20] |
| Set depth of the search between priors | 4 plies to start, a knob | [spec: survey 51]. The starting value [agreed]. Its place under a depth that follows the distance is open [spec: survey 62] |
| Time t and allowance | 1,000, 10,000, 100,000 searched positions, judged against what a search took | Test values [C12] |
| First run | W=4, set depth 4, allowance 10,000 | [C13] |
| Limit for judging coverage | the limit the run certifies to, up to the window | [C30] |

The report for each run:
- Priors, bytes against Syzygy, and generator size against what it replaces.
- Searched positions and fetches, for progression and for use, kept apart.
- For each board state of either side, whether it is covered and the searched positions it needs.
- Changes tried and kept in each phase, and board states left uncovered.
- Coverage, priors and searched positions under each of the two rules of C31.
- Bytes of an entry and of the priors, from the counts, with the child and distance fields, and the largest distance that occurs [C38, C39].
- What phase 2 changed in bytes, searched positions and certified depth.
- Checks run, catalog records and bytes, certifications within the limit and full, and what was left uncertain.
- Each deviation: board state number, move, thrown away or slower, distance before and after [spec: survey 18].
- Slower moves whose better route needs more than the limit, listed apart from what counts against coverage.
- The ledger of every part, in bits, with where the example keeps it, where the approach puts it, and how it grows [spec: survey 68].
- Once for the run: t, set depth, settings, build and machine [spec: survey 12].

Priors, the catalog and the measurements are saved after each pass, so that a run can resume and later goals can load them [C15]. A survey can also load a prior to start from [spec: survey 59]. How it enters the loop is left open (§8).

---

## 6. Stages, and what the designer runs

Each stage stops for the designer.

| Stage | Covers | Expected | Waits on |
|---|---|---|---|
| A | Steps 1 to 3 | 216 and 68, every number round-trips, generator size | Done, 2 December 2026 (below) |
| B | Step 4, the certification check and the catalog | 21,959 reached, agreement with Syzygy, a recorded certification reproduced by regenerating it, checks per second, and a ledger of every part in or outside the window [spec: survey 68] | Done, 2 December 2026 (below) |
| C | Baseline, then step 5 phase 1 and phase 2, short mates first as a trial, then all | Coverage by layer for both sides, priors and where they sit, the two rules of C31 compared, bytes of an entry from the counts | Approval, C23, C24, C26 to C31, C35, C36, C38, C39, C41 |
| D | Step 6, the runs of §5, and the test on the hosting machine | Use cost against progression cost | Stage C, C25 |

**Stage A, built and run (2 December 2026).** `boundary.h`, `conditions.h`, `krvk.h`, a thin `krvk.cpp` and `check.py`, with a README, as `survey_stage_a.zip`. It holds no priors and starts no search. The generator and spigot are a demonstration of principle and not a requirement of the code, marked so in each file [spec: survey 67]. The unit (rook, queen, bishop or knight) is configuration, KRvK is the stage and the others serve the scaling rows. The output on the designer's machine and in the session was identical, and `check.py`, which shares no code with the goal files, agreed on all 65 figures: 399,112 legal board states and 50,015 folded (21,959 White to move, 28,056 Black to move); 36 conditions folded (27 mates, 9 stalemates), and 216 mates and 68 stalemates over every orientation, by the engine's rules, python-chess and the generator; the spigot function and its inverse without failure at every stored depth.

The goal prints a ledger: each part in bits, where the example keeps it and where the approach puts it. For KRvK, the full list is 648 bits and the configuration 10, 80 and 112 bits at depths 1, 2 and 3, with 130, 13 and 1 net resolutions to find one answer (930 with nothing stored). The numbering's king-pair table is 5,544 bits, more than the whole list, the same for all four boundaries, and it can be computed and not held (C2, replaceable). Across the four boundaries the depth 2 configuration stays between 60 and 140 bits while the list goes from 90 to 2,790, and depth 3 grows with the list (1,035 bits for KQvK). Four small points are a shape and not a scaling law.

**Stage B, built and run (2 December 2026).** `walk.h`, `certify.h`, `krvk_b.cpp` and `check_b.py`, with a README, as `survey_stage_b.zip`. Stage A's files are unchanged. It holds no priors and starts no search. The walk back starts from the 27 mates and confirms each of 524,335 steps back by the engine's own moves, reaching 21,959 board states with White to move and 25,260 with Black to move, the longest 31 and 32 plies. The check walks every move of both sides to the window, deepening from 1, and certified 189, 776, 1,260, 1,498 and 2,105 board states at windows 2, 4, 6, 8 and 10: exactly those whose working distance is within the window, with that distance and a first move one layer nearer, none missed or wrong. One that needs more plies than the window stays uncertain and is not counted wrong [C22]. With the placeholder catalog the answers were the same as with none, and window 6 took 0.3 s instead of 352 s. A sample of records and of the checks that began them was run again from their inputs and reproduced. The window is a setting (`STAGE_B_WINDOWS`); the run with no catalog is capped at 4 because it grows about thirteen times for each two plies. The output on the designer's machine and in the session was identical apart from time. His run found no table files, so the working distances were compared with Syzygy in the session, and again with the designer's own KRvK files. `check_b.py`, which shares no code with the goal files and takes distances from the tables, agreed on the layers, totals and certified counts for both outputs. Of six deliberately broken copies four failed, and two (a failed record answering one ply too widely, an exact record answering beyond the plies left) gave the same results, which is not a proof that they are harmless. Ledger [spec: survey 68]: the working distances are 283,314 bits (47,219 board states, 6 bits each), scaffolding of this boundary and not the approach's storage; the placeholder catalog, a record for every board state met, is 1,274,585 bits at the largest window, more than any other part of the example, which is a reason for C19 to stay open; the largest check tree held 11,342 board states, transient; the walk took 0.1 s.

**Generalization to other segments, to be considered [spec: survey 69].** The aim is that any irreversible segmented boundary can be given to the same workflow. Stages A and B demonstrate the specified process on KRvK, and the parts below are where KRvK's shape sits in the code. They are modular and replaceable. Several are in the workflow files and not only the boundary files, so those will change too. Nothing here is decided, and what separates a segment's parts from the workflow's is an open integrated specification, taken up when stage C is written.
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

Held against survey 60, 63, 64 and 65 (1 December 2026). C27 to C31 and C36 read play as an engine choosing a move, and survey 64 has a pruned proof tree decide among the priors it covers. The designer's statements are that no choice is made by an engine at all, that a board state that is not a prior is resolved by a tree no deeper than the largest distance, and that the tree is pruned for optimality. The definition of covered in step 5 and C35 are restated to match. C28 and C31 rule (a) pick a prior by how soon it is reached, and survey 65 has candidates that resolve optimally equally viable within the certified bound. C25 stands with an addition: use carries its own pruned search between priors, and the certification check and the catalog stay in progression [spec: survey 66]. The rest of their content is unchanged here until he has judged them.

| Mark | Choice |
|---|---|
| C1 | A new folder, `src/goals/priors/`, so the files of the 29 November survey are not overwritten. Decided on 2 December 2026 by the designer as a practical choice and not a blocker |
| C2 | Own number from the 462 placements of the two kings under folding, 64 squares of the rook, and the side to move. Decided on 2 December 2026 by the designer as practical and replaceable |
| C5 | KRvK's first composition of the generator: two nets, mate and stalemate, a region for each net and defending king square, and the rook squares found for each attacking king square. This is a placeholder under an integrated specification and not a decision [spec: survey 67]. It names the conditions of this segment only, and can be replaced by any composition that gives the numbered conditions, a spigot function and its inverse, whether general or specific to the segment. Its efficiency is for improving after the code implementation |
| C6 | The goal does the backward step and the engine confirms it. Decided on 2 December 2026 by the designer as practical and replaceable. Built in stage B |
| C8 | Where a board state does not certify, check as few board states further down as will certify it |
| C10 | Where no addition covers a board state, it is recorded, and what follows is not chosen |
| C11 | Measure again only the board states whose searches a change touches, which relies on one thread, cleared memory and a set depth giving the same search each time. If recording what each search visited is too large, measure all again |
| C12 | The allowance counted in searched positions so that runs repeat |
| C13 | W=4, set depth 4 and 10,000 first |
| C15 | Priors, the catalog and the measurements saved after each pass, for resuming and for later goals to load |
| C16 | The check starts shallow and deepens up to the window. Decided on 2 December 2026 by the designer as practical and replaceable |
| C17 | The check walks every move itself with the engine's move generator. A recorded result ends a line, and is not walked again there, only where it answers for the plies the check has left. Decided on 2 December 2026 by the designer as practical and replaceable. He notes it may prove redundant where it rests on the engine's own evaluation, since use rests on navigation between priors |
| C18 | A branch of a check is the own proof tree of the board state it starts from, certified to the depth checked from it. Decided on 2 December 2026 by the designer as practical and replaceable, as iterating the logic already stated. Stage B found no conflict |
| C19 | The catalog, what a record holds, and checking again what ended on a removed prior. An open integrated specification, not a blocker of stage B (2 December 2026). The record in stage B is a placeholder: board state number, depth checked, result and move |
| C20 | The rules for combining parts, and reading them for a draw's destination. Outside the survey, and kept in §9 |
| C21 | A certified board state becomes a prior only where trying it shows it belongs in the arrangement, and otherwise stays in the catalog |
| C22 | The working distances check the certification code and do not reject a certification for what needs more than its limit. Decided on 2 December 2026 by the designer as the reading of the d-depth limit: a more optimal route that needs certification beyond d does not invalidate the optimality certified within it |
| C23 | How the speed front is measured in the first build: the searched positions that the search between a board state and its child takes, judged against the allowance and not capped by it. Storage is taken from the counts of the entries and the generator. Coverage is whether the priors alone reach every board state. The choice is for the speed measure only. Searched positions do not stand for the cost of a board state as a whole [spec: survey 61] |
| C24 | One change at a time, by the rules of the two phases: in phase 1 the most board states covered for each added bit, in phase 2 fewer bits, then fewer searched positions. It should find a good arrangement and is not shown to find the best. A change that helps only together with another is not found. It is kept replaceable in the code |
| C25 | Use is its own goal file, which cannot reach the progression pieces: the certification check, the catalog, the working distances and Syzygy. It carries its own pruned proof tree search between priors [spec: survey 66], which is a separate piece from the certification check |
| C26 | After a change, affected children and distances are derived again and certifications that leaned on it are checked again |
| C27 | The goal holds the current child as its target over the moves, and scores reaching a win by the search's own count of plies |
| C28 | From a board state not yet on a child trail, the prior reached soonest is taken up |
| C29 | Board states are measured both as fresh starts and as reached along child trails, including after a deviation |
| C30 | Covered means a move that starts a certified route, with no better one certifiable within the limit, from a search to the set depth. For the side that cannot win, the draw is kept |
| C31 | Which prior is taken besides the child: both rules of step 5 are built as a setting and measured, (a) the soonest forced, the child on a tie, and (b) another prior only where the child is not forced |
| C35 | In the first search between priors extensions are off as well, so that a line is not searched deeper than the depth given. The depth for a board state that is not a prior is the largest distance among the priors, and no line is to rest on the engine's evaluation, since by then it meets a prior, a mate or a draw where full coverage is certified [spec: survey 63]. A mate or draw that a line meets is recognised |
| C36 | The baseline is measured both natively at t and with the search between priors and no priors |
| C38 | The child is written as a row index with a marker bit, or as a generated-set index with the marker. One way to write the reference, and variable |
| C39 | How the distance is found: the first build takes the number of plies to the child from the line to it that the certification check finds. A choice. The distance is not d, and cannot be more than the depth its prior is certified to [spec: survey 57]. Where a child is chosen from equally optimal ones, it is the distance to the one chosen |
| C41 | The measuring of step 5 also checks that every board state that is not a prior resolves, in a proof tree no deeper than the largest distance among the priors, to a prior that reaches its child, or to a draw. Where one does not, full coverage is not certified. It checks that the property of survey 63 holds in the arrangement |
| C3, C4, C7, C9, C14, C32 to C34, C37, C40 | Removed, and the numbers kept: C3 at the designer's direction; C4, the boundary as a configuration, on 2 December 2026, since it restated survey 25 and had no meaning to the designer without its context, to be taken up if it emerges; C7, replaced by the certification check; C9, step 5 follows survey statement 48; C14, coverage is judged within the certification limit (C30); C32, the survey does not combine parts; C33, no measure of nearness is hard-coded; C34, the distance in plies to the child replaces the condition field (survey 56); C37, answered by survey statement 54; C40, whether the first search reads the distance is answered by survey 62 and 63 |

---

## 8. Open, and left open on purpose

**Left open on purpose. Not blockers.**
- The values of t and the allowance, settled last [spec: goals general 30]. Runs use test values.
- Part-wise certification and how it extends, with its chaining of partial certifications [spec: the designer, 30 November 2026; survey 53, 54]. It is outside the survey (§9). This covers what d a result records when only combined parts certify it, and which inputs regenerate a certification (exact check 28). The session also counts under it whether a part holds beyond the count and history it was checked under. For the first run each board state is judged from a count of zero [spec: survey 19].
- What judges a move where no distance reference exists, left for after the survey [spec: survey 24]. KRvK uses the working distances.
- Whether a destination lies within the boundary or downstream, which is variable and not hard-coded [spec: goals general 23].
- What the storage outside the window is and how it is connected [spec: survey 47].
- How the generator is composed, an optimizable front for each boundary [spec: survey 28, 31; the designer, 30 November 2026].
- How the search between a board state and its child is done beyond the first approach [spec: survey 51].
- What a catalog record holds and which inputs are enough to regenerate it, an open integrated specification, with a placeholder in stage B [C19; spec: exact check 28].
- How a segment's parts are separated from the workflow's for any irreversible segmented boundary, an open integrated specification [spec: survey 69; §6].
- How the child reference is written in an entry, a row or another form [spec: survey 55].
- Whether the distance is used in telling a deviation [spec: survey 56, 57]. That the depth of the search between priors follows the distance is answered by survey 62.
- What progression keeps about the search between priors [spec: survey 50].
- How a prior loaded into a survey enters its loop, to see whether improvements can be made from the state of another prior [spec: survey 59]. Nothing in §6 builds it.

**Not yet given, tried or measured.** Entries 1 to 4, 8 to 11 and 13 to 17 are removed, and keep their numbers: 1, 8, 9 and 10 are left open on purpose (above); 2 is left for after the survey (survey 24); 3 is variable on purpose (goals general 23); 4 is answered (goals general 28); 11 is answered (record statement 17); 13 is answered (survey 48); 14 is answered (survey 51); 15 is answered (survey 50); 16 is answered (survey 54); 17 is answered (survey 63).

5. Whether a stalemate condition justifies its storage. The designer states that his logic on it will follow (record §3.2).
6. Whether a fetch from storage outside the window can be relied on from where the engine runs (survey 45). KRvK holds all of it in the window.
7. Build time and the time of trying changes. Neither is measured.
12. How candidates are narrowed where a tree has too many to try. A code choice not yet made.
18. How the pruning of survey 64 is carried out in use, as its own piece of the use goal file. It is left variable [spec: survey 51, 66]. Survey 65 has candidates that resolve optimally equally viable within the certified bound, so what picks between them is not a gap, and C28 and C31 are held against it.
19. Whether the cost model counts the list of conditions as its fold classes (36 for KRvK) or every orientation (284). Stage A reports both [spec: survey 17].

**What KRvK cannot show:** a generated irreversible exit, or any dependency on a downstream boundary (record §0).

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

Written on 30 November 2026 by the session, at the designer's direction, from the survey goal file, the survey empirical record, the goals general file, the construction file, the bridge file and the engine source. Items marked [spec] restate the designer's statements and those marked [source] were read and not run. Everything marked C is the session's. Nothing was built or run in making the plan, and stage A was built and run on 2 December 2026 (§6). It was revised on 30 November, 1 December and 2 December 2026, at the designer's direction or approval, as his statements arrived.
