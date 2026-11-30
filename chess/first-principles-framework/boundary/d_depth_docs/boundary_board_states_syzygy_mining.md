# Boundary Board States: Mining the Syzygy Tablebases (the process)

**Status.** A process record, not a result and not a tool. It holds the process the designer is using to build the boundary board
state certification catalog (survey §4j) from the Syzygy tablebases: enumerate the proven draws of a material, classify them, group
them into reachable families, and link the families upward toward the initial position. Nothing in it has been verified as part of the
record. Nothing in it has been run as part of the record (§3 is how to derive the data), and the designer verifies the data. Where this file and start-selection §2a differ, §2a governs.
In particular an entry there is a drawn position that is anchored (the move-again requirement was withdrawn on 9 November 2026, start-selection §2c), and the conditions of `boundary_board_states.md`
§14 items 7 and 8 (a losing deviation for each side, a draw sustained by a cycle; since the revision of 6 November 2026 the deviation is a recorded property and the strict boundary is the query on it) are applied afterwards by query, so the criterion in §1,
§2 and §4 below, and the question in §9, are read under that. The question in §9 on the opponent's deviation is settled by main §14 item 8 (a losing deviation for each side). The same process is held, as a specification, in
`boundary_board_states_start_selection.md` §2a, which is the fuller and later record. No primitive calculation is part of the
process (§1). The designer has said that another angle is under consideration which may change this process; the staged workflow
from an anchor is in start-selection §2b.

**d-depth scoping (the designer's statement, 15 November 2026).** Work within an irreversible segmented boundary is scoped by a stated d-depth, calculated to a stated terminal reason. The designer states that this is integrated into the fetching mechanism of the programme, is as structurally required as the primitives themselves, is invariant to the programme and is not isolated to an approach variant, and is a generalizable requirement. The full statement is in `boundary_board_states.md` ("Where this stands").

**Companion documents.** `boundary_board_states_opening_survey.md` (§4j the two catalogs, §4k the designer's statements behind this
file, §5a reachability families and the classification of a family), `boundary_board_state_topology.md` (§8ar, the record of the
statements), `boundary_board_states_start_selection.md` (§2a, the later specification of this process, and §2b, the staged workflow), `boundary_board_states.md` (the construction pipeline) and
`boundary_board_state_primitive_catalog.md` (the primitives, used afterwards, §1).

**How this file is organized.** What is the designer's statement is marked as such and kept apart from this file's readings, in the
manner of the catalog's §10. The steps of §3 describe the procedure, and where a step is generalized to other materials the
generalization is marked as this file's reading and is offered for correction.

---

## 1. What the process is for (the designer's statements)

- **The catalog from proven results.** The designer's aim is to begin the boundary board state certification catalog by creating it
  from the proven results of the Syzygy tablebase solution set, enumerating the boundary board states from it. Getting the
  population of draws from Syzygy is important.
- **Enumeration by mapping the tablebase onto the branch.** A branch can be enumerated by taking the tablebase's win, draw or loss
  value (and distance) and mapping it onto the actual branch with its legal move pool, to determine which branches align with the
  count.
- **Optimal play is the emphasis.** The moves chosen for branch creation are chosen under optimal constraints.
- **Primitive calculation is not part of the script.** The primitive calculations are run as procedures, not by hand, after the enumeration:
  tested against the table where it gives exhaustive coverage, and applied and refined progressively by the programme where it does not
  (start-selection §2a, "The primitives afterwards"). Primitive compositional analysis is done after the fact, from the population of certified local boundary board
  state positions obtained by exhaustive coverage from Syzygy.
- **The 50-move rule is followed, with no limit as a calibration choice** (`boundary_board_states.md` §7, revised 29 November
  2026). The earlier statement here, that it is not followed, rested on a misunderstanding of the rule. The process here was written under
  no limit.
- **How a draw is realized.** The draws are categorized by whether the paths draw by stalemate, by insufficient material, or
  cyclically. Where the verified best move from the tablebase is to reduce to insufficient material, that is a provable equilibrium
  of reduction to insufficient material, rather than a stalemate choice, since optimality is the concern.
- **What a boundary board state position is, here.** A position in the choice region that has a move that can lose is a boundary. The
  initial game start position is itself a boundary board state position. A distinction between the choice region and the boundary
  by how many drawing moves a position has is a meaningless classification criterion (survey §5a).
- **The two spaces.** There is a literal boundary between force and choice, and understanding that boundary, where the forced draws
  are, is meaningful. There is a choice space and a forced space, which together encapsulate the entire space of chess, with areas
  of sub-optimal play pruned. The pruned structure that emerges from the process is the full solution of chess.
- **Whether the boundary is a majority of the space.** The designer wants to confirm that the boundary board state understanding
  covers a majority of the entire space. This is the reason a test on one small material was not integrated into the understanding on its own.
- **Syzygy size and the automation.** The size of the tablebase does not matter eventually, for reachability, with the program's
  methodology of backtracing and exhaustive enumeration from the cached database file. The work is to mine all the Syzygy data the
  designer's machine can handle, and then to automate off that basis, from the catalog, with the pruning mechanism.
- **The order.** Syzygy tablebase mining first; then a boundary board state catalog and reachable families already in hand from the
  mining; then the automation of the process, the matching of primitives, and so on.

## 2. The two spaces, in the terms of the process

This section is this file's reading of the statements above, offered for correction. For a material held in the tablebase, every
legal position is in one of two spaces. The forced space is the positions whose value is a win or a loss for the side to move. The
choice space is the drawn positions. The boundary is the set of drawn positions that have at least one move that loses, the
positions from which a deviation leaves the choice space for the forced space. The rest of the choice space, the drawn positions
with no losing move, is called the interior here. The designer did not name it, and the term is this file's. Since the revision of 6 November 2026 (`boundary_board_states.md` §14 item 8) the interior is not excluded from the status of a boundary board state: the set described above as the boundary is the strict boundary, a query on recorded properties, and the interior holds the status with its deviation flags unset. For a material
small enough to be held completely, the tablebase is the complete solution of the material and the two spaces are exact.

## 3. The process, step by step

1. **Choose a material.** A set of pieces, within what Syzygy provides and what the designer's machine can store. The tables needed
   are those of the material and of every material reachable from it by a capture; a bare king against a bare king needs no
   file, and is a draw by insufficient material.
2. **Enumerate the legal positions, both sides to move.** The squares are distinct, the kings are not adjacent, and the side not to
   move is not in check. Fold by symmetry. The fold is the symmetry group of the segment. It is derived from the segment's irreversible-move structure and the
   piece types present, and it is not fixed in advance. It is the set of board symmetries, with or without the exchange of colours, that map the
   segment's legal positions and legal moves onto themselves. Where no pawn is present and castling rights are absent (as in the tablebases), the
   eight symmetries of the board apply (the four rotations, and the reflections). A pawn fixes the direction of play and the promotion rank, and
   a pawn move is irreversible in that direction. Only the left-right reflection applies (files a and h exchanged, b and g, c and f, d and e, with the
   ranks unchanged). The up-down reflection (ranks 1 and 8 exchanged, 2 and 7, 3 and 6, 4 and 5) and the rotations change the race to promotion,
   and do not apply. The exchange of colours, with the side to move exchanged, folds a position onto another position of the same material only where the material is its own
   colour exchange. A castling right ties the king and a rook to their squares and removes the
   left-right reflection. A position is represented by the image with the smallest index, and the group and the orbit sizes it gives are recorded
   with the segment. The pawn and castling cases are this file's reading,
   and have not been run.
3. **Probe the value of every representative.** Win, draw or loss for the side to move, taken by sign. A cursed win or a blessed loss
   counts as a draw where the 50-move rule is followed, and as a win or a loss under no limit (§1).
4. **Classify every legal move of every drawn position, under optimal play.** A move that loses is a deviation, certified by the
   table, and is counted and not followed. A move that keeps the draw is an optimal move, and is either a move that stays in the
   material, which is an edge of the graph of §5, or a capture that leaves the material, whose value is read from the lower
   material's table. A capture is a terminal exit when it leaves the opponent stalemated, or leaves a bare king that can take the
   last piece and so reach a bare-kings draw. No drawn position has a winning move, and the process checks that.
5. **Check the tables against the move generator, on every position.** The value of a position must equal the best of its children's
   values, negated, or the mate or the stalemate where there are no moves. This is a check of
   the generator against the tables, and does not test anything about the programme.
6. **Build the graph of the drawing moves.** The nodes are the drawn positions, the edges are the drawing moves that stay in the
   material. The strongly connected components are the sets of positions that can reach one another by drawing moves, and the
   weakly connected components are the families when direction is ignored. A position lies on a cycle when its component has more
   than one position or it has a self-loop; a cycle in the folded graph is a cycle in the real graph, because the symmetry that
   maps a position to its image has finite order. For each position, record whether a cycle, a stalemate, or a bare-kings draw can
   be reached by drawing moves, and the realization class that follows: *stalemate now*; *terminal only* (no cycle can be reached,
   every drawing line ends in a terminal draw); *cycle only* (no terminal draw can be reached); or *mixed*.
7. **Store.** The population, with the fields of §5.
8. **Verify independently.** Recount the moves of a sample of positions with a second implementation (python-chess), check the
   legality and the value of a random sample of raw positions, and recompute the components and the reachability flags with a
   second implementation (scipy). The sample sizes are for the designer to choose.

## 4. The classification the process applies

The designer's criterion is that a drawn position with a move that can lose is a boundary board state position (§1). The process
applies it to the side to move, from the stored counts. The designer's criterion has two sides: a losing deviation for each side (`boundary_board_states.md` §14 item 8), evaluated along the
anchoring trajectory and certified locally where it exists within the scope (`boundary_board_states_start_selection.md` §2c). The interior of §2 is not in the strict boundary under the criterion. Since the revision of 6 November 2026 the criterion is a query on recorded properties (a losing deviation for each side, per position), and the status itself is a drawn position reached under optimality (`boundary_board_states.md` §14 item 8, revision).

The realization of a draw (§3, step 6) is recorded separately from the criterion, as the designer asks (§1). Reduction to a bare
kings draw is a forced class when every drawing move of the position is a capture to a bare kings draw.

## 5. What the process stores, and what it leaves out

**Stored** (proposed), one row per drawn class: the position, the side to move, the number of positions the class stands for, whether the side
to move is in check, whether the position is itself a stalemate, the number of legal moves, losing moves, drawing moves, drawing
moves that stay in the material, and drawing moves that end in a stalemate or a bare kings draw by capture, the strongly connected
component and its size, the weakly connected component, whether the position is on a cycle, and the reachability flags and the
realization class of §3. These are the fields of the process's database. They are not a proposed template for an entry of the
certification catalog, and no template is proposed here.

**Left out**, so far (this file's reading): the edges themselves, the identity of the losing moves with the child each leads to, and how fast each loss is
refuted (the `.rtbz` files give the distance to zeroing, which is not the distance to mate where captures are possible). Whether
to store them is the designer's decision. For a mined tablebase material they are kept (`boundary_board_states_start_selection.md` §2a step 11, which governs);
where storage limits what can be kept, as in the forward trace beyond the tables, which of them to keep is decided there. Where the tables end, storage can be removed from the edges of the Syzygy solution so that more complicated regions become reachable. What a stored row and its absence then mean is in `boundary_board_states_calibration.md` (the designer's statement of 16 November 2026). This is a reading, offered for correction.

## 6. From the mined catalog to families and to the anchor

**The designer's statements, recorded in survey §5a.** If a boundary board state can reach another, they are in the same reachable
family. A family confirmed joint to the initial start position under the optimal backtrace constraint is an optimally reachable
family, and every member is global. When a state is discovered by construction there is no backtrace constraint at discovery, and a
family is then composed that either reaches the initial position or concludes that it cannot. Positions upstream that lead to a
boundary under optimal play share its equilibrium.

**This file's reading, offered for correction.**

- **Families from the mining.** The components of step 6 are the families within one material. Whether the strongly connected
  component, the weakly connected component, or something else is the designer's *reachable family* is not stated; both are stored.
- **The upward link.** A mined family is linked toward the initial position by backtracing under optimal play into materials with
  more pieces: positions of a larger material from which optimal play reaches a position of the mined family by a capture. That
  step needs data for the larger material. Where the larger material is within the tables the same process applies. Beyond them it
  is the automation of the pruning mechanism, whose leaves are the certified entries (survey §4f, the proof object), and which is
  not specified here.
- **A test of the automation.** On every material where the tablebase has the answer, the pruning mechanism's verdicts can be
  compared with the tables position by position, so the automation can be checked before it is trusted on materials the tables do
  not reach.
- **The 50-move rule** enters where the values are read, unless the calibration is no limit (§1).

## 7. The order of work

As the designer states it (§1): mine all the Syzygy data the machine can handle; have the boundary board state catalog and the
reachable families from that mining; then automate the process off that basis with the pruning mechanism, matching the primitives
afterwards. This agrees with survey §4h (the order of work) and §4f (what is cheap).

## 8. Scale

No estimate of the size of any material, table or run is recorded here. The scale is to be measured by the designer's first runs.

## 9. Not decided

- Whether to store the edges, the losing moves and the refutation distances (§5; for a mined tablebase material, `boundary_board_states_start_selection.md` §2a step 11 keeps them and governs).
- Which components are the reachable families (§6).
- The fields of an entry of the boundary board state certification catalog; none is proposed.
- How the upward link is carried out beyond the tables (§6).
- The other angle the designer has said is under consideration.

Settled, and removed from this list: whether the boundary criterion tests the opponent's losing deviation. It does, by `boundary_board_states.md`
§14 item 8 (a losing deviation for each side, a recorded property since the revision of 6 November 2026), evaluated along the anchoring trajectory and certified locally where it exists within the scope
(`boundary_board_states_start_selection.md` §2c).

## 10. Files

The designer's own tablebase files, solver and validator are the designer's. No run of the process is recorded here. The procedure of §3 is specific to the pieces named at each step (step 2 assumes a
pawnless material; other materials need their own move generation).

## 11. Provenance

**The designer's:** everything marked as a statement in §1 and §6. **This file's:** the steps of §3 as generalized, the terms
*interior* and the realization classes, the readings of §2, §6 and §8, and the list of §9.
