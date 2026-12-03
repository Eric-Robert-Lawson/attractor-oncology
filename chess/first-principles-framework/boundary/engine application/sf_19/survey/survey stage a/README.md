# Survey code, stage A: how to run

Stage A covers steps 1 to 3 of the plan: board states as numbers with folding, the numbered conditions, and the spigot function and its inverse. It holds no priors, walks nothing back, certifies nothing and plays no move. It starts no search.

**The generator and spigot here are a demonstration of principle, not a requirement of the survey's code.** In the approach the generator and its configuration are hosted outside the storage window, so they are not a burden in it, and are fetched part-wise. This code does not do that: it runs in memory, in one process. What the demonstration is for is to show how the principle works, and to put numbers on each part so the cost model can weigh it. The composition used is a placeholder of an integrated specification (survey goal statement 67). Every file that carries it says so at its head.

No change to the engine or the bridge. Four files go in a new folder, `src/goals/priors/`, so the files of the 29 November survey are not touched. They need the engine you already built with the final bridge patch and `goals=yes`. No tablebase files are needed.

## 1. Copy and build

From the folder that holds the unzipped `goals` folder:

```
SF="$HOME/path/to/Stockfish"
cp -R goals/priors "$SF/src/goals/"
cd "$SF/src"
make goal GOAL=goals/priors/krvk.cpp goals=yes
```

## 2. Run

```
printf 'setoption name GoalFile value goals/priors/krvk.so\nquit\n' | ./stockfish 2>&1 | tee stageA_output.txt
```

It takes a few seconds. The last lines are `result PASS failures 0` and `GoalFile: goals/priors/krvk.so in use`. If you see `FAIL`, or `make` shows an error, send me the output.

## 3. The independent check

`check.py` shares no code with the goal files. It takes the rules from python-chess, finds the mates and stalemates itself, numbers and folds with its own copy of the scheme, recomputes the ledger's figures, and compares every one with the engine's output.

```
pip3 install chess
python3 check.py stageA_output.txt          # KRvK, about 10 seconds
python3 check.py --all stageA_output.txt    # all four boundaries, about 30 seconds
```

Run it from the folder that holds `check.py`, with the path to `stageA_output.txt` as written above (it is in `src`). It ends with `PASS` or `FAIL`.

## 4. Send me

`stageA_output.txt`, and the last lines of what `check.py` printed.

## What the goal file does

| Step | What it checks |
|---|---|
| Numbering (`boundary.h`) | Every legal board state, with either side to move, is folded and the number is converted back, both ways. Every orientation of a board state folds to the same number. The numbers that name a representative are exactly the ones met. |
| Conditions (`conditions.h`, `krvk.h`) | The nets generate the numbered list. The engine's own rules (its move generator and its check test) say which board states, with Black to move, are mate and which are stalemate, over every placement. The two sets must be the same, over every orientation. |
| Spigot (`conditions.h`) | Number to condition and condition to number, at each depth of stored configuration, for every condition and every orientation of it. A number past the end is refused. A board state that is not a condition is refused. |
| Ledger (`krvk.cpp`) | The measured size of each part, and where the approach puts it. Below. |

It does this for KRvK, which is the stage, and for KQvK, KBvK and KNvK, which are the same code with another unit in the configuration. The other three are there for the scaling rows only.

## The ledger: what is in the storage window and what is not

The question this answers is whether the approach's parts cost less than what they replace, and how that changes from one boundary to the next. Each line is one part, in bits. The two columns say where the example keeps it and where the approach puts it, as the documents state it. In the example everything is in memory, so the example does not test the difference. It measures each part so the difference can be costed.

| Part | KRvK, bits | In this example | In the approach |
|---|---|---|---|
| The full list of conditions (36 entries of 18 bits) | 648 | in the window, kept and denoted (empirical record statement 10) | not stored; generated when needed (survey 41, 42) |
| Configuration, counts at depth 1 | 10 | in the window | stored with the generator, outside the window (survey 41, 45, 47) |
| Configuration, counts at depth 2 | 80 | in the window | the same |
| Configuration, counts at depth 3 | 112 | in the window | the same |
| The numbering's king-pair table (462 entries of 12 bits) | 5,544 | in the window | belongs to the boundary's configuration, with the generator, outside the window |
| Priors | 0 | none | in the window |
| Generator code | not bits, see below | the loaded goal file | hosted outside the window |

**How the figures are counted.** An entry of the list is three squares of 6 bits. A level of the configuration is a count for each node of the structure (net, netted king square, pair of kings), each sized by the largest value held. At depth 3 only the non-empty regions are held, each with its region index. A stored depth holds only its deepest level, since the levels above are sums of it. The generator's work is the number of times a net is resolved to find one answer.

**Generator code.** Sizes are for you to read from the files, since code is not counted in bits here:

```
wc -c goals/priors/boundary.h goals/priors/conditions.h goals/priors/krvk.h goals/priors/krvk.cpp
ls -l "$SF/src/goals/priors/krvk.so"
```

Here they are 6,419, 13,528, 1,518 and 15,681 bytes. The `.so` is 172,312 bytes on Linux, and it is the size of the whole demonstration goal file, with the checks and the standard library parts they use, so it is not the size of the generator.

### How it grows from one boundary to the next (measured here)

The same code with another unit in the configuration. Bits of configuration at each stored depth, against the full list, and the generator's work to find one answer.

| Boundary | Conditions folded | Over every orientation | Full list | Depth 1 | Depth 2 | Depth 3 | Work at depth 0, 1, 2, 3 |
|---|---|---|---|---|---|---|---|
| KRvK | 36 | 284 | 648 | 10 | 80 | 112 | 930, 130, 13, 1 |
| KQvK | 155 | 1,236 | 2,790 | 14 | 140 | 1,035 | 1,229, 139, 18, 1 |
| KBvK | 17 | 136 | 306 | 10 | 80 | 70 | 1,377, 97, 10, 1 |
| KNvK | 5 | 40 | 90 | 6 | 60 | 26 | 1,353, 73, 9, 1 |

What these four points show, and what they do not:

- **Four small points are a shape, not a scaling law.** Nothing here says what happens at a boundary with pawns or with millions of conditions.
- **Depth 2 stays small.** It is 60 to 140 bits across the four, while the full list goes from 90 to 2,790 bits. Its work per answer is 9 to 18 net resolutions.
- **Depth 3 grows with the list.** It tracks the number of non-empty regions: 1,035 bits for KQvK against 112 for KRvK. Its work per answer is one resolution.
- **The numbering table is the largest part at this size.** The 462-entry king-pair table is 5,544 bits, which is 8.6 times the whole KRvK list. It is the same table for all four boundaries, and it is computed when the goal loads, so it could be computed on demand instead of held. This is a replaceable detail of the numbering (choice C2). If it were held in the window, stage A would show no saving at this size.

## What was checked here

Linux, g++ 13, no network file (nothing here needs a search). Move results are not part of stage A.

| Check | Result |
|---|---|
| Builds with g++ with the engine's own warning flags | no warnings |
| Clang syntax check with `-Wall -Wextra -Wshadow -pedantic` | no warnings |
| `krvk.so` run inside the engine, all four boundaries | `result PASS failures 0`, about 2 seconds |
| `check.py --all` against that output | every figure agrees, `PASS` |
| KRvK: legal board states, folded representatives, and the two sides | 399,112, 50,015, 21,959 and 28,056, as in the 29 November survey |
| KRvK: mates and stalemates over every orientation, by the engine, by python-chess and by the generator | 216 and 68 in all three |
| Spigot and inverse, every depth | no failures |
| The generator's work figures against the 30 November scratch script | the same |
| A deliberately broken generator (the king's own coverage left out) | `FAIL`, 1,224 failures, so the checks can fail |
| `check.py` against output with one figure changed | `FAIL` |

Not checked here: the build on macOS, and `bench` (it needs the network file). The engine is not changed by this code, so `bench` on your build should still give 2497913.

## Results

| Run | Where | Outcome |
|---|---|---|
| `krvk.so`, all four boundaries | session, Linux | `PASS`, output in `session_output.txt` |
| `check.py --all` against it | session, Linux | `PASS` |
| `krvk.so`, all four boundaries | your machine | |
| `check.py --all` against it | your machine | |

## Things to know when reading the output

- **The list has 36 entries and the plan says 284.** The generator makes one entry for each fold class, which is how the survey folds board states (survey 17). The 284 is what those 36 become over every orientation, 216 mates and 68 stalemates, and the check confirms both. Which of the two the cost model should count as the list's length is not settled here, and the full list line above uses 36.
- **An entry's net is read off the board.** Mate against stalemate is decided by whether the netted king's square is attacked, so the list does not store it.
- **The capture of the unit by the netted king is not generated,** because the rules already decide it (record statement 11).
