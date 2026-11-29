   Base: Stockfish 19, tag sf_19, commit edb0d9d, unchanged
   Apply, from the Stockfish folder: git apply <path>/stage1.patch
   Build, from src:
     make objclean
     make -j 4 build goals=yes
     make goal GOAL=goals/empty_goal.cpp goals=yes
   Result: goal loads, bench 2497913 (MacBook Air, 29 November 2026)


Machine running bench for benchmark on speed:

===========================
Total time (ms) : 1342
Nodes searched  : 2497913
Nodes/second    : 1861336

===========================
Total time (ms) : 1353
Nodes searched  : 2497913
Nodes/second    : 1846203

===========================
Total time (ms) : 1353
Nodes searched  : 2497913
Nodes/second    : 1846203

===========================
Total time (ms) : 1355
Nodes searched  : 2497913
Nodes/second    : 1843478
