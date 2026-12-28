# Sliding 15-Puzzle Blitz

![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)
![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/sudah-lah/sliding-15-puzzle-blitz/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/sudah-lah/sliding-15-puzzle-blitz/reward.svg)

Entry for the make.fun bounty
[Sliding 15-Puzzle Blitz: Fastest Solver](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012):
for each 4x4 sliding puzzle board in the input file, output the fewest
single-tile slides that solve it, as fast as possible.

`main.py` runs an exact A* search. The bound is the Manhattan distance
plus additive (disjoint) pattern-database residuals for three groups
of five tiles ({1,2,5,6,9}, {3,4,7,8,12}, {10,11,13,14,15}), read
from the precomputed tables in `table.txt` (base64, deflated), and the
same tables are read a second time under transposition of the board
for a second division of the tiles. Boards are expanded in order of
moves made plus bound, deepest first on ties, and a board reached
again with fewer moves is reopened, so the answer is proven minimal
by the search itself.
