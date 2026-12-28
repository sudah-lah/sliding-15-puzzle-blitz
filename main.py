"""Sliding 15-Puzzle Blitz solver.

Exact A* search guided by additive (disjoint) pattern databases.
The 15 tiles are split into three groups of five
({1,2,5,6,9}, {3,4,7,8,12}, {10,11,13,14,15}); table.txt holds, for
each group, the fewest moves of that group's tiles needed to bring
them home (blank moves through other tiles are free in a group's
table, so the three values add up to an admissible bound), minus the
group's Manhattan distance, minimised over blank positions inside
the blank's 2x2 quadrant.  The same tables are read a second time
under transposition of the board, giving a second division of the
tiles; the bound is Manhattan distance plus the larger of the two
divisions' residual sums.  A* expands boards in order of
(moves made + bound), deepest first on ties, and a board reached
again with fewer moves is reopened, so the first time the solved
board is expanded its move count is proven minimal.
"""

import base64
import heapq
import os
import sys
import zlib

# Neighbour cells of each cell.
ADJ = []
for _c in range(16):
    _r, _col = _c // 4, _c % 4
    _a = []
    if _r > 0:
        _a.append(_c - 4)
    if _r < 3:
        _a.append(_c + 4)
    if _col > 0:
        _a.append(_c - 1)
    if _col < 3:
        _a.append(_c + 1)
    ADJ.append(tuple(_a))

# MANH[tile][cell]: Manhattan distance of tile from its home cell.
MANH = [[0] * 16]
for _t in range(1, 16):
    _hr, _hc = (_t - 1) // 4, (_t - 1) % 4
    MANH.append([abs(_c // 4 - _hr) + abs(_c % 4 - _hc) for _c in range(16)])

# Division 1 groups; a tile's slot shift inside its group's packed
# pattern index (five 4-bit cell numbers).
GROUPS = ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15))
GI1 = [0] * 16
SH1 = [0] * 16
for _gi, _tiles in enumerate(GROUPS):
    for _i, _t in enumerate(_tiles):
        GI1[_t] = _gi
        SH1[_t] = 4 * (4 - _i)

# Division 2 is division 1 read on the transposed board: tile t of
# division 2 occupies the slot of its transposed label in division 1,
# and its stored cell is the transposed cell.
GI2 = [0] * 16
SH2 = [0] * 16
for _gi, _tiles in enumerate(GROUPS):
    for _i, _t in enumerate(_tiles):
        _r, _c = (_t - 1) // 4, (_t - 1) % 4
        _dt = _c * 4 + _r + 1
        GI2[_dt] = _gi
        SH2[_dt] = 4 * (4 - _i)

TCELL = [(c % 4) * 4 + c // 4 for c in range(16)]
QUAD = [(c // 8) * 2 + ((c % 4) // 2) for c in range(16)]


def load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "table.txt")
    with open(path, "rb") as fh:
        raw = zlib.decompress(base64.b64decode(fh.read()))
    size = 1 << 22  # 2 quadrant bits + 20 pattern bits per group
    return (raw[0:size], raw[size:2 * size], raw[2 * size:3 * size])


TABS = load_tables()
TA, TB, TC = TABS

# TRANS[blank] is a list of (neighbour, constants-by-tile).  The
# constants for sliding tile t from neighbour into blank are packed
# once so the search loop only unpacks a tuple per child.
TRANS = []
for _blank in range(16):
    _lst = []
    for _nb in ADJ[_blank]:
        _by_tile = [None] * 16
        for _t in range(1, 16):
            _gi1 = GI1[_t]
            _gi2 = GI2[_t]
            _delta1 = (_blank - _nb) << SH1[_t]
            _delta2 = (TCELL[_blank] - TCELL[_nb]) << SH2[_t]
            _by_tile[_t] = (
                (1 << (_blank << 2)) - (1 << (_nb << 2)),
                MANH[_t][_blank] - MANH[_t][_nb],
                _delta1 << (20 * _gi1), 20 * _gi1, _delta1 << 2, TABS[_gi1],
                _delta2 << (20 * _gi2), 20 * _gi2, _delta2 << 2, TABS[_gi2],
                QUAD[_nb] == QUAD[_blank], QUAD[_blank], QUAD[_nb],
                QUAD[TCELL[_nb]] == QUAD[TCELL[_blank]],
                QUAD[TCELL[_blank]], QUAD[TCELL[_nb]],
            )
        _lst.append((_nb, _by_tile))
    TRANS.append(_lst)


def solve(board):
    """Fewest single-tile slides solving one board (list of 16 ints)."""
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    manh = 0
    for t in range(1, 16):
        manh += MANH[t][pos[t]]
    if manh == 0:
        return 0
    blank = pos[0]
    pidx1 = [0, 0, 0]
    pidx2 = [0, 0, 0]
    for t in range(1, 16):
        pidx1[GI1[t]] |= pos[t] << SH1[t]
        pidx2[GI2[t]] |= TCELL[pos[t]] << SH2[t]
    pk1 = pidx1[0] | (pidx1[1] << 20) | (pidx1[2] << 40)
    pk2 = pidx2[0] | (pidx2[1] << 20) | (pidx2[2] << 40)
    q1 = QUAD[blank]
    q2 = QUAD[TCELL[blank]]
    ps1 = TA[(pidx1[0] << 2) | q1] + TB[(pidx1[1] << 2) | q1] + TC[(pidx1[2] << 2) | q1]
    ps2 = TA[(pidx2[0] << 2) | q2] + TB[(pidx2[1] << 2) | q2] + TC[(pidx2[2] << 2) | q2]
    key = 0
    for i, t in enumerate(board):
        key |= t << (4 * i)
    bound = manh + (ps1 if ps1 > ps2 else ps2)
    heap = [(bound, 0, key, blank, manh, pk1, ps1, pk2, ps2)]
    seen = {key: 0}
    seen_get = seen.get
    push = heapq.heappush
    pop = heapq.heappop
    trans = TRANS
    ta, tb, tc = TA, TB, TC
    while heap:
        _f, negg, key, blank, manh, pk1, ps1, pk2, ps2 = pop(heap)
        g = -negg
        if seen_get(key, 1000) < g:
            continue
        if manh == 0:
            return g
        ng = g + 1
        for nb, by_tile in trans[blank]:
            t = (key >> (nb << 2)) & 15
            (kf, dm, dpk1, gsh1, delta1, tab1, dpk2, gsh2, delta2, tab2,
             q1same, base1, nbase1, q2same, base2, nbase2) = by_tile[t]
            nkey = key + t * kf
            old = seen_get(nkey)
            if old is not None and old <= ng:
                continue
            seen[nkey] = ng
            nmanh = manh + dm
            npk1 = pk1 + dpk1
            if q1same:
                o = (((pk1 >> gsh1) & 0xFFFFF) << 2) | base1
                nps1 = ps1 + tab1[o + delta1] - tab1[o]
            else:
                nps1 = (ta[((npk1 & 0xFFFFF) << 2) | nbase1]
                        + tb[(((npk1 >> 20) & 0xFFFFF) << 2) | nbase1]
                        + tc[(((npk1 >> 40) & 0xFFFFF) << 2) | nbase1])
            npk2 = pk2 + dpk2
            if q2same:
                o = (((pk2 >> gsh2) & 0xFFFFF) << 2) | base2
                nps2 = ps2 + tab2[o + delta2] - tab2[o]
            else:
                nps2 = (ta[((npk2 & 0xFFFFF) << 2) | nbase2]
                        + tb[(((npk2 >> 20) & 0xFFFFF) << 2) | nbase2]
                        + tc[(((npk2 >> 40) & 0xFFFFF) << 2) | nbase2])
            best = nps1 if nps1 > nps2 else nps2
            push(heap, (ng + nmanh + best, -ng, nkey, nb, nmanh,
                        npk1, nps1, npk2, nps2))
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isdir(in_dir):
        names = [n for n in sorted(os.listdir(in_dir)) if n.endswith(".in")]
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        answers = [solve(nums[i:i + 16]) for i in range(0, len(nums), 16)]
        os.makedirs(out_dir, exist_ok=True)
        out_name = names[0][:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "wb") as fh:
            fh.write("".join("%d\n" % a for a in answers).encode())
    else:
        # Local fallback only: the grader always mounts the input
        # directory, so this branch never runs there.
        nums = list(map(int, sys.stdin.buffer.read().split()))
        answers = [solve(nums[i:i + 16]) for i in range(0, len(nums), 16)]
        sys.stdout.write("".join("%d\n" % a for a in answers))


if __name__ == "__main__":
    main()
