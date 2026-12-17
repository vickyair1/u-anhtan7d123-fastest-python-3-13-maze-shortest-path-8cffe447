"""Fastest maze shortest-path solver.

Strategy per maze, chosen from cheap statistics (size, wall density,
Manhattan distance) and, where needed, the live frontier size:

* Low wall density (open grids, sparse random walls, pillar lattices,
  rooms with doors): breadth-first search over a Python integer used as a
  bit set, one bit per cell.  Each level is a handful of big-integer
  shifts/ors done in C, so a level costs far less than visiting every
  frontier cell in Python.  If the frontier stays tiny for many levels
  the maze is really a long corridor (serpentine), where bit-set levels
  would be wasted on the whole grid; the search then falls back to a
  plain cell BFS.
* Checkerboard mazes (perfect and looped mazes: rooms on one parity
  class, wall pillars on the opposite class, connectors between rooms):
  compress to the room graph, a quarter of the cells.  Loopy room graphs
  are searched with the bit-set method on rooms; tree-like room graphs
  (a perfect maze, whose diameter can be thousands of rooms) are searched
  with a bidirectional cell BFS over rooms.
* Everything else (dense walls, small mazes, thin grids): bidirectional
  or plain level BFS over a bytearray grid padded with a wall border, so
  neighbour checks need no bounds tests.  Visited marks use bit flags:
  open=3, visited-from-S=1, visited-from-E=2, wall=0, so expanding one
  side needs a single bit test for most neighbours.
"""

import os

# Byte translation tables (built once at import).
_TAB_OPEN1 = bytes(1 if i in (46, 83, 69) else 0 for i in range(256))
_TAB_OPEN3 = bytes(3 if i in (46, 83, 69) else 0 for i in range(256))
_TAB_BIT = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))
_TAB_CONN = bytes(0 if i == 35 else 1 for i in range(256))


def _uni(m, s, sp, ep):
    """Plain level BFS.  m: maze bytes (no trailing LF), s: stride."""
    g = bytearray(s) + bytearray(m.translate(_TAB_OPEN1)) + bytearray(s)
    sp += s
    ep += s
    g[sp] = 0
    fa = [sp]
    nxt = []
    d = 0
    while fa:
        d += 1
        ap = nxt.append
        for u in fa:
            v = u - s
            if g[v]:
                g[v] = 0
                ap(v)
            v = u + s
            if g[v]:
                g[v] = 0
                ap(v)
            v = u - 1
            if g[v]:
                g[v] = 0
                ap(v)
            v = u + 1
            if g[v]:
                g[v] = 0
                ap(v)
        if not g[ep]:
            return d
        fa, nxt = nxt, fa
        nxt.clear()
    return -1


def _bidir(m, s, sp, ep):
    """Bidirectional level BFS, always expanding the smaller frontier.

    The first time an expansion touches a cell marked by the other side,
    da + db is exactly the shortest length: before the expansion the two
    balls were disjoint, so the answer exceeded da + db, and the touching
    cell gives a path of length da + db.
    """
    g = bytearray(s) + bytearray(m.translate(_TAB_OPEN3)) + bytearray(s)
    sp += s
    ep += s
    g[sp] = 1
    g[ep] = 2
    fa = [sp]
    fb = [ep]
    na = []
    nb = []
    da = 0
    db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            ap = na.append
            for u in fa:
                v = u - s
                x = g[v]
                if x > 1:
                    if x == 2:
                        return da + db
                    g[v] = 1
                    ap(v)
                v = u + s
                x = g[v]
                if x > 1:
                    if x == 2:
                        return da + db
                    g[v] = 1
                    ap(v)
                v = u - 1
                x = g[v]
                if x > 1:
                    if x == 2:
                        return da + db
                    g[v] = 1
                    ap(v)
                v = u + 1
                x = g[v]
                if x > 1:
                    if x == 2:
                        return da + db
                    g[v] = 1
                    ap(v)
            fa, na = na, fa
            na.clear()
        else:
            db += 1
            ap = nb.append
            for u in fb:
                v = u - s
                x = g[v]
                if x & 1:
                    if x == 1:
                        return da + db
                    g[v] = 2
                    ap(v)
                v = u + s
                x = g[v]
                if x & 1:
                    if x == 1:
                        return da + db
                    g[v] = 2
                    ap(v)
                v = u - 1
                x = g[v]
                if x & 1:
                    if x == 1:
                        return da + db
                    g[v] = 2
                    ap(v)
                v = u + 1
                x = g[v]
                if x & 1:
                    if x == 1:
                        return da + db
                    g[v] = 2
                    ap(v)
            fb, nb = nb, fb
            nb.clear()
    return -1


def _bitset(m, s, sp, ep):
    """Bit-set BFS; returns None to request the cell-BFS fallback when the
    frontier stays tiny (long corridor: levels would be wasted)."""
    n = len(m)
    un = int(m.translate(_TAB_BIT), 2)
    f = 1 << (n - 1 - sp)
    ebit = 1 << (n - 1 - ep)
    un ^= f
    d = 0
    while f:
        d += 1
        f = ((f << 1) | (f >> 1) | (f << s) | (f >> s)) & un
        if f & ebit:
            return d
        un ^= f
        if d == 128 and f.bit_count() < 32:
            return None
    return -1


def _room(m, rows, sp, ep):
    """Solve a checkerboard (perfect/looped) maze on its room graph.

    Returns None when the maze does not have the checkerboard structure
    (rooms all open on one parity class, pillars all wall on the other).
    """
    R = len(rows)
    C = len(rows[0])
    sample = rows[:24]
    best = None
    for pr in (0, 1):
        for pc in (0, 1):
            rt = rw = pt = pw = 0
            for ri, row in enumerate(sample):
                if ri % 2 == pr:
                    seg = row[pc::2]
                    rt += len(seg)
                    rw += seg.count(35)
                else:
                    seg = row[pc ^ 1::2]
                    pt += len(seg)
                    pw += seg.count(35)
            if rt and pt:
                score = rw / rt + (1.0 - pw / pt)
                if best is None or score < best[0]:
                    best = (score, pr, pc, rw / rt, pw / pt)
    if best is None or best[3] > 0.05 or best[4] < 0.90:
        return None
    _, pr, pc, _, _ = best
    Rr = (R - pr + 1) // 2
    Cr = (C - pc + 1) // 2
    if Rr < 2 or Cr < 2:
        return None
    room_rows = rows[pr::2]
    wall_rows = rows[pr ^ 1::2]
    if b"".join(r[pc::2] for r in room_rows).count(35):
        return None
    pillars = b"".join(r[pc ^ 1::2] for r in wall_rows)
    if pillars.count(35) != len(pillars):
        return None
    # h[i]: connector right of room i; v[i]: connector below room i.
    h_parts = []
    for r in room_rows:
        seg = r[pc + 1::2]
        if len(seg) < Cr:
            seg += b"#" * (Cr - len(seg))
        h_parts.append(seg[:Cr])
    h = b"".join(h_parts)
    v_parts = [b"#" * Cr] * Rr
    for wi, r in enumerate(wall_rows):
        k = ((pr ^ 1) + 2 * wi - pr - 1) // 2
        if 0 <= k < Rr:
            seg = r[pc::2]
            if len(seg) < Cr:
                seg += b"#" * (Cr - len(seg))
            v_parts[k] = seg[:Cr]
    v = b"".join(v_parts)
    nrooms = Rr * Cr
    s = C + 1
    sr, sc = divmod(sp, s)
    er, ec = divmod(ep, s)

    def pos(r, c):
        # (adjacent room indices, extra moves to reach them / from them)
        if r % 2 == pr and c % 2 == pc:
            return [((r - pr) // 2) * Cr + (c - pc) // 2], 0
        if r % 2 == pr:  # horizontal connector
            rr = (r - pr) // 2
            out = [rr * Cr + cc for cc in ((c - pc - 1) // 2, (c - pc + 1) // 2)
                   if 0 <= cc < Cr]
            return out, 1
        if c % 2 == pc:  # vertical connector
            cc = (c - pc) // 2
            out = [rr * Cr + cc for rr in ((r - pr - 1) // 2, (r - pr + 1) // 2)
                   if 0 <= rr < Rr]
            return out, 1
        return None, 0

    starts, d0 = pos(sr, sc)
    targets, extra = pos(er, ec)
    if starts is None or targets is None or not starts or not targets:
        return None
    for t in targets:
        if t in starts:
            return d0 + extra

    open_edges = (len(h) - h.count(35)) + (len(v) - v.count(35))
    # A perfect maze is a tree: open_edges ~= nrooms.  With loops the room
    # diameter collapses and bit-set levels win; on a tree the diameter
    # can be thousands of rooms and bidirectional room BFS wins.
    if open_edges > 1.05 * nrooms:
        hbits = int(h.translate(_TAB_BIT), 2)
        vbits = int(v.translate(_TAB_BIT), 2)
        h_left = hbits >> 1
        v_up = vbits >> Cr
        tbit = 0
        for t in targets:
            tbit |= 1 << (nrooms - 1 - t)
        f = 0
        for t in starts:
            f |= 1 << (nrooms - 1 - t)
        un = ((1 << nrooms) - 1) ^ f
        d = d0
        levels = 0
        while f:
            d += 2
            levels += 1
            f = (((f & hbits) >> 1) | ((f & h_left) << 1)
                 | ((f & vbits) >> Cr) | ((f & v_up) << Cr)) & un
            if f & tbit:
                return d + extra
            un ^= f
            if levels == 1500:
                break
        else:
            return -1
        # Diameter far larger than the loopiness suggested: fall through
        # to the bidirectional room search below.

    hb = bytearray(h.translate(_TAB_CONN))
    vb = bytearray(v.translate(_TAB_CONN))
    state = bytearray(b"\x03" * nrooms)
    for t in starts:
        state[t] = 1
    for t in targets:
        state[t] = 2
    fa = list(starts)
    fb = list(targets)
    na = []
    nb = []
    da = d0
    db = extra
    while fa and fb:
        if len(fa) <= len(fb):
            da += 2
            ap = na.append
            for u in fa:
                if hb[u]:
                    w = u + 1
                    x = state[w]
                    if x > 1:
                        if x == 2:
                            return da + db
                        state[w] = 1
                        ap(w)
                if u % Cr and hb[u - 1]:
                    w = u - 1
                    x = state[w]
                    if x > 1:
                        if x == 2:
                            return da + db
                        state[w] = 1
                        ap(w)
                if vb[u]:
                    w = u + Cr
                    x = state[w]
                    if x > 1:
                        if x == 2:
                            return da + db
                        state[w] = 1
                        ap(w)
                if u >= Cr and vb[u - Cr]:
                    w = u - Cr
                    x = state[w]
                    if x > 1:
                        if x == 2:
                            return da + db
                        state[w] = 1
                        ap(w)
            fa, na = na, fa
            na.clear()
        else:
            db += 2
            ap = nb.append
            for u in fb:
                if hb[u]:
                    w = u + 1
                    x = state[w]
                    if x & 1:
                        if x == 1:
                            return da + db
                        state[w] = 2
                        ap(w)
                if u % Cr and hb[u - 1]:
                    w = u - 1
                    x = state[w]
                    if x & 1:
                        if x == 1:
                            return da + db
                        state[w] = 2
                        ap(w)
                if vb[u]:
                    w = u + Cr
                    x = state[w]
                    if x & 1:
                        if x == 1:
                            return da + db
                        state[w] = 2
                        ap(w)
                if u >= Cr and vb[u - Cr]:
                    w = u - Cr
                    x = state[w]
                    if x & 1:
                        if x == 1:
                            return da + db
                        state[w] = 2
                        ap(w)
            fb, nb = nb, fb
            nb.clear()
    return -1


def solve(m):
    if m.endswith(b"\n"):
        m = m[:-1]
    w = m.find(10)
    if w < 0:  # single row
        s = len(m) + 1
        m = m + b"\n"
        rows = 1
        cols = s - 1
    else:
        s = w + 1
        cols = w
        rows = (len(m) + 1) // s
    sp = m.find(83)
    ep = m.find(69)
    n = len(m)
    if n < 2500 or rows <= 2 or cols <= 2:
        return _uni(m, s, sp, ep)
    density = m.count(35) / n
    if density == 0:
        # No walls at all: a monotone row/column walk always reaches E,
        # so the shortest path is exactly the Manhattan distance.  This
        # skips ~diameter bit-set levels on large open grids.
        sr, sc = divmod(sp, s)
        er, ec = divmod(ep, s)
        return abs(sr - er) + abs(sc - ec)
    if 0.36 < density < 0.64 and rows >= 20 and cols >= 20:
        ans = _room(m, m.split(b"\n"), sp, ep)
        if ans is not None:
            return ans
        return _bidir(m, s, sp, ep)
    if density <= 0.36:
        sr, sc = divmod(sp, s)
        er, ec = divmod(ep, s)
        if abs(sr - er) + abs(sc - ec) < 40:
            return _bidir(m, s, sp, ep)
        ans = _bitset(m, s, sp, ep)
        if ans is None:  # long corridor in disguise
            return _uni(m, s, sp, ep)
        return ans
    return _bidir(m, s, sp, ep)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answers = [str(solve(m)) for m in data.split(b"\n\n")]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
