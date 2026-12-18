"""Maze shortest-path solver for the make.fun input/output layout.

Strategy
--------
Two exact searches share one padded byte-grid representation:

* :func:`bibfs` -- bidirectional breadth-first search, used for dense
  mazes and as the universal fallback.
* :func:`astar` -- A* with a Manhattan heuristic and a bucket queue,
  used first on large, sparse mazes where the optimum usually stays
  close to the Manhattan distance.  Expansion / f-growth caps make it
  bail out (returning ``None``) on barrier or no-path mazes, where
  scanning the whole grid would waste the advantage.

:func:`solve` picks between them from the wall density; :func:`main`
handles the ``MAKEFUN_INPUT_DIR`` / ``MAKEFUN_OUTPUT_DIR`` file layout.
"""

import os

# ---------------------------------------------------------------------------
# Grid encoding
# ---------------------------------------------------------------------------
# Translate maze bytes to a padded byte grid: wall/newline -> 1, open -> 0.
# Keeping the newline as a wall column (width C+1) plus a wall row above and
# below means neighbour checks need no bounds tests and never wrap around.
_t = bytearray([1] * 256)
for _c in b".SE":
    _t[_c] = 0
TABLE = bytes(_t)
del _t, _c


def make_grid(chunk, width):
    """Return ``chunk`` translated via TABLE, framed by wall padding."""
    grid = bytearray(b"\x01" * width)
    grid += chunk.translate(TABLE)
    grid += b"\x01" * (width + 1)
    return grid


# ---------------------------------------------------------------------------
# Bidirectional BFS (dense mazes / fallback)
# ---------------------------------------------------------------------------
def bibfs(chunk, width, start, end):
    """Bidirectional BFS, expanding the smaller frontier one level at a time.

    Cells are marked 2 (from S) or 3 (from E). The first time an expansion
    steps onto a cell marked by the other side, that cell must still be in
    the other side's current frontier (had it been expanded earlier, it
    would have claimed this cell or met then), so the total distance is
    exactly da + db where da/db are the two frontier depths.
    """
    grid = make_grid(chunk, width)
    grid[start] = 2
    grid[end] = 3
    fa = [start]  # frontier from S, at depth da
    fb = [end]  # frontier from E, at depth db
    da = db = 0
    w = width
    while fa and fb:
        if len(fa) <= len(fb):
            # Expand the S side by one level.
            nf = []
            append = nf.append
            da += 1
            for p in fa:
                q = p - 1
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return da + db
                q = p + 1
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return da + db
                q = p - w
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return da + db
                q = p + w
                v = grid[q]
                if v == 0:
                    grid[q] = 2
                    append(q)
                elif v == 3:
                    return da + db
            fa = nf
        else:
            # Expand the E side by one level.
            nf = []
            append = nf.append
            db += 1
            for p in fb:
                q = p - 1
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return da + db
                q = p + 1
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return da + db
                q = p - w
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return da + db
                q = p + w
                v = grid[q]
                if v == 0:
                    grid[q] = 3
                    append(q)
                elif v == 2:
                    return da + db
            fb = nf
    return -1


# ---------------------------------------------------------------------------
# A* with a bucket queue (large, sparse mazes)
# ---------------------------------------------------------------------------
def astar(chunk, width, start, end, manhattan, cap, curlimit):
    """A* with Manhattan heuristic and a bucket queue (Dial's algorithm).

    f = g + h only ever stays level or rises by 2 per step, so buckets
    indexed by f - manhattan replace a heap; LIFO order within a bucket
    dives toward the goal. Entries pack (g, cell) into one int.
    Returns None if expansions or f-growth exceed the given limits, in
    which case the caller falls back to bidirectional BFS (this guards
    against barrier/no-path mazes where A* would scan the whole grid).
    """
    grid = make_grid(chunk, width)
    er, ec = divmod(end, width)
    dist = [1000000000] * len(grid)
    dist[start] = 0
    buckets = [[start]]
    cur = 0
    exp = 0
    remaining = 1
    w = width
    while remaining:
        while not buckets[cur]:
            cur += 1
            if cur > curlimit:
                return None
        entry = buckets[cur].pop()
        remaining -= 1
        p = entry & 1048575
        g = entry >> 20
        if p == end:
            return g
        if g != dist[p]:
            continue
        grid[p] = 2  # closed: never relax this cell again
        exp += 1
        if exp > cap:
            return None
        r, c = divmod(p, w)
        ng = g + 1
        base = ng << 20
        # A step toward E keeps f (same bucket); a step away raises f by 2.
        q = p - 1
        if grid[q] == 0 and ng < dist[q]:
            dist[q] = ng
            idx = cur if c > ec else cur + 2
            if idx >= len(buckets):
                buckets.extend([] for _ in range(idx - len(buckets) + 1))
            buckets[idx].append(base | q)
            remaining += 1
        q = p + 1
        if grid[q] == 0 and ng < dist[q]:
            dist[q] = ng
            idx = cur if c < ec else cur + 2
            if idx >= len(buckets):
                buckets.extend([] for _ in range(idx - len(buckets) + 1))
            buckets[idx].append(base | q)
            remaining += 1
        q = p - w
        if grid[q] == 0 and ng < dist[q]:
            dist[q] = ng
            idx = cur if r > er else cur + 2
            if idx >= len(buckets):
                buckets.extend([] for _ in range(idx - len(buckets) + 1))
            buckets[idx].append(base | q)
            remaining += 1
        q = p + w
        if grid[q] == 0 and ng < dist[q]:
            dist[q] = ng
            idx = cur if r < er else cur + 2
            if idx >= len(buckets):
                buckets.extend([] for _ in range(idx - len(buckets) + 1))
            buckets[idx].append(base | q)
            remaining += 1
    return -1


# ---------------------------------------------------------------------------
# Dispatch + file I/O
# ---------------------------------------------------------------------------
def solve(chunk):
    """Shortest S->E distance for one maze chunk, or -1 if unreachable."""
    nl = chunk.find(b"\n")
    cols = len(chunk) if nl < 0 else nl
    rows = chunk.count(b"\n") + 1
    cells = rows * cols
    walls = chunk.count(b"#")
    width = cols + 1
    start = width + chunk.find(b"S")
    end = width + chunk.find(b"E")
    sr, sc = divmod(start, width)
    er, ec = divmod(end, width)
    manhattan = abs(sr - er) + abs(sc - ec)
    if walls == 0:
        return manhattan
    # Low wall density: the shortest path usually stays near the Manhattan
    # distance and A* explores a narrow band. Dense mazes (perfect mazes,
    # serpentines) go straight to bidirectional BFS.
    if cells > 4096 and walls * 100 <= cells * 32:
        ans = astar(
            chunk,
            width,
            start,
            end,
            manhattan,
            cap=6000 + cells // 12,
            curlimit=192 + manhattan // 8,
        )
        if ans is not None:
            return ans
    return bibfs(chunk, width, start, end)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    # Sorted listing: pick the input deterministically if several files
    # are present, and avoid a second listdir call for the fallback.
    entries = sorted(os.listdir(in_dir))
    name = next((e for e in entries if e.endswith(".in")), entries[0])
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    chunks = data.split(b"\n\n")
    if chunks[-1].endswith(b"\n"):
        chunks[-1] = chunks[-1][:-1]
    answers = [solve(chunk) for chunk in chunks if chunk]
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as fh:
        fh.write(("\n".join(map(str, answers)) + "\n").encode())


if __name__ == "__main__":
    main()
