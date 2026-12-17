"""Futoshiki Blitz solver.

Bitmask domains + inequality-chain bounds + queue propagation
(singleton peer elimination, inequality bound tightening, hidden
singles in dirty units) + MRV search with an undo trail.
Standard library only.
"""

import os
import sys

_STRUCTURE = {}
_BIT_VALUE = [0] * 512
for _v in range(1, 9):
    _BIT_VALUE[1 << _v] = _v


def _structure(n):
    """Peers and units for an n x n grid, cached per size."""
    cached = _STRUCTURE.get(n)
    if cached is not None:
        return cached
    m = n * n
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        row = [r * n + cc for cc in range(n) if cc != c]
        col = [rr * n + c for rr in range(n) if rr != r]
        peers.append(row + col)
    units = []
    for r in range(n):
        units.append([r * n + c for c in range(n)])
    for c in range(n):
        units.append([r * n + c for r in range(n)])
    cell_units = [(i // n, n + i % n) for i in range(m)]
    cached = (peers, units, cell_units)
    _STRUCTURE[n] = cached
    return cached


class Solver:
    __slots__ = ("n", "m", "full", "peers", "units", "cell_units",
                 "succ", "pred", "dom", "trail", "degree")

    def __init__(self, n, givens, inequalities):
        self.n = n
        self.m = n * n
        self.full = (1 << (n + 1)) - 2  # bits 1..n
        self.peers, self.units, self.cell_units = _structure(n)
        self.succ = [[] for _ in range(self.m)]
        self.pred = [[] for _ in range(self.m)]
        for a, b in inequalities:  # grid[a] < grid[b]
            self.succ[a].append(b)
            self.pred[b].append(a)
        self.degree = [len(self.succ[i]) + len(self.pred[i])
                       for i in range(self.m)]

        lower, upper = self._chain_bounds()
        dom = [0] * self.m
        for i in range(self.m):
            lo, hi = lower[i], upper[i]
            mask = ((1 << (hi + 1)) - 2) & ~((1 << lo) - 2)
            g = givens[i]
            if g:
                mask &= 1 << g
            dom[i] = mask
        self.dom = dom
        self.trail = []

    def _chain_bounds(self):
        """Longest inequality chain through each cell bounds its value:
        a cell with p predecessors in a chain is at least p + 1, and a
        cell with s successors in a chain is at most n - s."""
        m, succ, pred = self.m, self.succ, self.pred
        lower = [1] * m
        upper = [self.n] * m
        # Kahn topological order; the inequality graph of a solvable
        # puzzle is acyclic.
        indeg = [len(pred[i]) for i in range(m)]
        stack = [i for i in range(m) if indeg[i] == 0]
        order = []
        while stack:
            i = stack.pop()
            order.append(i)
            for s in succ[i]:
                if lower[i] + 1 > lower[s]:
                    lower[s] = lower[i] + 1
                indeg[s] -= 1
                if indeg[s] == 0:
                    stack.append(s)
        if len(order) < m:  # cyclic input: fall back to trivial bounds
            return [1] * m, [self.n] * m
        for i in reversed(order):
            for p in pred[i]:
                if upper[i] - 1 < upper[p]:
                    upper[p] = upper[i] - 1
        return lower, upper

    def _propagate(self, queue, all_units):
        dom, peers, units = self.dom, self.peers, self.units
        succ, pred = self.succ, self.pred
        trail, cell_units = self.trail, self.cell_units
        inqueue = bytearray(self.m)
        for i in queue:
            inqueue[i] = 1
        dirty = bytearray(len(units))
        unit_queue = []
        if all_units:
            for u in range(len(units)):
                dirty[u] = 1
                unit_queue.append(u)
        else:
            for i in queue:
                for u in self.cell_units[i]:
                    if not dirty[u]:
                        dirty[u] = 1
                        unit_queue.append(u)
        def narrow(i, mask):
            """Intersect dom[i] with mask; False on contradiction."""
            old = dom[i]
            new = old & mask
            if new == old:
                return True
            if new == 0:
                return False
            trail.append((i, old))
            dom[i] = new
            if not inqueue[i]:
                inqueue[i] = 1
                queue.append(i)
            for u in cell_units[i]:
                if not dirty[u]:
                    dirty[u] = 1
                    unit_queue.append(u)
            return True

        qi = 0
        while qi < len(queue) or unit_queue:
            while qi < len(queue):
                i = queue[qi]
                qi += 1
                inqueue[i] = 0
                d = dom[i]
                if d == 0:
                    return False
                if d & (d - 1) == 0:
                    # Singleton: remove the value from every peer.
                    keep = ~d
                    for p in peers[i]:
                        if dom[p] & d:
                            if not narrow(p, keep):
                                return False
                # Inequality bounds from this cell's current extremes.
                lo = _BIT_VALUE[d & -d]
                hi = d.bit_length() - 1
                if succ[i]:
                    # successors must exceed lo
                    mask = self.full & ~((1 << (lo + 1)) - 1)
                    for s in succ[i]:
                        if dom[s] & ~mask:
                            if not narrow(s, mask):
                                return False
                if pred[i]:
                    # predecessors must stay below hi
                    mask = (1 << hi) - 2
                    for p in pred[i]:
                        if dom[p] & ~mask:
                            if not narrow(p, mask):
                                return False
            if unit_queue:
                u = unit_queue.pop()
                dirty[u] = 0
                if not self._hidden_singles(units[u], narrow):
                    return False
        return True

    def _hidden_singles(self, unit, narrow):
        n, dom = self.n, self.dom
        count = [0] * (n + 1)
        place = [0] * (n + 1)
        pair_cells = {}
        bit_value = _BIT_VALUE
        for i in unit:
            d = dom[i]
            size = 0
            rest = d
            while rest:
                bit = rest & -rest
                v = bit_value[bit]
                count[v] += 1
                place[v] = i
                size += 1
                rest ^= bit
            if size == 2:
                pair_cells.setdefault(d, []).append(i)
        for v in range(1, n + 1):
            c = count[v]
            if c == 0:
                return False
            if c == 1:
                i = place[v]
                if dom[i] != (1 << v):
                    if not narrow(i, 1 << v):
                        return False
        # Naked pairs: two cells in the unit holding exactly the same
        # two candidates lock those values out of the rest of the unit.
        for d, cells in pair_cells.items():
            if len(cells) > 2:
                return False
            if len(cells) == 2:
                keep = ~d
                for i in unit:
                    if i not in cells and dom[i] & d:
                        if not narrow(i, keep):
                            return False
        return True

    def _undo(self, checkpoint):
        trail, dom = self.trail, self.dom
        while len(trail) > checkpoint:
            i, old = trail.pop()
            dom[i] = old

    def _search(self):
        # MRV: fewest candidates, tie-break on inequality degree.
        dom = self.dom
        best = -1
        best_size = 99
        best_deg = -1
        for i in range(self.m):
            size = dom[i].bit_count()
            if size > 1 and (size < best_size or
                             (size == best_size and
                              self.degree[i] > best_deg)):
                best, best_size, best_deg = i, size, self.degree[i]
                if size == 2 and best_deg >= 4:
                    break
        if best < 0:
            return True
        checkpoint = len(self.trail)
        d = dom[best]
        # Value ordering: try values nearest the domain midpoint first;
        # extreme values are the ones inequality chains usually refute.
        lo = _BIT_VALUE[d & -d]
        hi = d.bit_length() - 1
        mid2 = lo + hi
        bits = []
        while d:
            bit = d & -d
            d ^= bit
            bits.append(bit)
        bits.sort(key=lambda bit: abs(2 * _BIT_VALUE[bit] - mid2))
        for bit in bits:
            self.trail.append((best, dom[best]))
            dom[best] = bit
            if self._propagate([best], False) and self._search():
                return True
            self._undo(checkpoint)
        return False

    def solve(self):
        if not self._propagate(list(range(self.m)), True):
            return None
        if not self._search():
            return None
        return [self.dom[i].bit_length() - 1 for i in range(self.m)]


def solve_batch(data):
    """Parse the whole input (T puzzles) and return output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        inequalities = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            inequalities.append((r1 * n + c1, r2 * n + c2))
        grid = Solver(n, givens, inequalities).solve()
        if grid is None:
            grid = [0] * m
        for r in range(n):
            out_lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    if len(sys.argv) > 1:
        with open(sys.argv[1], "rb") as fh:
            sys.stdout.write(solve_batch(fh.read()))
        return
    data = sys.stdin.buffer.read()
    if data.strip():
        sys.stdout.write(solve_batch(data))
        return
    if os.path.isdir("/input"):
        os.makedirs("/output", exist_ok=True)
        for name in sorted(os.listdir("/input")):
            if not name.endswith(".in"):
                continue
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"),
                      "w") as fh:
                fh.write(result)


if __name__ == "__main__":
    main()
