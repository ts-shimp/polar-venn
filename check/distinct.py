"""Count diagrams that are different up to isomorphism.
Usage: python3 check/distinct.py n file [file ...]

Two crossing sequences draw the same diagram when they differ by
  - the starting point of the sector (cyclic shift), and
  - the order of crossings that do not touch (levels differing by 2 or more).
Mirror image reverses the sequence; exchanging the poles by a half-turn reverses it and replaces
j by n-j. Each diagram gets a canonical form that is the same for all of these, and for any
relabelling of the curves (the sequence never mentions labels)."""
import heapq, sys


def neighbours(n, s):
    """For each crossing, the next crossing on the same or an adjacent level, going round the
    repeated sector, as (index in sector, number of sector boundaries passed)."""
    L = len(s)
    succ = []
    for i in range(L):
        e = []
        for level in (s[i] - 1, s[i], s[i] + 1):
            if 1 <= level < n:
                k = i + 1
                while s[k % L] != level:
                    k += 1
                e.append((k % L, k // L))
        succ.append(e)
    return succ


def forms(n, s):
    """Canonical words, one for each outermost crossing (level 1) used as the starting point.

    The crossings of one turn of the sector form a cyclic partial order. Starting from a crossing c
    on level 1, take everything that is after or equal to c but not after its next copy; this set
    does not depend on how the sector was cut. Its smallest topological order is the word."""
    L = len(s)
    succ = neighbours(n, s)
    out = []
    for c in range(L):
        if s[c] != 1:
            continue
        # lowest copy of every crossing that lies above copy 0 of c
        low = [None] * L
        heap = [(0, c)]
        while heap:
            d, i = heapq.heappop(heap)
            if low[i] is not None:
                continue
            low[i] = d
            for k, w in succ[i]:
                if low[k] is None:
                    heapq.heappush(heap, (d + w, k))
        # smallest topological order of the chosen copies
        indeg = [0] * L
        edges = [[] for _ in range(L)]
        for i in range(L):
            for k, w in succ[i]:
                if low[i] + w == low[k]:
                    edges[i].append(k)
                    indeg[k] += 1
        ready = [(s[i], i) for i in range(L) if indeg[i] == 0]
        heapq.heapify(ready)
        word = []
        while ready:
            j, i = heapq.heappop(ready)
            word.append(j)
            for k in edges[i]:
                indeg[k] -= 1
                if indeg[k] == 0:
                    heapq.heappush(ready, (s[k], k))
        assert len(word) == L
        out.append(tuple(word))
    return out


def canonical(n, s):
    flip = [n - j for j in s]
    return min(w for t in (s, s[::-1], flip, flip[::-1]) for w in forms(n, t))


def read(path):
    return [list(map(int, l.split())) for l in open(path) if l.strip()]


if __name__ == '__main__':
    n = int(sys.argv[1])
    for path in sys.argv[2:]:
        d = read(path)
        print(path, 'diagrams', len(d), 'different', len({canonical(n, s) for s in d}))
