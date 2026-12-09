"""0/1 Knapsack Blitz solver (exact).

Reads every /input/<id>.in and writes /output/<id>.out, one answer per case.

Per case, after dropping items heavier than W and items worth 0:
  * every usable item fits          -> the sum of their values
  * otherwise pick the cheapest exact method by its cost estimate:
      - DP over capacities   (n x W cells, windowed, one C-level map per item)
      - DP over values       (n x total value cells, min weight per value)
      - meet in the middle   (2 x 2^(n/2) subset sums, Pareto pruned, two pointers)
"""
import os
from bisect import bisect_right

IN_DIR = os.environ.get('INDIR', '/input')
OUT_DIR = os.environ.get('OUTDIR', '/output')

SH = 40                 # packed subset sum: weight << 40 | value (values sum < 2^40)
LOW = (1 << SH) - 1


def top_per_weight(W, items):
    # at most W // w items of one weight w can ever be taken: keep the best ones
    byw = {}
    for w, v in items:
        byw.setdefault(w, []).append(v)
    out = []
    for w, vs in byw.items():
        k = W // w
        if len(vs) > k:
            vs.sort(reverse=True)
            del vs[k:]
        for v in vs:
            out.append((w, v))
    return out


def cap_dp(W, items):
    items.sort()
    rest = 0
    for w, _ in items:
        rest += w
    if rest <= W:
        return sum(v for _, v in items)
    dp = [0] * (W + 1)      # dp[c] = best value with weight <= c (inside the window)
    cum = 0
    for w, v in items:
        rest -= w
        hi = cum + w
        if hi > W:
            hi = W
        if hi > cum:        # cells above the old reach hold every earlier item
            top = dp[cum]
            dp[cum + 1:hi + 1] = [top] * (hi - cum)
        cum = hi
        lo = W - rest       # cells below lo are never read again
        if lo < w:
            lo = w
        if lo > hi:
            continue
        dp[lo:hi + 1] = map(max, dp[lo:hi + 1], map(v.__add__, dp[lo - w:hi + 1 - w]))
    return dp[W]


def val_dp(W, items):
    INF = 1 << 62
    dp = [0]                # dp[x] = least weight of a set worth exactly x
    cum = 0
    for w, v in items:
        dp.extend([INF] * v)
        cum += v
        dp[v:cum + 1] = map(min, dp[v:cum + 1], map(w.__add__, dp[0:cum + 1 - v]))
    x = cum
    while dp[x] > W:
        x -= 1
    return x


def half_front(items, W):
    """Pareto front of the subset sums of items: weights and values, both increasing."""
    s = [0]
    for w, v in items:
        k = (w << SH) | v
        s += [x + k for x in s]
    lim = (W << SH) | LOW
    s = [x for x in s if x <= lim]
    s.sort()
    ws = []
    vs = []
    best = -1
    for x in s:
        v = x & LOW
        if v > best:
            best = v
            ws.append(x >> SH)
            vs.append(v)
    return ws, vs


def mitm(W, items):
    h = len(items) // 2
    aw, av = half_front(items[:h], W)
    bw, bv = half_front(items[h:], W)
    j = len(bw) - 1
    best = 0
    for i in range(len(aw)):
        r = W - aw[i]
        while bw[j] > r:
            j -= 1
        t = av[i] + bv[j]
        if t > best:
            best = t
    return best


def reduce_items(W, items):
    """Martello-Toth style reduction with the Dantzig (LP) bound.

    LB = value of the greedy solution.  If the bound with item j left out is
    below LB, every optimal set holds j: fix it in.  If the bound with item j
    forced in is below LB, no optimal set holds j: drop it.  Returns
    (fixed value, remaining capacity, remaining items).
    """
    # exact efficiency order: (v << 90) // w separates every two distinct v/w here
    items = sorted(items, key=lambda t: -((t[1] << 90) // t[0]))
    n = len(items)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    sw = sv = 0
    for i in range(n):
        w, v = items[i]
        sw += w
        sv += v
        pw[i + 1] = sw
        pv[i + 1] = sv
    s = bisect_right(pw, W) - 1         # items[0:s] fit, items[s] is critical
    lb = pv[s]
    room = W - pw[s]
    for i in range(s + 1, n):           # greedy fill after the critical item
        w, v = items[i]
        if w <= room:
            room -= w
            lb += v

    def ub(j, C):                       # LP bound of all items but j at capacity C
        if C < 0:
            return -1
        wj = items[j][0]
        if pw[j] > C:
            k = bisect_right(pw, C) - 1
            q, qv = pw[k], pv[k]
        else:
            k = bisect_right(pw, C + wj) - 1
            q, qv = pw[k] - wj, pv[k] - items[j][1]
        if k >= n:
            return qv
        w, v = items[k]
        return qv + (C - q) * v // w

    base = 0
    used = 0
    keep = []
    for j in range(n):
        w, v = items[j]
        if v + ub(j, W - w) < lb:
            continue                    # never in an optimal set
        if ub(j, W) < lb:
            base += v                   # always in an optimal set
            used += w
            continue
        keep.append((w, v))
    return base, W - used, keep


def solve(W, items):
    use = [(w, v) for w, v in items if w <= W and v]
    n = len(use)
    if not n:
        return 0
    tw = 0
    tv = 0
    for w, v in use:
        tw += w
        tv += v
    if tw <= W:
        return tv
    if W < 4 * n:
        use = top_per_weight(W, use)
        n = len(use)
    if n > 4 and min(n * W, n * tv) > 3000:
        base, W, use = reduce_items(W, use)
        if base:
            use = [(w, v) for w, v in use if w <= W]
        n = len(use)
        if not n:
            return base
        tw = 0
        tv = 0
        for w, v in use:
            tw += w
            tv += v
        if tw <= W:
            return base + tv
    else:
        base = 0
    c_cap = n * W
    c_val = n * tv
    c_mid = 6 << ((n + 1) // 2) if n <= 44 else 1 << 200
    if c_cap <= c_val and c_cap <= c_mid:
        return base + cap_dp(W, use)
    if c_val <= c_mid:
        return base + val_dp(W, use)
    return base + mitm(W, use)


def solve_file(data):
    a = list(map(int, data.split()))
    t = a[0]
    p = 1
    out = []
    for _ in range(t):
        n = a[p]
        W = a[p + 1]
        p += 2
        q = p + 2 * n
        items = list(zip(a[p:q:2], a[p + 1:q:2]))
        p = q
        out.append(str(solve(W, items)))
    return '\n'.join(out) + '\n'


def main():
    names = [n for n in os.listdir(IN_DIR) if n.endswith('.in')]
    if not names:  # the grader always gives exactly one /input/<id>.in
        raise SystemExit('no .in file in ' + IN_DIR)
    for name in names:
        with open(os.path.join(IN_DIR, name), 'rb') as f:
            data = f.read()
        res = solve_file(data)
        with open(os.path.join(OUT_DIR, name[:-3] + '.out'), 'w') as f:
            f.write(res)


main()
