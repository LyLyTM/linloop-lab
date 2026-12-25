"""Exact small-scale experiments on linear constraint loops over Z^d.

A loop is a tuple of rows (a, b, c) meaning  a.x + b.x' >= c  for every
row, where x is the state before a transition and x' after it.  A run is
a sequence x0, x1, ... with every consecutive pair satisfying all rows.
The loop terminates if every run from every initial state is finite.

Certificates used here (all exact, standard library only):

* vacuous: the rows are already infeasible over the rationals
  (Farkas), so there is no transition at all;
* ranking: a linear function w.x that strictly decreases along every
  transition and is bounded below on states that have a successor.
  Both facts are proved by Farkas combinations of the rows.  Because
  w.x is integer-valued on integer states, a proved decrease > 0
  (not necessarily >= 1) already forces a decrease of at least 1;
* cycle: an explicit cycle of states (found in a finite box, but the
  transitions are valid globally), giving an infinite run;
* ray: states x0 + t*v (v != 0) forming an infinite run; this holds
  iff x0 -> x0+v is a transition and (a+b).v >= 0 for every row;
* unroll: the L-step unrolling (variables x0..xL) is rationally
  infeasible, possibly after strengthening each row by the gcd
  rounding  a.x + b.x' >= g*ceil(c/g),  g = gcd of the coefficients,
  which is valid over the integers.  Then no run has L transitions.

Anything not decided by these certificates is reported as "unknown";
the lab never guesses.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd


# ---------------------------------------------------------------- Farkas

def _solve_square(mat, rhs):
    """Solve mat y = rhs exactly; return list of Fractions or None."""
    s = len(rhs)
    aug = [[Fraction(mat[i][j]) for j in range(s)] + [Fraction(rhs[i])]
           for i in range(s)]
    for col in range(s):
        piv = None
        for r in range(col, s):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(s):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [v - f * w for v, w in zip(aug[r], aug[col])]
    return [aug[i][s] for i in range(s)]


def _null_ray(mat, k, n):
    """Basic rays y >= 0, y != 0 with sum_i y_i mat[i] = 0.

    Enumerates supports of size <= n+1 and keeps those whose solution
    space is one-dimensional with a nonnegative generator.
    """
    rays = []
    for s in range(1, min(k, n + 1) + 1):
        for support in combinations(range(k), s):
            # RREF of the n x s system sum_i y_i mat[i][e] = 0
            aug = [[Fraction(mat[i][e]) for i in support] for e in range(n)]
            pivcols = []
            r0 = 0
            for col in range(s):
                piv = None
                for r in range(r0, n):
                    if aug[r][col] != 0:
                        piv = r
                        break
                if piv is None:
                    continue
                aug[r0], aug[piv] = aug[piv], aug[r0]
                pv = aug[r0][col]
                aug[r0] = [v / pv for v in aug[r0]]
                for r in range(n):
                    if r != r0 and aug[r][col] != 0:
                        f = aug[r][col]
                        aug[r] = [v - f * w for v, w in zip(aug[r], aug[r0])]
                pivcols.append(col)
                r0 += 1
                if r0 == n:
                    break
            free = [col for col in range(s) if col not in pivcols]
            if len(free) != 1:
                continue
            f = free[0]
            y = [Fraction(0)] * s
            y[f] = Fraction(1)
            for i, col in enumerate(pivcols):
                y[col] = -aug[i][f]
            if all(v >= 0 for v in y):
                full = [Fraction(0)] * k
                for j, i in enumerate(support):
                    full[i] = y[j]
                rays.append(full)
    return rays


def _simplex_max(A, b, cost):
    """Maximize cost.y subject to A y = b, y >= 0, exactly.

    Two-phase primal simplex with Bland's rule over the rationals.
    Returns (value, y), None if infeasible, or "inf" if unbounded.
    """
    n = len(A)
    k = len(cost)
    if n == 0:
        return "inf" if any(v > 0 for v in cost) else (Fraction(0), [Fraction(0)] * k)
    # tableau rows: [coeffs | rhs], basis[i] = basic variable index.
    # Variables 0..k-1 original, k..k+n-1 artificial (phase 1).
    rows = []
    basis = []
    for i in range(n):
        sign = 1 if b[i] >= 0 else -1
        row = [Fraction(sign * A[i][j]) for j in range(k)]
        row += [Fraction(1) if j == i else Fraction(0) for j in range(n)]
        row.append(Fraction(sign * b[i]))
        rows.append(row)
        basis.append(k + i)
    total = k + n

    def pivot(rows, basis, obj, allowed=None):
        """Run simplex for maximization with reduced costs obj
        (obj[j] = gain per unit increase of nonbasic j).  Mutates
        rows/basis; returns "inf" or the optimal objective value
        accumulated in obj[-1] (negated constant term convention:
        value = -obj[-1])."""
        while True:
            enter = None
            for j in range(total):
                if j not in basis and obj[j] > 0 and (allowed is None or j in allowed):
                    enter = j
                    break
            if enter is None:
                return -obj[-1]
            leave = None
            best_ratio = None
            for i in range(n):
                if rows[i][enter] > 0:
                    ratio = rows[i][-1] / rows[i][enter]
                    if (best_ratio is None or ratio < best_ratio
                            or (ratio == best_ratio and basis[i] < basis[leave])):
                        best_ratio = ratio
                        leave = i
            if leave is None:
                return "inf"
            pv = rows[leave][enter]
            rows[leave] = [v / pv for v in rows[leave]]
            for i in range(n):
                if i != leave and rows[i][enter] != 0:
                    f = rows[i][enter]
                    rows[i] = [v - f * w for v, w in zip(rows[i], rows[leave])]
            if obj[enter] != 0:
                f = obj[enter]
                for j in range(total + 1):
                    obj[j] -= f * rows[leave][j]
            basis[leave] = enter

    # Phase 1: maximize -(sum of artificials).
    obj = [Fraction(0)] * (total + 1)
    for j in range(k, total):
        obj[j] = Fraction(-1)
    for i in range(n):
        # express in nonbasic variables: artificial_i = rhs - row.x
        for j in range(total + 1):
            obj[j] += rows[i][j]
    for j in range(k, total):
        obj[j] = Fraction(0)
    val = pivot(rows, basis, obj)
    if val != 0:
        return None
    # Drive any remaining artificials out of the basis.
    for i in range(n):
        if basis[i] >= k:
            for j in range(k):
                if j not in basis and rows[i][j] != 0:
                    pv = rows[i][j]
                    rows[i] = [v / pv for v in rows[i]]
                    for r in range(n):
                        if r != i and rows[r][j] != 0:
                            f = rows[r][j]
                            rows[r] = [v - f * w for v, w in zip(rows[r], rows[i])]
                    basis[i] = j
                    break
    # Phase 2: original objective; artificials may not re-enter.
    obj = [Fraction(cost[j]) if j < k else Fraction(0) for j in range(total)]
    obj.append(Fraction(0))
    for i in range(n):
        if basis[i] < k and cost[basis[i]] != 0:
            f = Fraction(cost[basis[i]])
            for j in range(total + 1):
                obj[j] -= f * rows[i][j]
    val = pivot(rows, basis, obj, allowed=set(range(k)))
    if val == "inf":
        return "inf"
    y = [Fraction(0)] * k
    for i in range(n):
        if basis[i] < k:
            y[basis[i]] = rows[i][-1]
    return val, y


def farkas_best(mat, c, target):
    """Best r provable for  target.z >= r  given rows  mat[i].z >= c[i].

    Returns a Fraction (the optimum over Farkas combinations y >= 0
    with y^T mat = target of y.c), None if no such y exists (the
    implication is not a consequence of the rows), or the string
    "inf" if r can be arbitrarily large (in particular the rows are
    infeasible when target = 0 and the value is "inf").
    Computed by exact rational simplex; farkas_best_enum below is an
    independent vertex-enumeration oracle used in the tests.
    """
    k = len(mat)
    n = len(target)
    A = [[mat[i][e] for i in range(k)] for e in range(n)]
    res = _simplex_max(A, list(target), [Fraction(v) for v in c])
    if res is None or res == "inf":
        return res
    return res[0]


def farkas_best_enum(mat, c, target):
    """Vertex/ray enumeration oracle for farkas_best (small inputs)."""
    k = len(mat)
    n = len(target)
    best = None
    for s in range(0, k + 1):
        for support in combinations(range(k), s):
            if s == 0:
                if all(t == 0 for t in target):
                    best = Fraction(0) if best is None else max(best, Fraction(0))
                continue
            for eqs in combinations(range(n), s):
                sub = [[mat[i][e] for i in support] for e in eqs]
                y = _solve_square(sub, [target[e] for e in eqs])
                if y is None or any(v < 0 for v in y):
                    continue
                if all(sum(y[j] * mat[support[j]][e] for j in range(s)) == target[e]
                       for e in range(n)):
                    val = sum(y[j] * c[support[j]] for j in range(s))
                    if best is None or val > best:
                        best = val
    if best is None:
        return None
    for y in _null_ray(mat, k, n):
        if sum(y[i] * c[i] for i in range(k)) > 0:
            return "inf"
    return best


def _rows_mat(rows):
    return [tuple(r[0]) + tuple(r[1]) for r in rows], [r[2] for r in rows]


def inconsistent(rows, d):
    """True iff the rows have no rational (hence no integer) transition."""
    mat, c = _rows_mat(rows)
    return farkas_best(mat, c, tuple([0] * (2 * d))) == "inf"


def ranking_cert(rows, d):
    """Linear ranking certificate (w, decrease, lower_bound) or None.

    w ranges over primitive directions in {-2,...,2}^d; scaling w
    does not matter because only decrease > 0 and existence of a
    finite lower bound are used.
    """
    mat, c = _rows_mat(rows)
    for w in product(range(-2, 3), repeat=d):
        g = 0
        for v in w:
            g = gcd(g, abs(v))
        if g != 1:
            continue
        dec = farkas_best(mat, c, tuple(w) + tuple(-v for v in w))
        if dec == "inf" or (dec is not None and dec > 0):
            lb = farkas_best(mat, c, tuple(w) + tuple([0] * d))
            if lb == "inf" or lb is not None:
                return w, dec, lb
    return None


def strengthen(rows):
    """Gcd-rounding strengthening of each row (valid over Z)."""
    out = []
    for a, b, c in rows:
        g = 0
        for v in tuple(a) + tuple(b):
            g = gcd(g, abs(v))
        if g > 1:
            c = g * (-(-c // g))  # g * ceil(c/g)
        out.append((tuple(a), tuple(b), c))
    return tuple(out)


def unroll_inconsistent(rows, d, steps):
    """True iff no run of `steps` transitions exists (rational Farkas
    on the unrolled system, after gcd strengthening)."""
    rows = strengthen(rows)
    mat, c = [], []
    for t in range(steps):
        for a, b, cc in rows:
            row = [0] * (d * (steps + 1))
            for i in range(d):
                row[t * d + i] += a[i]
                row[(t + 1) * d + i] += b[i]
            mat.append(tuple(row))
            c.append(cc)
    return farkas_best(mat, c, tuple([0] * (d * (steps + 1)))) == "inf"


# ------------------------------------------------------------- transitions

def is_transition(rows, x, xp):
    return all(sum(ai * xi for ai, xi in zip(a, x))
               + sum(bi * xi for bi, xi in zip(b, xp)) >= c
               for a, b, c in rows)


def box_states(d, radius):
    return list(product(range(-radius, radius + 1), repeat=d))


def adjacency_masks(rows, d, radius):
    """adj[i] = bitmask of successor indices of state i inside the box."""
    states = box_states(d, radius)
    adj = []
    for x in states:
        mask = 0
        for j, xp in enumerate(states):
            if is_transition(rows, x, xp):
                mask |= 1 << j
        adj.append(mask)
    return states, adj


def row_masks(row, d, radius):
    return adjacency_masks((row,), d, radius)[1]


def cycle_from_masks(adj):
    """Return a cycle (list of state indices) or None. Iterative DFS."""
    n = len(adj)
    color = [0] * n
    for start in range(n):
        if color[start]:
            continue
        stack = [(start, adj[start])]
        path = [start]
        color[start] = 1
        while stack:
            u, rest = stack[-1]
            if rest == 0:
                color[u] = 2
                stack.pop()
                path.pop()
                continue
            lsb = rest & (-rest)
            v = lsb.bit_length() - 1
            stack[-1] = (u, rest ^ lsb)
            if color[v] == 1:
                return path[path.index(v):]
            if color[v] == 0:
                color[v] = 1
                stack.append((v, adj[v]))
                path.append(v)
    return None


def cycle_witness(rows, d, radius):
    states, adj = adjacency_masks(rows, d, radius)
    cyc = cycle_from_masks(adj)
    if cyc is None:
        return None
    return [states[i] for i in cyc]


def longest_run_from_masks(adj):
    """Longest path (in transitions) if the box graph is acyclic,
    else None."""
    if cycle_from_masks(adj) is not None:
        return None
    memo = {}

    def dp(u):
        if u in memo:
            return memo[u]
        best = 0
        rest = adj[u]
        while rest:
            lsb = rest & (-rest)
            v = lsb.bit_length() - 1
            rest ^= lsb
            best = max(best, 1 + dp(v))
        memo[u] = best
        return best

    return max((dp(u) for u in range(len(adj))), default=0)


def ray_witness(rows, d, radius=6, vmax=4):
    """(x0, v) with x0 + t*v an infinite run, or None."""
    for v in product(range(-vmax, vmax + 1), repeat=d):
        if all(t == 0 for t in v):
            continue
        if not all(sum((ai + bi) * vi for ai, bi, vi in zip(a, b, v)) >= 0
                   for a, b, _ in rows):
            continue
        for x0 in box_states(d, radius):
            if is_transition(rows, x0, tuple(x0[i] + v[i] for i in range(d))):
                return x0, v
    return None


def classify(rows, d, box_radius=2, ray_radius=6, ray_vmax=4,
             unroll_steps=(2, 3, 4)):
    """Label a loop by the first certificate that decides it.

    Order cycle/ray before vacuous/ranking is safe: the certificates
    are mutually exclusive (a ranking proof excludes cycles and rays;
    vacuity excludes every transition).  Returns (label, witness).
    """
    states, adj = adjacency_masks(rows, d, box_radius)
    cyc = cycle_from_masks(adj)
    if cyc is not None:
        return "cycle", [states[i] for i in cyc]
    ray = ray_witness(rows, d, ray_radius, ray_vmax)
    if ray is not None:
        return "ray", ray
    if inconsistent(rows, d):
        return "vacuous", None
    if inconsistent(strengthen(rows), d):
        return "vacuous-int", None
    cert = ranking_cert(rows, d)
    if cert is not None:
        return "ranking", cert
    for steps in unroll_steps:
        if unroll_inconsistent(rows, d, steps):
            return "unroll%d" % steps, steps
    return "unknown", None


# ---------------------------------------------------------------- families

def countdown():
    """x >= 0, x' <= x - 1."""
    return (((1,), (0,), 0), ((1,), (-1,), 1))


def countdown_no_guard():
    return (((1,), (-1,), 1),)


def exponential_escape():
    """x >= 0, x' >= 2x + 1: infinite run, no cycle, no linear ray."""
    return (((1,), (0,), 0), ((-2,), (1,), 1))


def one_step_dead():
    """x + x' <= 1, x' >= 1 (written 2x' >= 1): every successor is a
    dead end, branching width grows with -x, no linear ranking."""
    return (((-1,), (-1,), -1), ((0,), (2,), 1))


def half_integer_vacuous():
    """2x >= 1, 2x <= 1: rational transition x = 1/2, no integer one."""
    return (((2,), (0,), 1), ((-2,), (0,), -1))


def affine_loop(mat, vec, guards=()):
    """Loop x' = mat x + vec (equality rows) plus guard rows a.x >= c
    given as (a, c)."""
    d = len(vec)
    rows = []
    for i in range(d):
        a = tuple(-mat[i][j] for j in range(d))
        b = tuple(1 if j == i else 0 for j in range(d))
        rows.append((a, b, vec[i]))
        rows.append((tuple(-v for v in a), tuple(-v for v in b), -vec[i]))
    for a, c in guards:
        rows.append((tuple(a), tuple([0] * d), c))
    return tuple(rows)


def branching_countdown_runs(n):
    """Runs of  x >= 0, 0 <= x' <= x - 1  starting from n: compositions
    of n, counted by DP.  Reachable states are exactly {0, ..., n}."""
    dp = [0] * (n + 1)
    dp[0] = 1
    for x in range(1, n + 1):
        dp[x] = sum(dp[y] for y in range(x))
    return dp[n]
