"""Benchmark tables for linloop-lab.  Run: python3 -m benchmarks.bench"""

import time
from collections import Counter
from itertools import combinations, product

from linloop.core import (
    adjacency_masks, affine_loop, branching_countdown_runs, classify,
    countdown, countdown_no_guard, cycle_from_masks, exponential_escape,
    half_integer_vacuous, inconsistent, is_transition, longest_run_from_masks,
    one_step_dead, ranking_cert, ray_witness, row_masks, strengthen,
    unroll_inconsistent,
)


def census(rows_list, d, box_radius):
    """Classify many loops fast: bitmask cycle test first (row masks
    precomputed), expensive certificates only for survivors."""
    uniq = sorted({r for rows in rows_list for r in rows})
    masks = {r: row_masks(r, d, box_radius) for r in uniq}
    n_states = len(next(iter(masks.values()))) if masks else 0
    counts = Counter()
    labels = {}
    unknown = []
    acyclic_longest = Counter()
    for rows in rows_list:
        adj = [((1 << n_states) - 1)] * n_states
        for r in rows:
            m = masks[r]
            adj = [adj[i] & m[i] for i in range(n_states)]
        if cycle_from_masks(adj) is not None:
            label = "cycle"
        else:
            acyclic_longest[longest_run_from_masks(adj)] += 1
            if ray_witness(rows, d):
                label = "ray"
            elif inconsistent(rows, d):
                label = "vacuous"
            elif inconsistent(strengthen(rows), d):
                label = "vacuous-int"
            elif ranking_cert(rows, d):
                label = "ranking"
            else:
                label = "unknown"
                for steps in (2, 3, 4):
                    if unroll_inconsistent(rows, d, steps):
                        label = "unroll%d" % steps
                        break
                if label == "unknown":
                    unknown.append(rows)
        counts[label] += 1
        labels[rows] = label
    return counts, labels, unknown, acyclic_longest


def fmt(counter):
    return ", ".join("%s=%d" % (k, counter[k]) for k in sorted(counter))


def main():
    t0 = time.time()

    print("== 1. d=1 census: rows a,b,c in [-2,2], k=1 and k=2 ==")
    rows1 = [((a,), (b,), c) for a in range(-2, 3) for b in range(-2, 3)
             for c in range(-2, 3)]
    loops1 = [(r,) for r in rows1] + list(combinations(rows1, 2))
    counts, labels1, unknown1, longest1 = census(loops1, 1, box_radius=10)
    print("loops=%d  %s" % (len(loops1), fmt(counts)))
    print("box-acyclic longest run distribution:", fmt(longest1))
    print("unknown example:", unknown1[0] if unknown1 else None)

    print("\n== 2. d=2 census: a,b in {-1,0,1}^2, c in {-1,0,1}, k=1 ==")
    rows2 = [(a, b, c) for a in product((-1, 0, 1), repeat=2)
             for b in product((-1, 0, 1), repeat=2) for c in (-1, 0, 1)]
    counts_k1, _, _, _ = census([(r,) for r in rows2], 2, box_radius=2)
    print("loops=%d  %s" % (len(rows2), fmt(counts_k1)))

    print("\n== 3. d=2 census k=2 (box radius 2) ==")
    loops2 = list(combinations(rows2, 2))
    counts2, labels2, unknown2, longest2 = census(loops2, 2, box_radius=2)
    print("loops=%d  %s" % (len(loops2), fmt(counts2)))
    print("box-acyclic longest run distribution:", fmt(longest2))
    print("unknown examples:", unknown2[:3])

    print("\n== 4. Box radius sensitivity (d=2, k=2): cycle found ==")
    for radius in (1, 2, 3):
        uniq = rows2
        masks = {r: row_masks(r, 2, radius) for r in uniq}
        n_states = (2 * radius + 1) ** 2
        found = 0
        for rows in loops2:
            adj = [masks[rows[0]][i] & masks[rows[1]][i]
                   for i in range(n_states)]
            if cycle_from_masks(adj) is not None:
                found += 1
        print("radius=%d states=%d cycle=%d (%.2f%%)"
              % (radius, n_states, found, 100.0 * found / len(loops2)))

    print("\n== 5. Families ==")
    families = [
        ("countdown x>=0,x'<=x-1", countdown(), 1),
        ("countdown, guard removed", countdown_no_guard(), 1),
        ("exponential x>=0,x'>=2x+1", exponential_escape(), 1),
        ("one-step-dead x+x'<=1,2x'>=1", one_step_dead(), 1),
        ("half-integer 2x>=1,2x<=1", half_integer_vacuous(), 1),
        ("Fibonacci x'=x+y,y'=x, x>=1,y>=0",
         affine_loop(((1, 1), (1, 0)), (0, 0), guards=[((1, 0), 1), ((0, 1), 0)]), 2),
        ("rotation x'=-y,y'=x", affine_loop(((0, -1), (1, 0)), (0, 0)), 2),
        ("shear x'=x+y,y'=y, y>=1",
         affine_loop(((1, 1), (0, 1)), (0, 0), guards=[((0, 1), 1)]), 2),
        ("two-counter x'>=x+1,y'<=y-1,y>=0",
         (((-1, 0), (1, 0), 1), ((0, 1), (0, -1), 1), ((0, 1), (0, 0), 0)), 2),
        ("two-counter, y>=0 removed",
         (((-1, 0), (1, 0), 1), ((0, 1), (0, -1), 1)), 2),
        ("lexicographic-ish x'<=x, M(x-x')+(y-y')>=1, x,y>=0 (M=2)",
         (((1, 0), (0, 0), 0), ((0, 1), (0, 0), 0), ((1, 0), (-1, 0), 0),
          ((2, 1), (-2, -1), 1)), 2),
        ("same with M=3 (ranking w=(3,1) outside the w grid)",
         (((1, 0), (0, 0), 0), ((0, 1), (0, 0), 0), ((1, 0), (-1, 0), 0),
          ((3, 1), (-3, -1), 1)), 2),
    ]
    for name, rows, d in families:
        label, witness = classify(rows, d, box_radius=3)
        print("%-52s -> %s  %s" % (name, label, witness if label != "cycle" else witness))

    print("\n== 6. Branching countdown x>=0, 0<=x'<=x-1 ==")
    for n in (1, 2, 3, 4, 6, 8, 10, 12):
        print("start=%2d reachable=%2d runs=%d"
              % (n, n + 1, branching_countdown_runs(n)))
    widths = []
    for x0 in (0, -1, -5, -20, -100):
        succ = [xp for xp in range(-200, 201)
                if is_transition(one_step_dead(), (x0,), (xp,))]
        widths.append((x0, len(succ)))
    print("one-step-dead successor counts by start:", widths)

    print("\n== 7. Perturbing c by +-1 flips the label (d=1 census) ==")
    perturbed_all = []
    bases = []
    for rows in loops1:
        for i in range(len(rows)):
            for delta in (-1, 1):
                a, b, c = rows[i]
                perturbed_all.append(rows[:i] + ((a, b, c + delta),) + rows[i + 1:])
                bases.append(labels1[rows])
    _, plabels, _, _ = census(perturbed_all, 1, box_radius=10)
    flips = Counter()
    total = len(perturbed_all)
    for base, rows in zip(bases, perturbed_all):
        flips[(base, plabels[rows])] += 1
    changed = sum(v for (x, y), v in flips.items() if x != y)
    print("perturbations=%d changed=%d (%.2f%%)"
          % (total, changed, 100.0 * changed / total))
    for (x, y), v in sorted(flips.items()):
        if x != y:
            print("  %s -> %s: %d" % (x, y, v))

    print("\n== 8. Deterministic affine x'=Mx, M in {-1,0,1}^2x2, guard x+y>=1 ==")
    loops_aff = []
    for entries in product((-1, 0, 1), repeat=4):
        mat = ((entries[0], entries[1]), (entries[2], entries[3]))
        loops_aff.append(affine_loop(mat, (0, 0), guards=[((1, 1), 1)]))
    counts_aff = Counter()
    for rows in loops_aff:
        label, _ = classify(rows, 2, box_radius=3)
        counts_aff[label] += 1
    print("loops=%d  %s" % (len(loops_aff), fmt(counts_aff)))
    loops_aff_ng = [affine_loop(((e[0], e[1]), (e[2], e[3])), (0, 0))
                    for e in product((-1, 0, 1), repeat=4)]
    counts_ng = Counter(classify(r, 2, box_radius=3)[0] for r in loops_aff_ng)
    print("without guards (0 is always a fixed point): %s" % fmt(counts_ng))

    print("\n== 9. Ablations on the countdown ==")
    variants = [
        ("countdown", countdown()),
        ("guard x>=0 weakened to x>=-5", (((1,), (0,), -5), ((1,), (-1,), 1))),
        ("decrease x-x'>=0 instead of >=1", (((1,), (0,), 0), ((1,), (-1,), 0))),
        ("rows scaled by 3", (((3,), (0,), 0), ((3,), (-3,), 3))),
        ("redundant row x>=-1 added",
         (((1,), (0,), 0), ((1,), (-1,), 1), ((1,), (0,), -1))),
        ("guard on x' instead: x'>=0, x'<=x-1",
         (((0,), (1,), 0), ((1,), (-1,), 1))),
    ]
    for name, rows in variants:
        print("%-38s -> %s" % (name, classify(rows, 1, box_radius=6)[0]))

    print("\n== 10. Unknowns rechecked with bigger witnesses ==")
    for name, unknown, d in (("d=1", unknown1, 1), ("d=2", unknown2, 2)):
        recheck = Counter()
        for rows in unknown:
            label, _ = classify(rows, d, box_radius=6 if d == 1 else 4,
                                ray_radius=15, ray_vmax=8,
                                unroll_steps=(5, 6))
            recheck[label] += 1
        print("%s unknowns=%d recheck: %s" % (name, len(unknown), fmt(recheck)))

    print("\ntotal %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
