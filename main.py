"""Exact minimum set cover, solved instance by instance.

Method: bitmask subsets, duplicate/domination removal, elements
renumbered by ascending degree, a greedy upper bound, then DFS
descending from that bound (only the first infeasible budget needs a
full proof). Lower bounds: subset sizes, and packing bounds (elements
no two of which share a subset each need a different subset) — a cheap
greedy packing in every node, plus precomputed maximal packings in
tight nodes. Branching picks the uncovered element contained in the
fewest subsets and tries each of those subsets. Failed uncovered
masks are memoised with the budget they failed under.
"""

import os
import sys
from bisect import bisect_left


def solve_one(U, subsets):
    full = (1 << U) - 1
    # Dedupe, drop empties.
    subs = list({s for s in subsets if s})
    union = 0
    for s in subs:
        union |= s
    if union != full:
        return -1
    if full in subs:
        return 1
    # Remove dominated subsets: s is useless if another subset covers
    # a superset of s. Sort by size descending and keep a subset only
    # if no already-kept (larger or equal) subset contains it.
    subs.sort(key=int.bit_count, reverse=True)
    kept = []
    for s in subs:
        for t in kept:
            if s & ~t == 0:
                break
        else:
            kept.append(s)
    subs = kept

    # Renumber elements by ascending degree (fewest covering subsets
    # first). Then the lowest set bit of an uncovered mask is always
    # a minimum-degree uncovered element: the branching element, and
    # a good next element for the greedy packing bound.
    degree = [0] * U
    for s in subs:
        m = s
        while m:
            b = m & -m
            degree[b.bit_length() - 1] += 1
            m ^= b
    rank = [0] * U
    for r, e in enumerate(sorted(range(U), key=lambda e: degree[e])):
        rank[e] = r
    remapped = []
    for s in subs:
        t = 0
        m = s
        while m:
            b = m & -m
            t |= 1 << rank[b.bit_length() - 1]
            m ^= b
        remapped.append(t)
    subs = remapped

    # Subsets containing each element, largest first (subs is sorted
    # by size descending, and remapping preserves sizes).
    elem_subs = [[] for _ in range(U)]
    for s in subs:
        m = s
        while m:
            b = m & -m
            elem_subs[b.bit_length() - 1].append(s)
            m ^= b
    # Conflict masks: elements sharing a subset with e.
    conf = [0] * U
    for e in range(U):
        c = 0
        for s in elem_subs[e]:
            c |= s
        conf[e] = c

    sizes = sorted((s.bit_count() for s in subs), reverse=True)
    pref = [0]
    for z in sizes:
        pref.append(pref[-1] + z)
    max_size = sizes[0]

    def packing_lb(uncovered):
        # Greedy packing: repeatedly take the lowest-numbered (least
        # degree) remaining element and drop everything sharing a
        # subset with it. Packed elements need distinct subsets.
        cand = uncovered
        cnt = 0
        while cand:
            b = cand & -cand
            cnt += 1
            cand &= ~conf[b.bit_length() - 1]
        return cnt

    def lower_bound(uncovered):
        pc = uncovered.bit_count()
        lb = bisect_left(pref, pc)
        # Packing bound only pays when it might beat the size bound.
        if lb < pc:
            p = packing_lb(uncovered)
            if p > lb:
                lb = p
        return lb

    # Greedy upper bound.
    uncovered = full
    ub = 0
    while uncovered:
        best = max(subs, key=lambda s: (s & uncovered).bit_count())
        uncovered &= ~best
        ub += 1

    lb0 = lower_bound(full)
    if lb0 >= ub:
        return ub

    failed = {}  # uncovered mask -> largest remaining budget that failed

    # Maximal packings from a dynamic greedy (each step take an
    # element whose conflict set removes few candidates), with
    # deterministic random tie-breaking for variety.
    pack_masks = set()
    seed = 0x2545F491 ^ (U << 8) ^ len(subs)
    for trial in range(16):
        cand = full
        mask = 0
        while cand:
            scored = []
            m = cand
            while m:
                b = m & -m
                e = b.bit_length() - 1
                scored.append(((conf[e] & cand).bit_count(), e))
                m ^= b
            scored.sort()
            if trial == 0:
                pick = scored[0][1]
            else:
                seed = (seed * 6364136223846793005
                        + 1442695040888963407) & ((1 << 64) - 1)
                near = [e for v, e in scored if v <= scored[0][0] + 2]
                pick = near[(seed >> 33) % len(near)]
            mask |= 1 << pick
            cand &= ~conf[pick]
        pack_masks.add(mask)
    pack_masks = sorted(pack_masks, key=int.bit_count, reverse=True)[:10]
    if pack_masks and pack_masks[0].bit_count() > lb0:
        lb0 = pack_masks[0].bit_count()
        if lb0 >= ub:
            return ub

    def dfs(uncovered, budget,
            failed=failed, conf=conf, elem_subs=elem_subs,
            max_size=max_size, pack_masks=pack_masks):
        # Can `uncovered` be covered with at most `budget` subsets?
        if not uncovered:
            return True
        prev = failed.get(uncovered)
        if prev is not None and prev >= budget:
            return False
        pc = uncovered.bit_count()
        if (pc + max_size - 1) // max_size > budget:
            failed[uncovered] = budget
            return False
        # Packing bound (see packing_lb), stopping once over budget.
        cand = uncovered
        cnt = 0
        while cand:
            b = cand & -cand
            cnt += 1
            if cnt > budget:
                failed[uncovered] = budget
                return False
            cand &= ~conf[b.bit_length() - 1]
        if cnt >= budget - 1:
            # Tight: precomputed packings may exceed the budget where
            # the cheap packing did not. Packed elements still
            # uncovered each need a distinct subset.
            for pm in pack_masks:
                if (pm & uncovered).bit_count() > budget:
                    failed[uncovered] = budget
                    return False
        # Branch on the lowest set bit: an uncovered element in the
        # fewest subsets. Candidates are largest-first already.
        cands = elem_subs[(uncovered & -uncovered).bit_length() - 1]
        if budget == 1:
            ok = any(s & uncovered == uncovered for s in cands)
            if not ok:
                failed[uncovered] = budget
            return ok
        nb = budget - 1
        if len(cands) > 1 and budget >= 4:
            cands = sorted(cands,
                           key=lambda s: (s & uncovered).bit_count(),
                           reverse=True)
        for s in cands:
            if dfs(uncovered & ~s, nb):
                return True
        if prev is None or budget > prev:
            failed[uncovered] = budget
        return False

    sys.setrecursionlimit(10000)
    # Descend from the greedy bound: feasible limits are usually
    # found quickly, and only the first infeasible limit (one below
    # the optimum) needs a full proof, instead of every limit from
    # the lower bound up.
    best = ub
    for limit in range(ub - 1, lb0 - 1, -1):
        if dfs(full, limit):
            best = limit
        else:
            break
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if os.path.isdir(in_dir):
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
        in_path = os.path.join(in_dir, names[0])
        out_path = os.path.join(out_dir, names[0][:-3] + ".out")
    else:  # local fallback
        in_path, out_path = sys.argv[1], sys.argv[2]
    with open(in_path, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        subsets = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            subsets.append(mask)
        answers.append(str(solve_one(U, subsets)))
    os.makedirs(out_dir, exist_ok=True) if os.path.isdir(in_dir) else None
    with open(out_path, "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
