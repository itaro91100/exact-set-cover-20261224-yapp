# SPDX-License-Identifier: MIT
import math
import os
import random


def solve_one(U, masks_in):
    full = (1 << U) - 1
    union = 0
    uniq = []
    seen = set()
    for m in masks_in:
        if m and m not in seen:
            seen.add(m)
            uniq.append(m)
            union |= m
    if union != full:
        return -1
    if full in seen:
        return 1
    # Keep only maximal subsets (a subset of another is never needed).
    uniq.sort(key=int.bit_count, reverse=True)
    masks = []
    for m in uniq:
        if not any(m & ~k == 0 for k in masks):
            masks.append(m)

    elem = [[] for _ in range(U)]
    elems_of = []
    for idx, m in enumerate(masks):
        es = []
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            elem[e].append(idx)
            es.append(e)
        elems_of.append(es)
    elem_masks = [[masks[idx] for idx in elem[e]] for e in range(U)]
    co = [0] * U
    for e in range(U):
        c = 0
        for m in elem_masks[e]:
            c |= m
        co[e] = c
    order = sorted(range(U), key=lambda e: len(elem[e]))
    order_bits = [(1 << e, e) for e in order]

    # Dual-feasible weights: w[e] starts at 1/(largest subset holding e),
    # so every subset's weights sum to at most 1; then each weight is
    # raised in degree order until some subset holding it is tight.
    # Sum of w over uncovered elements bounds any cover from below.
    w = [1.0 / max(masks[idx].bit_count() for idx in elem[e])
         for e in range(U)]
    sums = [sum(w[e] for e in es) for es in elems_of]
    for e in order:
        d = min(1.0 - sums[idx] for idx in elem[e])
        if d > 1e-12:
            w[e] += d
            for idx in elem[e]:
                sums[idx] += d
    # Byte-chunk tables for fast weight sums over an uncovered mask.
    tables = []
    for base in range(0, 40, 8):
        tab = [0.0] * 256
        for v in range(1, 256):
            b = v & -v
            bit = b.bit_length() - 1
            tab[v] = tab[v ^ b] + (w[base + bit] if base + bit < U else 0.0)
        tables.append(tab)
    t0, t1, t2, t3, t4 = tables

    # Essential subsets: an element held by exactly one subset.
    uncovered = full
    taken = 0
    changed = True
    while changed:
        changed = False
        x = uncovered
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            if len(elem_masks[e]) == 1:
                uncovered &= ~elem_masks[e][0]
                taken += 1
                changed = True
                break
    if not uncovered:
        return taken

    # Upper bound: greedy, plus deterministic randomised greedy restarts
    # picking among subsets within one element of the best gain.
    rng = random.Random(999 + U)
    best = 999
    for trial in range(12):
        rest = uncovered
        cnt = 0
        while rest:
            if trial == 0:
                bm = max(masks, key=lambda m: (m & rest).bit_count())
            else:
                gains = [(m & rest).bit_count() for m in masks]
                mx = max(gains)
                cand = [masks[i] for i, g in enumerate(gains) if g >= mx - 1]
                bm = cand[rng.randrange(len(cand))]
            rest &= ~bm
            cnt += 1
        if cnt < best:
            best = cnt
    root_w = (t0[uncovered & 255] + t1[(uncovered >> 8) & 255]
              + t2[(uncovered >> 16) & 255] + t3[(uncovered >> 24) & 255]
              + t4[(uncovered >> 32) & 255])
    if math.ceil(root_w - 1e-9) >= best:
        return taken + best

    # Branch and bound: branch on the uncovered element of smallest
    # degree, trying each maximal subset holding it; prune by the
    # dual-weight bound and, when that is close, a packing bound
    # (uncovered elements pairwise sharing no subset).
    visited = {}
    stack = [(uncovered, 0)]
    while stack:
        unc, depth = stack.pop()
        if not unc:
            if depth < best:
                best = depth
            continue
        limit = best - depth - 1
        if limit < 0:
            continue
        prev = visited.get(unc)
        if prev is not None and prev <= depth:
            continue
        visited[unc] = depth
        tot = (t0[unc & 255] + t1[(unc >> 8) & 255]
               + t2[(unc >> 16) & 255] + t3[(unc >> 24) & 255]
               + t4[(unc >> 32) & 255])
        if tot > limit + 1e-9:
            continue
        if tot > limit - 1:
            cnt = 0
            x = unc
            bad = False
            for bit, e in order_bits:
                if x & bit:
                    cnt += 1
                    if cnt > limit:
                        bad = True
                        break
                    x &= ~co[e]
                    if not x:
                        break
            if bad:
                continue
        be = -1
        for bit, e in order_bits:
            if unc & bit:
                be = e
                break
        if limit == 0:
            if any(unc & ~m == 0 for m in elem_masks[be]):
                best = depth + 1
            continue
        gains = []
        seen_state = set()
        for m in elem_masks[be]:
            nxt = unc & ~m
            if nxt not in seen_state:
                seen_state.add(nxt)
                gains.append((-(m & unc).bit_count(), m & unc, nxt))
        gains.sort()
        maximal = []
        for neg, g, nxt in gains:
            if any(g & ~mg == 0 for _, mg, _ in maximal):
                continue
            maximal.append((neg, g, nxt))
        nd = depth + 1
        for neg, g, nxt in reversed(maximal):
            stack.append((nxt, nd))
    return taken + best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    it = iter(map(int, data.split()))
    t = next(it, 0)
    out = []
    for _ in range(t):
        U = next(it)
        M = next(it)
        masks = []
        for _ in range(M):
            k = next(it)
            m = 0
            for _ in range(k):
                m |= 1 << next(it)
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    os.umask(0o022)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as f:
        f.write("\n".join(out))
        if out:
            f.write("\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
