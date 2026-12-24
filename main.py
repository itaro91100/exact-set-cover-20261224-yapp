# SPDX-License-Identifier: MIT
import math
import os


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
        dominated = False
        for k in masks:
            if m & ~k == 0:
                dominated = True
                break
        if not dominated:
            masks.append(m)
    M = len(masks)

    elem = [[] for _ in range(U)]          # element -> subset indices
    elems_of = []                          # subset index -> elements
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
    elem_masks = [[masks[i] for i in elem[e]] for e in range(U)]
    co = [0] * U                           # union of subsets holding e
    for e in range(U):
        c = 0
        for m in elem_masks[e]:
            c |= m
        co[e] = c
    order = sorted(range(U), key=lambda e: len(elem[e]))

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
    order_bits = [(1 << e, e) for e in order if uncovered >> e & 1]

    # Upper bound: greedy covers (plain, then two deterministic
    # randomised restarts among near-best gains).
    best = 999
    seed = 999 + U
    for trial in range(3):
        rest = uncovered
        cnt = 0
        while rest:
            if trial == 0:
                bm = 0
                bg = -1
                for m in masks:
                    g = (m & rest).bit_count()
                    if g > bg:
                        bg = g
                        bm = m
            else:
                gains = [(m & rest).bit_count() for m in masks]
                mx = max(gains)
                cand = [masks[i] for i, g in enumerate(gains)
                        if g >= mx - 1]
                seed = (seed * 1103515245 + 12345) & 0x7FFFFFFF
                bm = cand[seed % len(cand)]
            rest &= ~bm
            cnt += 1
        if cnt < best:
            best = cnt

    # Dual-feasible element weights: w[e] starts at 1/(largest subset
    # holding e), so every subset's weights sum to at most 1; then a
    # coordinate-ascent pass raises each weight (smallest degree
    # first) until some subset holding it is tight.  The weight sum
    # over uncovered elements bounds any cover from below.  Inside
    # the search the same ascent is re-run at every node, warm-started
    # from the parent node's weights: covering elements frees slack
    # in the subsets that held them, and the ascent turns that slack
    # into a much stronger bound for the subproblem.
    w0 = [1.0 / max(masks[i].bit_count() for i in elem[e])
          for e in range(U)]
    sums0 = [0.0] * M
    tot0 = 0.0
    x = uncovered
    while x:
        b = x & -x
        e = b.bit_length() - 1
        x ^= b
        tot0 += w0[e]
        for i in elem[e]:
            sums0[i] += w0[e]

    def ascend(unc, w, sums, total, k):
        for bit, e in order_bits:
            if unc & bit:
                d = 1.0
                for i in elem[e]:
                    s = 1.0 - sums[i]
                    if s < d:
                        d = s
                if d > 1e-12:
                    w[e] += d
                    total += d
                    for i in elem[e]:
                        sums[i] += d
                    if total > k + 1e-7:
                        return total
        return total

    tot0 = ascend(uncovered, w0, sums0, tot0, 999)
    lb = math.ceil(tot0 - 1e-7)
    if lb >= best:
        return taken + best

    # Decision search: can the uncovered elements be covered by at
    # most k subsets?  Branch on the uncovered element of smallest
    # degree, trying each maximal subset holding it; prune by the
    # ascended dual bound and a packing bound (uncovered elements
    # pairwise sharing no subset each need a distinct subset), and
    # memoise failed uncovered sets.
    failed = {}

    def dfs(unc, k, w, sums, total):
        if not unc:
            return True
        if k == 0:
            return False
        f = failed.get(unc)
        if f is not None and f >= k:
            return False
        if total > k + 1e-7:
            failed[unc] = k if f is None or k > f else f
            return False
        total = ascend(unc, w, sums, total, k)
        if total > k + 1e-7:
            failed[unc] = k if f is None or k > f else f
            return False
        if total > k - 1:
            x = unc
            cnt = 0
            for bit, e in order_bits:
                if x & bit:
                    cnt += 1
                    if cnt > k:
                        failed[unc] = k if f is None or k > f else f
                        return False
                    x &= ~co[e]
                    if not x:
                        break
        be = -1
        for bit, e in order_bits:
            if unc & bit:
                be = e
                break
        if k == 1:
            ok = False
            for m in elem_masks[be]:
                if unc & ~m == 0:
                    ok = True
                    break
            if not ok:
                failed[unc] = k if f is None or k > f else f
            return ok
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
            dominated = False
            for _, mg, _ in maximal:
                if g & ~mg == 0:
                    dominated = True
                    break
            if not dominated:
                maximal.append((neg, g, nxt))
        for neg, g, nxt in maximal:
            cw = list(w)
            cs = list(sums)
            ct = total
            x = g
            while x:
                b = x & -x
                e = b.bit_length() - 1
                x ^= b
                we = cw[e]
                if we:
                    ct -= we
                    for i in elem[e]:
                        cs[i] -= we
            if dfs(nxt, k - 1, cw, cs, ct):
                return True
        failed[unc] = k if f is None or k > f else f
        return False

    for k in range(lb, best):
        if dfs(uncovered, k, list(w0), list(sums0), tot0):
            return taken + k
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
