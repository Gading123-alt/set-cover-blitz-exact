import sys

SCALE = 1 << 16
# Packed-gain lanes: 7 bits per set (gain <= 63), guard bit at position 6.
_ONES = sum(1 << (7 * i) for i in range(64))
_GUARD = sum(64 << (7 * i) for i in range(64))


def _bits(mask):
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


def _dual_weights(uncovered, masks, elem_idx, degrees, order):
    """Near-LP dual weights: scaled uniform / 1-degree starts plus
    coordinate ascent, converted to exact integer weights (sum over any
    set <= SCALE, so ceil(total / SCALE) is a valid lower bound)."""
    elems = order
    if not elems:
        return [0] * 64, 0
    best_w = None
    best_sum = -1.0
    pops = [m.bit_count() for m in masks]
    alphas = (0.0,) if max(pops) <= min(pops) + 2 else (0.0, 1.0)
    for alpha in alphas:
        if alpha == 0.0:
            w = [0.0] * 64
            for e in elems:
                w[e] = 1.0
            loads = [float(m.bit_count()) for m in masks]
        else:
            w = [0.0] * 64
            for e in elems:
                w[e] = 1.0 / degrees[e] if degrees[e] else 0.0
            loads = [0.0] * len(masks)
            for i, m in enumerate(masks):
                s = 0.0
                mm = m
                while mm:
                    lsb = mm & -mm
                    s += w[lsb.bit_length() - 1]
                    mm ^= lsb
                loads[i] = s
        mx = max(loads) if loads else 1.0
        if mx <= 0:
            continue
        inv = 1.0 / (mx * 1.000000000001)
        for e in elems:
            w[e] *= inv
        loads = [x * inv for x in loads]
        # coordinate ascent: raise each weight until a containing set is tight
        for e in order:
            idxs = elem_idx[e]
            if not idxs:
                continue
            room = 1.0
            for i in idxs:
                r = 1.0 - loads[i]
                if r < room:
                    room = r
                    if room <= 0.0:
                        break
            if room > 1e-15:
                w[e] += room
                for i in idxs:
                    loads[i] += room
        total = sum(w[e] for e in elems)
        if total > best_sum:
            best_sum = total
            best_w = w
    weights = [0] * 64
    total_int = 0
    for e in elems:
        v = int(best_w[e] * SCALE)
        weights[e] = v
        total_int += v
    return weights, total_int


def _greedy(uncovered, masks):
    chosen = []
    rest = uncovered
    while rest:
        gains = [(m & rest).bit_count() for m in masks]
        best_gain = max(gains)
        if best_gain == 0:
            return None
        # masks arrive sorted by popcount desc: first max-gain is a
        # largest set among those with maximal gain.
        chosen_mask = masks[gains.index(best_gain)]
        chosen.append(chosen_mask)
        rest &= ~chosen_mask
    return chosen


def _prune_redundant(chosen, uncovered):
    counts = [0] * 64
    for m in chosen:
        mm = m & uncovered
        while mm:
            lsb = mm & -mm
            counts[lsb.bit_length() - 1] += 1
            mm ^= lsb
    kept = []
    for m in chosen:
        mm = m & uncovered
        redundant = True
        x = mm
        while x:
            lsb = x & -x
            if counts[lsb.bit_length() - 1] < 2:
                redundant = False
                break
            x ^= lsb
        if redundant:
            x = mm
            while x:
                lsb = x & -x
                counts[lsb.bit_length() - 1] -= 1
                x ^= lsb
        else:
            kept.append(m)
    return kept


def _improve_pairs(chosen, masks, uncovered):
    # Replace two chosen sets by one unchosen set when possible.
    improved = True
    while improved and len(chosen) >= 2:
        improved = False
        k = len(chosen)
        # union of all chosen except i, j via interval unions
        seg = [[0] * k for _ in range(k)]
        for i in range(k):
            u = 0
            for j in range(i, k):
                u |= chosen[j]
                seg[i][j] = u
        chosen_set = set(chosen)
        for i in range(k):
            if improved:
                break
            for j in range(i + 1, k):
                others = 0
                if i > 0:
                    others |= seg[0][i - 1]
                if j > i + 1:
                    others |= seg[i + 1][j - 1]
                if j < k - 1:
                    others |= seg[j + 1][k - 1]
                need = uncovered & ~others
                if not need:
                    continue
                for m in masks:
                    if m not in chosen_set and (m & need) == need:
                        chosen = [c for t, c in enumerate(chosen) if t != i and t != j]
                        chosen.append(m)
                        improved = True
                        break
                if improved:
                    break
    return chosen


def solve_masks(uncovered, masks):
    """Exact minimum number of masks covering `uncovered`, or -1."""
    forced = 0
    masks = [m & uncovered for m in masks if m & uncovered]

    # --- reductions: dominance, redundant elements, essential sets ---
    while uncovered:
        uniq = sorted(set(masks), key=int.bit_count, reverse=True)
        # degrees over uniq for rarest-element dominance index
        deg = [0] * 64
        for m in uniq:
            mm = m
            while mm:
                lsb = mm & -mm
                deg[lsb.bit_length() - 1] += 1
                mm ^= lsb
        kept = []
        kept_by_elem = [[] for _ in range(64)]
        for m in uniq:
            # rarest element of m: only kept sets containing it can dominate m
            rarest = -1
            rarest_deg = 1 << 30
            mm = m
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                if deg[e] < rarest_deg:
                    rarest_deg = deg[e]
                    rarest = e
                mm ^= lsb
            dominated = False
            for k in kept_by_elem[rarest]:
                if m | k == k:
                    dominated = True
                    break
            if not dominated:
                kept.append(m)
                mm = m
                while mm:
                    lsb = mm & -mm
                    kept_by_elem[lsb.bit_length() - 1].append(m)
                    mm ^= lsb
        masks = kept
        if not masks:
            return -1
        union = 0
        for m in masks:
            union |= m
        if union & uncovered != uncovered:
            return -1

        elem_cover = {}
        for i, m in enumerate(masks):
            bit = 1 << i
            mm = m
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                elem_cover[e] = elem_cover.get(e, 0) | bit
                mm ^= lsb

        elems = list(_bits(uncovered))
        avg_deg = sum(deg[e] for e in elems) / max(1, len(elems))
        if avg_deg <= 11 or len(elems) <= 24:
            redundant = 0
            by_pop = sorted(elems, key=lambda e: elem_cover.get(e, 0).bit_count())
            for e in elems:
                ce = elem_cover.get(e, 0)
                ce_pop = ce.bit_count()
                for f in by_pop:
                    if f == e:
                        continue
                    cf = elem_cover.get(f, 0)
                    if cf.bit_count() > ce_pop:
                        break
                    if cf and (cf & ~ce) == 0 and (cf != ce or f < e):
                        redundant |= 1 << e
                        break
            if redundant:
                uncovered &= ~redundant
                masks = [m & uncovered for m in masks if m & uncovered]
                continue

        essential = 0
        for e in elems:
            c = elem_cover.get(e, 0)
            if c and (c & (c - 1)) == 0:
                essential = masks[c.bit_length() - 1]
                break
        if essential:
            forced += 1
            uncovered &= ~essential
            masks = [m & uncovered for m in masks if m & uncovered]
            continue
        break

    if not uncovered:
        return forced
    if not masks:
        return -1

    # --- structures for components, bounds and branching (built once) ---
    degrees = [0] * 64
    elem_idx = [[] for _ in range(64)]
    elem_masks = [[] for _ in range(64)]
    conflict = [0] * 64
    for i, m in enumerate(masks):
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            degrees[e] += 1
            elem_idx[e].append(i)
            elem_masks[e].append(m)
            conflict[e] |= m
            mm ^= lsb

    # --- connected components over elements ---
    remaining = uncovered
    comps = []
    while remaining:
        seed = remaining & -remaining
        comp = seed
        stack = [seed.bit_length() - 1]
        seen = {stack[0]}
        while stack:
            e = stack.pop()
            for m in elem_masks[e]:
                new = m & remaining & ~comp
                comp |= m & remaining
                mm = new
                while mm:
                    lsb = mm & -mm
                    f = lsb.bit_length() - 1
                    if f not in seen:
                        seen.add(f)
                        stack.append(f)
                    mm ^= lsb
        comps.append(comp)
        remaining &= ~comp
    if len(comps) > 1:
        total = forced
        for comp in comps:
            sub = solve_masks(comp, [m & comp for m in masks if m & comp])
            if sub < 0:
                return -1
            total += sub
        return total

    conflict_pop = [c.bit_count() for c in conflict]
    elems_list = list(_bits(uncovered))
    branch_elems = [e for _, _, e in sorted(
        (degrees[e], -conflict_pop[e], e) for e in elems_list)]
    conflict_elems = [e for _, _, e in sorted(
        (conflict_pop[e], degrees[e], e) for e in elems_list)]
    pack_order = [(1 << e, conflict[e]) for e in conflict_elems]
    branch_order = [(1 << e, e) for e in branch_elems]
    max_gain_root = max(m.bit_count() for m in masks)
    bits_root = uncovered.bit_count()

    weights, dual_sum = _dual_weights(uncovered, masks, elem_idx, degrees,
                                      branch_elems)
    lb = -(-dual_sum // SCALE)
    # Static maximal packings: pairwise non-co-coverable element sets.
    # In a node, uncovered packed elements each need a distinct set, so
    # popcount(rest & pack) > k prunes. Several orders, keep the largest.
    pack_orders = [conflict_elems, branch_elems, conflict_elems[::-1]]
    for seed in (0x9E3779B1, 0x85EBCA6B, 0xC2B2AE35):
        pack_orders.append([e for _, e in sorted(
            (((e + 1) * seed) & 0xFFFFFFFF, e) for e in elems_list)])
    packs = []
    for order in pack_orders:
        cand = uncovered
        pm = 0
        for e in order:
            if cand >> e & 1:
                pm |= 1 << e
                cand &= ~conflict[e]
                if not cand:
                    break
        if pm not in packs:
            packs.append(pm)
    packs.sort(key=int.bit_count, reverse=True)
    static_packs = packs[:3]
    while len(static_packs) < 3:
        static_packs.append(0)
    pack_lb = static_packs[0].bit_count()
    if pack_lb > lb:
        lb = pack_lb
    size_lb = -(-bits_root // max_gain_root)
    if size_lb > lb:
        lb = size_lb

    # --- upper bound: greedy + local improvement + a few restarts ---
    chosen = _greedy(uncovered, masks)
    if chosen is None:
        return -1
    chosen = _improve_pairs(_prune_redundant(chosen, uncovered), masks, uncovered)
    ub = len(chosen)
    # No randomized restarts: measured slower than letting the decision
    # search climb from lb (it stops at the first feasible k anyway).
    if ub <= lb:
        return forced + ub

    # --- packed gains for SWAR top-k bound ---
    packed0 = 0
    for i, m in enumerate(masks):
        packed0 |= m.bit_count() << (7 * i)
    lane_of_elem = [0] * 64
    for i, m in enumerate(masks):
        lane = 1 << (7 * i)
        mm = m
        while mm:
            lsb = mm & -mm
            lane_of_elem[lsb.bit_length() - 1] |= lane
            mm ^= lsb
    guard = _GUARD
    coeff = [0] + [(64 - t) * _ONES for t in range(1, max_gain_root + 1)]
    pack0, pack1, pack2 = static_packs

    memo = {}
    sys.setrecursionlimit(10000)

    def dfs(rest, k, dual_rest, packed):
        if not rest:
            return True
        if k <= 0:
            return False
        if dual_rest > k * SCALE:
            return False
        bits = rest.bit_count()
        if bits > k * max_gain_root:
            return False
        mv = memo.get(rest, -1)
        if mv >= k:
            return False
        if k == 1:
            # some lane gain == bits  <=>  count of lanes >= bits is > 0
            if bits <= 63 and (packed + (64 - bits) * _ONES) & guard:
                return True
            for m in masks:
                if m & rest == rest:
                    return True
            memo[rest] = 1
            return False
        if ((rest & pack0).bit_count() > k
                or (rest & pack1).bit_count() > k
                or (rest & pack2).bit_count() > k):
            if len(memo) < 400000:
                memo[rest] = k
            return False
        # dynamic greedy packing bound, early exit above k
        cand = rest
        cnt = 0
        for bit, conf in pack_order:
            if cand & bit:
                cnt += 1
                if cnt > k:
                    if len(memo) < 400000:
                        memo[rest] = k
                    return False
                cand &= ~conf
                if not cand:
                    break
        # SWAR top-k gain bound: sum of k largest gains must reach bits.
        # sum_topk = sum_{t>=1} min(k, #{gain >= t}); descending t with
        # early exits both ways. Root max gain bounds all lanes.
        acc = 0
        t = max_gain_root
        while t > 0:
            c = ((packed + coeff[t]) & guard).bit_count()
            acc += k if c > k else c
            if acc >= bits:
                break
            if acc + (t - 1) * k < bits:
                if len(memo) < 400000:
                    memo[rest] = k
                return False
            t -= 1
        else:
            if acc < bits:
                if len(memo) < 400000:
                    memo[rest] = k
                return False
        # branching element: first uncovered in (degree, -conflict) order
        best_e = -1
        for bit, e in branch_order:
            if rest & bit:
                best_e = e
                break
        cands = [((mr := m & rest).bit_count(), m, mr)
                 for m in elem_masks[best_e]]
        cands.sort(reverse=True)
        maximal = []
        for g, m, mr in cands:
            dominated = False
            for _, _, kmr in maximal:
                if mr | kmr == kmr:
                    dominated = True
                    break
            if not dominated:
                maximal.append((g, m, mr))
        for g, m, mr in maximal:
            new_rest = rest & ~m
            if not new_rest:
                return True
            covered_w = 0
            dec = 0
            x = mr
            while x:
                lsb = x & -x
                e = lsb.bit_length() - 1
                covered_w += weights[e]
                dec += lane_of_elem[e]
                x ^= lsb
            if dfs(new_rest, k - 1, dual_rest - covered_w, packed - dec):
                return True
        if len(memo) < 400000 and mv < k:
            memo[rest] = k
        return False

    for k in range(lb, ub):
        if dfs(uncovered, k, dual_sum, packed0):
            return forced + k
    return forced + ub


def solve_instance(u, masks):
    if u <= 0:
        return 0
    return solve_masks((1 << u) - 1, masks)


def main():
    import os
    # Graders mount one case as /input/<id>.in and read /output/<id>.out
    # (grade-local passes MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR instead).
    # Fall back to stdin/stdout only when no input file is present.
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    raw = None
    outpath = None
    try:
        names = [n for n in os.listdir(indir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(indir, name), "rb") as fh:
            raw = fh.read()
        outpath = os.path.join(outdir, name[:-3] + ".out")
    else:
        raw = sys.stdin.buffer.read()
    data = list(map(int, raw.split()))
    if not data:
        if outpath:
            os.makedirs(outdir, exist_ok=True)
            with open(outpath, "w") as fh:
                fh.write("")
        return
    t = data[0]
    p = 1
    out = []
    n = len(data)
    for _ in range(t):
        if p >= n:
            break
        u = data[p]
        m = data[p + 1] if p + 1 < n else 0
        p += 2
        masks = []
        for _ in range(m):
            if p >= n:
                break
            k = data[p]
            p += 1
            mask = 0
            for e in data[p:p + k]:
                if 0 <= e < 64:
                    mask |= 1 << e
            p += k
            masks.append(mask)
        out.append(str(solve_instance(u, masks)))
    text = "\n".join(out)
    if out:
        text += "\n"
    if outpath:
        os.makedirs(outdir, exist_ok=True)
        with open(outpath, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
