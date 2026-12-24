import os
import sys

sys.setrecursionlimit(10000)
BYTE_BITS = [tuple(i for i in range(8) if (b >> i) & 1) for b in range(256)]


def solve(u, sets):
    # Renumber elements rarest-first so the lowest set bit of an
    # uncovered mask is a good branching element.
    degree = [0] * u
    for elems in sets:
        for e in elems:
            degree[e] += 1
    if 0 in degree:
        return -1
    order = sorted(range(u), key=lambda e: degree[e])
    new_index = [0] * u
    newbit = [0] * u
    for ne, oe in enumerate(order):
        new_index[oe] = ne
        newbit[oe] = 1 << ne
    uniq = {}
    for elems in sets:
        if not elems:
            continue
        mask = 0
        for e in elems:
            mask |= newbit[e]
        if mask not in uniq:
            uniq[mask] = [new_index[e] for e in elems]
    full = (1 << u) - 1
    items = sorted(uniq.items(), key=lambda kv: -len(kv[1]))
    # Drop dominated subsets (a subset of another kept subset is never
    # needed) while building per-element indexes.
    kept = []
    kept_elems = []
    elem_idx = [[] for _ in range(u)]
    elem_union = [0] * u
    maxsz = [0] * u
    elem_setmask = [0] * u
    for mask, elems in items:
        cand = None
        for e in elems:
            sm = elem_setmask[e]
            cand = sm if cand is None else cand & sm
            if not cand:
                break
        if cand:
            continue
        idx = len(kept)
        kept.append(mask)
        kept_elems.append(elems)
        sz = len(elems)
        bit = 1 << idx
        for e in elems:
            elem_idx[e].append(idx)
            elem_union[e] |= mask
            elem_setmask[e] |= bit
            if sz > maxsz[e]:
                maxsz[e] = sz
    masks = kept
    if masks[0] == full:
        return 1
    # Integer dual weights: W[e] with every subset load at most 64, so
    # ceil(sum(W)/64) lower-bounds the answer. Polish by raising any
    # weight whose subsets all have slack.
    weights = [64 // maxsz[e] for e in range(u)]
    loads = [sum(map(weights.__getitem__, elems)) for elems in kept_elems]
    changed = True
    while changed:
        changed = False
        for e in range(u):
            idxs = elem_idx[e]
            if max(map(loads.__getitem__, idxs)) < 64:
                weights[e] += 1
                changed = True
                for i in idxs:
                    loads[i] += 1
    wsum0 = sum(weights)

    def packing_from(uncovered):
        rem = uncovered
        c = 0
        while rem:
            lsb = rem & -rem
            c += 1
            rem &= ~elem_union[lsb.bit_length() - 1]
        return c

    lb = max(packing_from(full), (wsum0 + 63) // 64)
    blocked = 0
    pack_c = 0
    for e in sorted(range(u), key=lambda e: elem_union[e].bit_count()):
        if not (blocked >> e) & 1:
            pack_c += 1
            blocked |= elem_union[e]
    if pack_c > lb:
        lb = pack_c
    # Greedy upper bound.
    unc = full
    ub = 0
    while unc:
        gains = [(m & unc).bit_count() for m in masks]
        unc &= ~masks[gains.index(max(gains))]
        ub += 1
    if ub == lb:
        return ub
    # Beam search for a better upper bound: keep the 40 states with
    # fewest uncovered elements at each depth, branching on the
    # subsets covering a rare uncovered element, with partition
    # exclusion (later branches exclude earlier candidates).
    states = [(full, 0)]
    depth = 0
    while states and depth < ub - 1:
        depth += 1
        children = {}
        for uncovered, excluded in states:
            mm = uncovered
            best_e = -1
            best_d = 100
            avail = ~excluded
            scanned = 0
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                mm ^= lsb
                scanned += 1
                d = (elem_setmask[e] & avail).bit_count()
                if d < best_d:
                    best_d = d
                    best_e = e
                    if d <= 1:
                        break
                if scanned >= 4:
                    break
            if best_d == 0:
                continue
            base = excluded
            for i in elem_idx[best_e]:
                if (excluded >> i) & 1:
                    continue
                child = uncovered & ~masks[i]
                if not child:
                    ub = depth
                    states = []
                    break
                nexcl = base | (1 << i)
                score = child.bit_count()
                old = children.get(child)
                if old is None or score < old[0]:
                    children[child] = (score, nexcl)
                base |= 1 << i
            if not states:
                break
        if not states or ub == lb or not children:
            break
        items2 = sorted(children.items(), key=lambda kv: kv[1][0])[:40]
        states = [(unc2, ex) for unc2, (score, ex) in items2]
    if ub == lb:
        return ub
    # Chunk tables: gains of all subsets packed one byte per subset in
    # a big integer, summed over the uncovered elements by table
    # lookup over 8-element chunks.
    nsets = len(masks)
    field = [0] * u
    for e in range(u):
        f = 0
        for i in elem_idx[e]:
            f |= 1 << (8 * i)
        field[e] = f
    tables = []
    for c in range(5):
        tbl = [0]
        for j in range(8):
            e = c * 8 + j
            f = field[e] if e < u else 0
            tbl = tbl + [x + f for x in tbl]
        tables.append(tbl)
    t0, t1, t2, t3, t4 = tables
    ones = sum(1 << (8 * i) for i in range(nsets))
    highs = ones << 7
    field_mask = [0xFF << (8 * i) for i in range(nsets)]
    failed = {}

    def dfs(uncovered, k, wsum, excluded, excl_fields):
        if not uncovered:
            return True
        if k == 0 or wsum > 64 * k:
            return False
        gains_int = (t0[uncovered & 255] + t1[(uncovered >> 8) & 255]
                     + t2[(uncovered >> 16) & 255] + t3[(uncovered >> 24) & 255]
                     + t4[(uncovered >> 32) & 255]) & ~excl_fields
        gains = bytearray(gains_int.to_bytes(nsets, "little"))
        pc = uncovered.bit_count()
        # Sum of the k largest gains, by counting gain values.
        need = k
        topk = 0
        kth = 0
        v = max(gains)
        while v > 0 and need > 0:
            cnt = gains.count(v)
            if cnt:
                if cnt >= need:
                    topk += v * need
                    kth = v
                    need = 0
                    break
                topk += v * cnt
                need -= cnt
            v -= 1
        if topk < pc:
            return False
        topk1 = topk - kth
        # Packing bound.
        rem = uncovered
        c = 0
        packing_mask = 0
        while rem:
            lsb = rem & -rem
            c += 1
            packing_mask |= lsb
            if c > k:
                return False
            rem &= ~elem_union[lsb.bit_length() - 1]
        if k >= 2:
            # Any subset in a k-cover gains at least gmin new elements;
            # exclude all subsets below that (parallel byte compare).
            gmin = pc - topk1
            if gmin > 1:
                less = highs & ~(((gains_int | highs) - gmin * ones) & highs)
                while less:
                    lsb = less & -less
                    i = (lsb.bit_length() - 8) // 8
                    excluded |= 1 << i
                    excl_fields |= field_mask[i]
                    less ^= lsb
        key = (uncovered, excluded)
        seen = failed.get(key)
        if seen is not None and seen >= k:
            return False
        # Branch on an uncovered element with few available subsets.
        mm = uncovered
        best_e = -1
        best_d = 100
        avail_mask = ~excluded
        scanned = 0
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            mm ^= lsb
            scanned += 1
            d = (elem_setmask[e] & avail_mask).bit_count()
            if d < best_d:
                best_d = d
                best_e = e
                if d <= 1:
                    break
            if scanned >= 12:
                break
        if best_d == 0:
            failed[key] = k
            return False
        cands = [i for i in elem_idx[best_e] if not (excluded >> i) & 1]
        cands.sort(key=gains.__getitem__, reverse=True)
        pruned = []
        kept_c = []
        for i in cands:
            gi = masks[i] & uncovered
            if any(gi & ~(masks[j] & uncovered) == 0 for j in kept_c):
                pruned.append(i)
            else:
                kept_c.append(i)
        base = excluded
        base_fields = excl_fields
        for i in pruned:
            base |= 1 << i
            base_fields |= field_mask[i]
        if k >= 2:
            filtered = []
            for i in kept_c:
                if pc - gains[i] > topk - max(gains[i], kth):
                    base |= 1 << i
                    base_fields |= field_mask[i]
                else:
                    filtered.append(i)
            kept_c = filtered
        if c == k:
            filtered = []
            for i in kept_c:
                if masks[i] & packing_mask == 0:
                    base |= 1 << i
                    base_fields |= field_mask[i]
                else:
                    filtered.append(i)
            kept_c = filtered
        for i in kept_c:
            m = masks[i]
            child = uncovered & ~m
            g = m & uncovered
            cw = wsum
            gg = g
            for chunk in range(5):
                for b in BYTE_BITS[gg & 255]:
                    cw -= weights[chunk * 8 + b]
                gg >>= 8
                if not gg:
                    break
            if cw > 64 * (k - 1):
                base |= 1 << i
                base_fields |= field_mask[i]
                continue
            if dfs(child, k - 1, cw, base | (1 << i), base_fields | field_mask[i]):
                return True
            base |= 1 << i
            base_fields |= field_mask[i]
        if seen is None or k > seen:
            failed[key] = k
        return False

    k = lb
    while k < ub:
        if dfs(full, k, wsum0, 0, 0):
            return k
        k += 1
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 1
    answers = []
    for _ in range(nums[0]):
        u = nums[pos]
        m_count = nums[pos + 1]
        pos += 2
        sets = []
        for _ in range(m_count):
            k = nums[pos]
            pos += 1
            sets.append(nums[pos:pos + k])
            pos += k
        answers.append(str(solve(u, sets)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
