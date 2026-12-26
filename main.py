import os
import sys

_BITS = tuple(1 << i for i in range(40))


def _solve_component(comp_mask: int, comp_subs: list[int]) -> int:
    # After exact reductions, every element in comp_mask is in >= 2 subsets,
    # no subset covers comp_mask alone, and subsets are inclusion-maximal.
    if len(comp_subs) <= 3:
        return 2

    # Extract active elements and compute degree & conflict-neighborhood size.
    elems = []
    m = comp_mask
    while m:
        lsb = m & -m
        elems.append(lsb.bit_length() - 1)
        m ^= lsb

    k = len(elems)
    deg = {}
    nbr = {}
    for e in elems:
        deg[e] = 0
        nbr[e] = 0
    for s in comp_subs:
        x = s
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            deg[e] += 1
            nbr[e] |= s
            x ^= lsb

    # Order elements by (fewest covering subsets, smallest neighborhood, original id)
    # so (rem & -rem) always picks the rarest uncovered element in O(1).
    elems.sort(key=lambda e: (deg[e], nbr[e].bit_count(), e))
    remap = {e: i for i, e in enumerate(elems)}

    remapped_subs = []
    for s in comp_subs:
        ns = 0
        x = s
        while x:
            lsb = x & -x
            ns |= _BITS[remap[lsb.bit_length() - 1]]
            x ^= lsb
        remapped_subs.append(ns)

    # Sort subsets by descending size (tie-break by bitmask for determinism).
    remapped_subs.sort(key=lambda s: (s.bit_count(), s), reverse=True)
    subs = tuple(remapped_subs)
    sub_sizes = tuple(s.bit_count() for s in subs)
    subs_with_sz = tuple(zip(subs, sub_sizes))

    # Prefix sums of the d largest subset sizes.
    prefix_sums = [0]
    acc = 0
    for sz in sub_sizes:
        acc += sz
        prefix_sums.append(acc)

    full = (1 << k) - 1

    # Per-element precomputed tables.
    elem_subs_list = [[] for _ in range(k)]
    nbr_mask = [0] * k
    for s in subs:
        x = s
        while x:
            lsb = x & -x
            e = lsb.bit_length() - 1
            elem_subs_list[e].append(s)
            nbr_mask[e] |= s
            x ^= lsb

    elem_subs = tuple(tuple(lst) for lst in elem_subs_list)
    elem_max_sz = tuple(lst[0].bit_count() for lst in elem_subs)
    nbr_mask_t = tuple(nbr_mask)

    # Deterministic greedy upper bounds (standard max-gain & rarest-element greedy).
    u = full
    ub = 0
    while u:
        best_s = 0
        best_c = -1
        for s, sz in subs_with_sz:
            if sz <= best_c:
                break
            c = (s & u).bit_count()
            if c > best_c:
                best_c = c
                best_s = s
        u &= ~best_s
        ub += 1

    u = full
    ub2 = 0
    while u:
        e = (u & -u).bit_length() - 1
        best_s = 0
        best_c = -1
        for s in elem_subs[e]:
            c = (s & u).bit_count()
            if c > best_c:
                best_c = c
                best_s = s
        u &= ~best_s
        ub2 += 1
    if ub2 < ub:
        ub = ub2

    # Root lower bounds: volume bound + packing bounds (default & min-neighborhood order).
    lb_vol = 2
    while lb_vol < len(prefix_sums) and prefix_sums[lb_vol] < k:
        lb_vol += 1

    avail = full
    lb_pack = 0
    while avail:
        e = (avail & -avail).bit_length() - 1
        lb_pack += 1
        avail &= ~nbr_mask_t[e]

    # Second greedy packing ordering by smallest conflict neighborhood at root.
    order_nbr = sorted(range(k), key=lambda e: (nbr_mask_t[e].bit_count(), len(elem_subs[e]), e))
    avail = full
    lb_pack2 = 0
    for e in order_nbr:
        if (avail >> e) & 1:
            lb_pack2 += 1
            avail &= ~nbr_mask_t[e]
            if not avail:
                break

    lb = max(lb_vol, lb_pack, lb_pack2, 2)
    if lb >= ub:
        return ub

    failed: dict[int, int] = {}

    def dfs(rem: int, d: int) -> bool:
        if failed.get(rem, 0) >= d:
            return False
        u_cnt = rem.bit_count()
        if u_cnt > prefix_sums[d]:
            return False

        if d == 2:
            e1 = (rem & -rem).bit_length() - 1
            a1 = rem & ~nbr_mask_t[e1]
            if a1:
                e2 = (a1 & -a1).bit_length() - 1
                if a1 & ~nbr_mask_t[e2]:
                    failed[rem] = 2
                    return False
                if elem_max_sz[e1] + elem_max_sz[e2] < u_cnt:
                    failed[rem] = 2
                    return False
            for s1 in elem_subs[e1]:
                nxt = rem & ~s1
                if not nxt:
                    return True
                e2 = (nxt & -nxt).bit_length() - 1
                for s2 in elem_subs[e2]:
                    if not (nxt & ~s2):
                        return True
            failed[rem] = 2
            return False

        # Packing + weighted-size lower bound.
        avail = rem
        pack = 0
        max_cov = 0
        while avail:
            if pack == d:
                failed[rem] = d
                return False
            pe = (avail & -avail).bit_length() - 1
            pack += 1
            max_cov += elem_max_sz[pe]
            avail &= ~nbr_mask_t[pe]
        if max_cov + prefix_sums[d - pack] < u_cnt:
            failed[rem] = d
            return False

        # Effective maximum subset size bound: need >= ceil(u_cnt / d).
        need = (u_cnt + d - 1) // d
        for s, sz in subs_with_sz:
            if sz < need:
                failed[rem] = d
                return False
            if (s & rem).bit_count() >= need:
                break
        else:
            failed[rem] = d
            return False

        # Branch on rarest uncovered element; prune locally dominated candidates.
        be = (rem & -rem).bit_length() - 1
        effs = []
        for s in elem_subs[be]:
            m = s & rem
            if m == rem:
                return True
            effs.append((m.bit_count(), m))
        effs.sort(reverse=True)

        tried = []
        nd = d - 1
        for _, m in effs:
            for tm in tried:
                if not (m & ~tm):
                    break
            else:
                tried.append(m)
                if dfs(rem ^ m, nd):
                    return True

        failed[rem] = d
        return False

    for limit in range(lb, ub):
        if dfs(full, limit):
            return limit
    return ub


def solve_case(u_count: int, raw_subsets: list[int]) -> int:
    full = (1 << u_count) - 1
    if not raw_subsets:
        return -1

    # Deduplicate non-empty subsets and verify full coverage.
    union = 0
    unique_subs = set()
    for s in raw_subsets:
        if s:
            if s == full:
                return 1
            union |= s
            unique_subs.add(s)

    if union != full:
        return -1

    rem = full
    forced = 0
    subs = list(unique_subs)

    # Exact fixed-point reduction loop:
    # (B) subset dominance, (A) forced/essential subsets, (C) element dominance.
    while True:
        # Step B: intersect with rem, deduplicate, drop dominated subsets.
        masked_set = set()
        for s in subs:
            ms = s & rem
            if ms:
                if ms == rem:
                    return forced + 1
                masked_set.add(ms)
        cand = sorted(masked_set, key=lambda s: (s.bit_count(), s), reverse=True)
        kept = []
        for s in cand:
            for k in kept:
                if not (s & ~k):
                    break
            else:
                kept.append(s)
        subs = kept

        # Step A: find elements covered by exactly one subset.
        once = 0
        twice = 0
        for s in subs:
            twice |= once & s
            once |= s
        unique_elems = once & ~twice
        if unique_elems:
            for s in subs:
                if s & unique_elems:
                    forced += 1
                    rem &= ~s
            if not rem:
                return forced
            continue

        # Step C: element dominance — if every subset covering u also covers v, drop v.
        active = []
        x = rem
        while x:
            lsb = x & -x
            active.append(lsb.bit_length() - 1)
            x ^= lsb

        cover_mask = [0] * u_count
        for idx, s in enumerate(subs):
            bit = 1 << idx
            x = s
            while x:
                lsb = x & -x
                cover_mask[lsb.bit_length() - 1] |= bit
                x ^= lsb

        active.sort(key=lambda e: (cover_mask[e].bit_count(), cover_mask[e], e))
        kept_elems = []
        new_rem = 0
        for e in active:
            cm = cover_mask[e]
            for ke in kept_elems:
                if not (cover_mask[ke] & ~cm):
                    break
            else:
                kept_elems.append(e)
                new_rem |= _BITS[e]

        if new_rem != rem:
            rem = new_rem
            continue

        break

    # Decompose into independent connected components.
    ans = forced
    remaining = subs
    while remaining:
        seed = remaining[0]
        comp_mask = seed
        comp = [seed]
        rest = remaining[1:]
        changed = True
        while changed and rest:
            changed = False
            next_rest = []
            for s in rest:
                if s & comp_mask:
                    comp_mask |= s
                    comp.append(s)
                    changed = True
                else:
                    next_rest.append(s)
            rest = next_rest
        ans += _solve_component(comp_mask, comp)
        remaining = rest

    return ans


def solve_batch(raw_text: bytes) -> str:
    tokens = raw_text.split()
    if not tokens:
        return ""
    it = iter(map(int, tokens))
    t_cases = next(it)
    out = []
    bits = _BITS
    for _ in range(t_cases):
        u_count = next(it)
        m_count = next(it)
        subsets = []
        for _ in range(m_count):
            k = next(it)
            mask = 0
            for _ in range(k):
                mask |= bits[next(it)]
            if mask:
                subsets.append(mask)
        out.append(str(solve_case(u_count, subsets)))
    return "\n".join(out) + "\n"


def _resolve_io() -> tuple[str | None, str | None]:
    env_in = os.environ.get("MAKEFUN_INPUT_DIR")
    candidates = []
    if env_in:
        candidates.append(env_in)
    if "/input" not in candidates:
        candidates.append("/input")

    for in_dir in candidates:
        if os.path.isdir(in_dir):
            in_files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
            if in_files:
                in_name = in_files[0]
                in_path = os.path.join(in_dir, in_name)
                out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
                os.makedirs(out_dir, exist_ok=True)
                out_path = os.path.join(out_dir, in_name[:-3] + ".out")
                return in_path, out_path
    return None, None


def main() -> None:
    sys.setrecursionlimit(2000)
    in_path, out_path = _resolve_io()
    if in_path is not None and out_path is not None:
        with open(in_path, "rb") as f:
            raw = f.read()
        result = solve_batch(raw)
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            f.write(result)
    else:
        raw = sys.stdin.buffer.read()
        result = solve_batch(raw)
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
