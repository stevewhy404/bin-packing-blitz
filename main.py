import os
import sys
from random import Random
from bisect import bisect_left, bisect_right, insort

sys.setrecursionlimit(10000)


class _Restart(Exception):
    pass


def greedy(sizes, C, best_fit):
    # sizes: list of (size, orig) descending. Returns list of bins (lists of orig).
    bins = []          # list of [residual, [orig,...]]
    residuals = []     # sorted residuals for best fit: list of (residual, bin_index)
    for size, orig in sizes:
        placed = -1
        if best_fit:
            i = bisect_left(residuals, (size, -1))
            if i < len(residuals):
                placed = residuals.pop(i)[1]
        else:
            for j in range(len(bins)):
                if bins[j][0] >= size:
                    placed = j
                    break
        if placed < 0:
            bins.append([C - size, [orig]])
            placed = len(bins) - 1
        else:
            bins[placed][0] -= size
            bins[placed][1].append(orig)
        if best_fit:
            insort(residuals, (bins[placed][0], placed))
    return [b[1] for b in bins]


def subset_greedy(items, C, prefer_large):
    # items: list of (size, orig) descending. Repeatedly fill a bin around the
    # largest remaining item with a fullest subset (bitset subset-sum DP).
    rem = items[:]
    out = []
    while rem:
        first_size, first_orig = rem[0]
        rest = rem[1:]
        cap = C - first_size
        pref = [1]
        bits = 1
        mask = (1 << (cap + 1)) - 1
        for size, _ in rest:
            bits = (bits | (bits << size)) & mask
            pref.append(bits)
        target = bits.bit_length() - 1  # fullest achievable
        chosen = [first_orig]
        used = [0]
        s = target
        for i in range(len(rest), 0, -1):
            size, orig = rest[i - 1]
            can_skip = (pref[i - 1] >> s) & 1
            can_take = s >= size and ((pref[i - 1] >> (s - size)) & 1)
            take = can_take and not can_skip if prefer_large else can_take
            if take:
                chosen.append(orig)
                used.append(i)
                s -= size
        if s != 0:
            return None
        used_set = set(used)
        rem = [rem[i] for i in range(len(rem)) if i not in used_set]
        out.append(chosen)
    return out


def rand_greedy(items, C, target, total, rng, p_take, shuffle):
    # One randomised fullest-bin attempt; succeeds only with <= target bins.
    # Aborts as soon as accumulated waste exceeds the allowance.
    allowance = target * C - total
    rem = items[:]
    out = []
    waste = 0
    while rem:
        first_size, first_orig = rem[0]
        rest_idx = list(range(1, len(rem)))
        if shuffle:
            rng.shuffle(rest_idx)
        rest = [rem[i] for i in rest_idx]
        cap = C - first_size
        pref = [1]
        bits = 1
        mask = (1 << (cap + 1)) - 1
        for size, _ in rest:
            bits = (bits | (bits << size)) & mask
            pref.append(bits)
        s = bits.bit_length() - 1
        waste += cap - s
        if waste > allowance:
            return None
        chosen = [first_orig]
        used = {0}
        for i in range(len(rest), 0, -1):
            size, orig = rest[i - 1]
            can_skip = (pref[i - 1] >> s) & 1
            can_take = s >= size and ((pref[i - 1] >> (s - size)) & 1)
            if can_take and (not can_skip or rng.random() < p_take):
                chosen.append(orig)
                used.add(rest_idx[i - 1])
                s -= size
        if s != 0:
            return None
        rem = [rem[i] for i in range(len(rem)) if i not in used]
        out.append(chosen)
        if len(out) > target:
            return None
    return out if len(out) <= target else None


class Solver:
    """Bin-completion search: decide packability into exactly K bins.

    Each bin is filled around the largest remaining item, trying only
    maximal, undominated completions whose waste fits the total waste
    allowance, fullest / largest-items first.  Completions are generated
    combination-style; when at most two more items can join the bin
    (by count bounds or by size), the last item(s) are found by lookup
    instead of branching.  Failed remaining sets are memoised by mask.
    """

    def __init__(self, sizes_desc, C):
        self.sz = [s for s, _ in sizes_desc]
        self.orig = [o for _, o in sizes_desc]
        self.C = C
        self.failed = {}  # mask -> max bins_left for which it failed
        self.nodes = 0
        self.budget = None  # node budget for this attempt
        self.rng = None     # set for randomised candidate order

    def dfs(self, rem, mask, bins_left, waste):
        # rem: list of positions into sz, descending size.
        # waste = bins_left*C - sum of remaining sizes.
        if not rem:
            return []
        if bins_left == 1:
            return [rem] if waste >= 0 else None
        if len(rem) <= bins_left:
            return [[p] for p in rem]
        prev_fail = self.failed.get(mask)
        if prev_fail is not None and bins_left <= prev_fail:
            return None
        self.nodes += 1
        if self.budget is not None and self.nodes > self.budget:
            raise _Restart
        sz = self.sz
        C = self.C
        n = len(rem)
        rs = [sz[p] for p in rem]
        smallest = rs[-1]
        max_per_bin = C // smallest
        if n > bins_left * max_per_bin:
            self._fail(mask, bins_left)
            return None
        # counting bounds: items > C/(m+1) fit at most m per bin
        neg = [-s for s in rs]  # ascending, for bisect range lookups
        for m in range(1, max_per_bin):
            cnt = bisect_right(neg, -(C // (m + 1) + 1))
            if cnt > m * bins_left:
                self._fail(mask, bins_left)
                return None
            if cnt == 0:
                break

        low = C - waste
        if low < rs[0]:
            low = rs[0]
        # item-count bounds for this bin (exact-K packing)
        c_max = n - (bins_left - 1)
        if c_max > max_per_bin:
            c_max = max_per_bin
        c_min = n - (bins_left - 1) * max_per_bin
        need_by_size = -(-low // rs[0])
        if c_min < need_by_size:
            c_min = need_by_size
        if c_min < 1:
            c_min = 1

        suffix = [0] * (n + 1)
        for i in range(n - 1, -1, -1):
            suffix[i] = suffix[i + 1] + rs[i]
        chosen = [0]
        result = [None]

        def try_candidate(total):
            # chosen: indices into rem. Check maximal / undominated against
            # excluded items, then recurse. Return True if solved.
            cand_set = set(chosen)
            new_rem = [rem[i] for i in range(n) if i not in cand_set]
            new_mask = mask
            for i in chosen:
                new_mask &= ~(1 << rem[i])
            sub = self.dfs(new_rem, new_mask, bins_left - 1,
                           waste - (C - total))
            if sub is not None:
                result[0] = [[rem[i] for i in chosen]] + sub
                return True
            return False

        def valid(total, max_excl, min_excl):
            # maximal: smallest excluded item does not fit
            if min_excl <= C - total:
                return False
            # undominated: no excluded item can replace the smallest chosen
            if len(chosen) > 1 and total + max_excl - rs[chosen[-1]] <= C:
                return False
            return True

        def gen(start, total, max_excl, min_excl):
            # Decide items rem[start:]; chosen holds picks so far (indices
            # < start, plus 0). max_excl/min_excl summarise skipped items
            # among rem[1:start]. Return True if solved below.
            cap = C - total
            count = len(chosen)
            # how many more items could still join?
            if smallest > cap:
                more = 0
            elif smallest * 2 > cap:
                more = 1
            elif smallest * 3 > cap:
                more = 2
            else:
                more = 99
            room = c_max - count
            if more > room:
                more = room
            must = c_min - count  # at least this many more

            if more == 0:
                if must <= 0 and total >= low:
                    mx = max_excl
                    mn = min_excl
                    if start < n:
                        if rs[start] > mx:
                            mx = rs[start]
                        if smallest < mn:
                            mn = smallest
                    if valid(total, mx, mn):
                        return try_candidate(total)
                return False

            if more == 1:
                # last item by lookup: size in [low-total, cap]
                lo_size = low - total
                if must <= 0:
                    lo_size = max(lo_size, 1)
                a = bisect_left(neg, -cap, start, n)
                b = bisect_right(neg, -lo_size, start, n)
                js = list(range(a, b))
                if self.rng is not None:
                    self.rng.shuffle(js)
                seen = set()
                for j in js:
                    if rs[j] in seen:
                        continue
                    seen.add(rs[j])
                    mx = max_excl
                    mn = min_excl
                    if j > start:
                        if rs[start] > mx:
                            mx = rs[start]
                        if rs[j - 1] < mn:
                            mn = rs[j - 1]
                    if j + 1 < n:
                        if rs[j + 1] > mx:
                            mx = rs[j + 1]
                        if smallest < mn:
                            mn = smallest
                    chosen.append(j)
                    ok = valid(total + rs[j], mx, mn) and \
                        try_candidate(total + rs[j])
                    chosen.pop()
                    if ok:
                        return True
                if must <= 0 and total >= low:
                    mx = max_excl
                    mn = min_excl
                    if start < n:
                        if rs[start] > mx:
                            mx = rs[start]
                        if smallest < mn:
                            mn = smallest
                    if valid(total, mx, mn):
                        return try_candidate(total)
                return False

            if more == 2:
                # last pair (or single) by lookup
                need_lo = low - total
                # pairs first (fuller), j ascending = larger item first
                pairs = []
                for j in range(start, n):
                    sj = rs[j]
                    if sj > cap:
                        continue
                    if total + suffix[j] < low:
                        break
                    if j > start and sj == rs[j - 1]:
                        continue
                    # partner size in [need_lo-sj, cap-sj], index > j
                    a = bisect_left(neg, -(cap - sj), j + 1, n)
                    b = bisect_right(neg, -(need_lo - sj), j + 1, n)
                    seen = -1
                    for k in range(a, b):
                        if rs[k] == seen:
                            continue
                        seen = rs[k]
                        mx = max_excl
                        mn = min_excl
                        if j > start:
                            if rs[start] > mx:
                                mx = rs[start]
                            if rs[j - 1] < mn:
                                mn = rs[j - 1]
                        if k > j + 1:
                            if rs[j + 1] > mx:
                                mx = rs[j + 1]
                            if rs[k - 1] < mn:
                                mn = rs[k - 1]
                        if k + 1 < n:
                            if rs[k + 1] > mx:
                                mx = rs[k + 1]
                            if smallest < mn:
                                mn = smallest
                        if valid(total + sj + rs[k], mx, mn):
                            pairs.append((j, k))
                if self.rng is not None:
                    self.rng.shuffle(pairs)
                for j, k in pairs:
                    chosen.append(j)
                    chosen.append(k)
                    ok = try_candidate(total + rs[j] + rs[k])
                    chosen.pop()
                    chosen.pop()
                    if ok:
                        return True
                # single last item, if count allows
                if must <= 1:
                    a = bisect_left(neg, -cap, start, n)
                    b = bisect_right(neg, -need_lo, start, n)
                    js = list(range(a, b))
                    if self.rng is not None:
                        self.rng.shuffle(js)
                    seen = set()
                    for j in js:
                        if rs[j] in seen:
                            continue
                        seen.add(rs[j])
                        mx = max_excl
                        mn = min_excl
                        if j > start:
                            if rs[start] > mx:
                                mx = rs[start]
                            if rs[j - 1] < mn:
                                mn = rs[j - 1]
                        if j + 1 < n:
                            if rs[j + 1] > mx:
                                mx = rs[j + 1]
                            if smallest < mn:
                                mn = smallest
                        chosen.append(j)
                        ok = valid(total + rs[j], mx, mn) and \
                            try_candidate(total + rs[j])
                        chosen.pop()
                        if ok:
                            return True
                if must <= 0 and total >= low:
                    mx = max_excl
                    mn = min_excl
                    if start < n:
                        if rs[start] > mx:
                            mx = rs[start]
                        if smallest < mn:
                            mn = smallest
                    if valid(total, mx, mn):
                        return try_candidate(total)
                return False

            # general case: branch on next chosen item, larger first
            js = []
            for j in range(start, n):
                sj = rs[j]
                if total + suffix[j] < low:
                    break
                if sj > cap:
                    continue
                if j > start and sj == rs[j - 1]:
                    continue  # symmetric duplicate at this level
                if count + 1 + (n - j - 1) < c_min:
                    break
                js.append(j)
            if self.rng is not None:
                self.rng.shuffle(js)
            for j in js:
                sj = rs[j]
                mx = max_excl
                mn = min_excl
                if j > start:
                    if rs[start] > mx:
                        mx = rs[start]
                    if rs[j - 1] < mn:
                        mn = rs[j - 1]
                chosen.append(j)
                if gen(j + 1, total + sj, mx, mn):
                    return True
                chosen.pop()
            # candidate with no more items
            if must <= 0 and total >= low:
                mx = max_excl
                mn = min_excl
                if start < n:
                    if rs[start] > mx:
                        mx = rs[start]
                    if smallest < mn:
                        mn = smallest
                if valid(total, mx, mn):
                    return try_candidate(total)
            return False

        if gen(1, rs[0], 0, 10 ** 9):
            return result[0]
        self._fail(mask, bins_left)
        return None

    def _fail(self, mask, bins_left):
        old = self.failed.get(mask)
        if old is None or bins_left > old:
            self.failed[mask] = bins_left


def solve(C, sizes):
    n = len(sizes)
    if n == 0:
        return []
    items = sorted(((s, i) for i, s in enumerate(sizes)), reverse=True)
    total = sum(sizes)
    lb = -(-total // C)
    desc = [s for s, _ in items]
    for m in range(1, 10):
        cnt = 0
        for s in desc:
            if s * (m + 1) > C:
                cnt += 1
            else:
                break
        b = -(-cnt // m)
        if b > lb:
            lb = b
    big_resid = 0
    n_big = 0
    small_total = 0
    for s in desc:
        if 2 * s > C:
            n_big += 1
            big_resid += C - s
        else:
            small_total += s
    if small_total > big_resid:
        b = n_big + -(-(small_total - big_resid) // C)
        if b > lb:
            lb = b
    best = None
    for cand in (greedy(items, C, True), greedy(items, C, False),
                 subset_greedy(items, C, True), subset_greedy(items, C, False)):
        if cand is not None and (best is None or len(cand) < len(best)):
            best = cand
            if len(best) == lb:
                return best
    # randomised fullest-bin attempts at the lower bound (fixed seed,
    # so both graded runs write identical bytes)
    rng = Random(20261224)
    for attempt in range(10):
        p_take, shuffle = ((0.85, False), (0.15, False),
                           (0.5, True), (0.5, False))[attempt % 4]
        cand = rand_greedy(items, C, lb, total, rng, p_take, shuffle)
        if cand is not None:
            return cand
    solver = Solver(items, C)
    rem = list(range(n))
    mask = (1 << n) - 1
    for k in range(lb, len(best)):
        # systematic first; if it runs long, randomised restarts (sharing
        # the failed-set memo), then systematic without a budget
        attempts = ((None, 4000), (11, 1500), (22, 1500),
                    (33, 3000), (44, 3000), (None, None))
        for seed, budget in attempts:
            solver.rng = Random(seed) if seed is not None else None
            solver.budget = budget
            solver.nodes = 0
            try:
                res = solver.dfs(rem, mask, k, k * C - total)
            except _Restart:
                continue
            if res is not None:
                return [[solver.orig[p] for p in b] for b in res]
            break  # proven infeasible for this k
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    C, n = data[0], data[1]
    sizes = data[2:2 + n]
    bins = solve(C, sizes)
    text = "\n".join(" ".join(map(str, b)) for b in bins)
    if text:
        text += "\n"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write(text)


if __name__ == "__main__":
    main()
