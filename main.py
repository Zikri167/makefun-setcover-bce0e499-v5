import os
import sys
from math import ceil


def solve_one(U, raw):
    full = (1 << U) - 1
    seen = set()
    masks = []
    union = 0
    for a in raw:
        if a and a not in seen:
            seen.add(a)
            masks.append(a)
            union |= a
    if union != full:
        return -1
    if full in seen:
        return 1

    # bits per subset, degree, largest subset per element
    deg = [0] * U
    items = []
    for a in masks:
        bits = []
        m = a
        while m:
            lsb = m & -m
            e = lsb.bit_length() - 1
            bits.append(e)
            deg[e] += 1
            m ^= lsb
        items.append((len(bits), a, bits))
    items.sort(reverse=True)

    # drop dominated subsets: a subset contained in another kept subset
    kept = []
    by_elem = [[] for _ in range(U)]
    degk = [0] * U
    maxszk = [0] * U
    for pc, a, bits in items:
        e0 = bits[0]
        d0 = deg[e0]
        for e in bits:
            if deg[e] < d0:
                d0 = deg[e]
                e0 = e
        dominated = False
        for b in by_elem[e0]:
            if a & ~b == 0:
                dominated = True
                break
        if dominated:
            continue
        kept.append((pc, a, bits))
        for e in bits:
            by_elem[e].append(a)
            degk[e] += 1
            if pc > maxszk[e]:
                maxszk[e] = pc

    # relabel: rarest element gets the lowest bit
    order = sorted(range(U), key=lambda e: (degk[e], -maxszk[e]))
    newpos = [0] * U
    for pos, e in enumerate(order):
        newpos[e] = pos

    n = len(kept)
    masks = []
    cand = [[] for _ in range(U)]
    neigh = [0] * U
    vec = [0] * U
    sizes = []
    for i, (pc, a, bits) in enumerate(kept):
        nm = 0
        lane = 1 << (8 * i)
        nbits = [newpos[e] for e in bits]
        for e in nbits:
            nm |= 1 << e
        masks.append(nm)
        sizes.append(pc)
        for e in nbits:
            cand[e].append(i)
            neigh[e] |= nm
            vec[e] |= lane

    # root lower bounds: size prefix, greedy packing, fractional
    lb = 1
    acc = 0
    for t, pc in enumerate(sizes, 1):
        acc += pc
        if acc >= U:
            if t > lb:
                lb = t
            break
    r = full
    cnt = 0
    while r:
        cnt += 1
        lsb = r & -r
        r &= ~neigh[lsb.bit_length() - 1]
    if cnt > lb:
        lb = cnt
    frac = ceil(sum(1.0 / s for s in maxszk) - 1e-9)
    if frac > lb:
        lb = frac

    packed0 = int.from_bytes(bytes(sizes), "little")
    ones = int.from_bytes(b"\x01" * n, "little")
    high = int.from_bytes(b"\x80" * n, "little")
    allff = int.from_bytes(b"\xff" * n, "little")
    clear = [allff ^ (0xFF << (8 * i)) for i in range(n)]
    maxsize = sizes[0]
    subcache = {}

    def dfs(rem, k, packed, keep, depth,
            masks=masks, cand=cand, neigh=neigh, vec=vec, clear=clear,
            ones=ones, high=high, maxsize=maxsize,
            subcache=subcache, n=n):
        pc = rem.bit_count()
        eff = packed & keep
        gains = eff.to_bytes(n, "little")
        if k == 1:
            e = (rem & -rem).bit_length() - 1
            for i in cand[e]:
                if gains[i] == pc:
                    return True
            return False
        if pc <= k:
            r = rem
            while r:
                lsb = r & -r
                e = lsb.bit_length() - 1
                r ^= lsb
                for i in cand[e]:
                    if gains[i]:
                        break
                else:
                    return False
            return True
        # SWAR top-k / top-(k-1) gain bound
        v = pc if pc < maxsize else maxsize
        cur = (eff | high) - v * ones
        sk = 0
        sk1 = 0
        km1 = k - 1
        while v:
            c = (cur & high).bit_count()
            if c >= k:
                sk += k * v
                sk1 += km1 * v
                break
            sk += c
            sk1 += c if c < km1 else km1
            if sk >= pc and sk1 >= pc - 1:
                break
            cur += ones
            v -= 1
        if sk < pc:
            return False
        if depth <= 1:
            r = rem
            cnt = 0
            while r:
                cnt += 1
                if cnt > k:
                    return False
                lsb = r & -r
                r &= ~neigh[lsb.bit_length() - 1]
        need = pc - sk1
        if need < 1:
            need = 1
        e = (rem & -rem).bit_length() - 1
        cands = []
        for i in cand[e]:
            g = gains[i]
            if g >= need:
                cands.append((g, i, masks[i] & rem))
        if not cands:
            return False
        cands.sort(reverse=True)
        branches = []
        kept_gm = []
        for key in cands:
            gm = key[2]
            for kg in kept_gm:
                if gm & ~kg == 0:
                    break
            else:
                kept_gm.append(gm)
                branches.append(key)
        for key in branches:
            i = key[1]
            gm = key[2]
            nrem = rem ^ gm
            if nrem == 0:
                return True
            sub = subcache.get(gm)
            if sub is None:
                sub = 0
                g = gm
                while g:
                    lsb = g & -g
                    sub += vec[lsb.bit_length() - 1]
                    g ^= lsb
                subcache[gm] = sub
            if dfs(nrem, k - 1, packed - sub, keep, depth + 1):
                return True
            keep &= clear[i]
        return False

    k = lb
    while not dfs(full, k, packed0, allff, 0):
        k += 1
    return k


def solve_data(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    it = iter(nums)
    nxt = it.__next__
    out = []
    for _ in range(nxt()):
        U = nxt()
        M = nxt()
        raw = []
        for _ in range(M):
            mask = 0
            for _ in range(nxt()):
                mask |= 1 << nxt()
            raw.append(mask)
        out.append(str(solve_one(U, raw)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if not names:
        sys.stdout.write(solve_data(sys.stdin.buffer.read()))
        return
    os.makedirs("/output", exist_ok=True)
    for name in names:
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(solve_data(data))


if __name__ == "__main__":
    main()
