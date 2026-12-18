import gc
import os

# Compact 6-bit tables for digits 1..6 (bit d-1 => 1, 2, 4, 8, 16, 32)
_D_V2 = (0, 0, 1, 0, 2, 0, 1)
_D_V3 = (0, 0, 0, 1, 0, 0, 1)
_D_V5 = (0, 0, 0, 0, 0, 1, 0)
_POPCNT = tuple(m.bit_count() for m in range(64))
_BIT_TO_DIG = tuple(0 if m == 0 or (m & (m - 1)) else m.bit_length() for m in range(64))
_BIT_TO_IDX = tuple(0 if m == 0 or (m & (m - 1)) else m.bit_length() - 1 for m in range(64))
_LSB_DIG = tuple(0 if m == 0 else (m & -m).bit_length() for m in range(64))
_MSB_DIG = tuple(0 if m == 0 else m.bit_length() for m in range(64))
_BITS_TUPLE = tuple(tuple(1 << i for i in range(6) if m & (1 << i)) for m in range(64))
_DIG_BITS = tuple(tuple((i + 1, 1 << i) for i in range(6) if m & (1 << i)) for m in range(64))
_POW2 = {1 << i: i for i in range(108)}
_V2_MIN = tuple(0 if m == 0 else min(_D_V2[d] for d in range(1, 7) if m & (1 << (d - 1))) for m in range(64))
_V2_MAX = tuple(0 if m == 0 else max(_D_V2[d] for d in range(1, 7) if m & (1 << (d - 1))) for m in range(64))
_V2_RANGE = ((21, 55, 63, 63), (0, 34, 42, 42), (0, 0, 8, 8), (0, 0, 0, 0))
_RANGE_MASK = (
    (0, 1, 3, 7, 15, 31, 63, 63),
    (0, 1, 3, 7, 15, 31, 63, 63),
    (0, 0, 2, 6, 14, 30, 62, 62),
    (0, 0, 0, 4, 12, 28, 60, 60),
    (0, 0, 0, 0, 8, 24, 56, 56),
    (0, 0, 0, 0, 0, 16, 48, 48),
    (0, 0, 0, 0, 0, 0, 32, 32),
    (0, 0, 0, 0, 0, 0, 0, 0),
)
_EXP1_BIT = (1, 16, 4, 0, 2, 0, 32, 0, 8, 0, 0, 0)
_FMT = {4: "%d %d %d %d\n" * 4, 5: "%d %d %d %d %d\n" * 5, 6: "%d %d %d %d %d %d\n" * 6}

# Lazy caches (zero unused startup work)
_FACT_CACHE = {}
_MUL_OK_CACHE = {}
_PAIR_CACHE = {}
_GEOM_CACHE = {}


def _build_geom(n):
    nn = n * n
    row_of = tuple(i // n for i in range(nn))
    col_of = tuple(i % n for i in range(nn))
    row_bit = tuple(1 << (i // n) for i in range(nn))
    col_bit = tuple(1 << (i % n) for i in range(nn))
    cell_bit = tuple(1 << i for i in range(nn))
    row_cells = tuple(tuple(r * n + c for c in range(n)) for r in range(n))
    col_cells = tuple(tuple(r * n + c for r in range(n)) for c in range(n))
    peers = tuple(
        tuple([r * n + c2 for c2 in range(n) if c2 != c] + [r2 * n + c for r2 in range(n) if r2 != r])
        for r in range(n) for c in range(n)
    )
    g = (nn, (1 << n) - 1, row_of, col_of, row_bit, col_bit, cell_bit, row_cells, col_cells, peers)
    _GEOM_CACHE[n] = g
    return g


def _build_fact(x):
    y = x
    e2 = e3 = e5 = 0
    while (y & 1) == 0:
        y >>= 1
        e2 += 1
    while y % 3 == 0:
        y //= 3
        e3 += 1
    while y % 5 == 0:
        y //= 5
        e5 += 1
    r = (e2, e3, e5)
    _FACT_CACHE[x] = r
    return r


def _build_mul_ok(key, n, k, e2, e3, e5):
    r = k - 1
    mask = 0
    for d in range(1, n + 1):
        r2 = e2 - _D_V2[d]
        r3 = e3 - _D_V3[d]
        r5 = e5 - _D_V5[d]
        if r2 >= 0 and r3 >= 0 and r5 >= 0 and r5 + r3 <= r:
            if (n == 6 and r2 + r3 + 2 * r5 <= 2 * r) or (n < 6 and r2 + 2 * r3 + 2 * r5 <= 2 * r):
                mask |= 1 << (d - 1)
    _MUL_OK_CACHE[key] = mask
    return mask


def _build_pair_tbl(key, tag, val, diff):
    pairs = []
    if tag == 0:
        for a in range(1, 7 - val):
            b0 = 1 << (a - 1)
            b1 = 1 << (a + val - 1)
            pairs.append((b0, b1))
            pairs.append((b1, b0))
    elif tag == 1:
        if val == 1:
            pairs = [(1 << i, 1 << i) for i in range(6)]
        else:
            for d in range(1, 7):
                if d * val <= 6:
                    b0 = 1 << (d - 1)
                    b1 = 1 << (d * val - 1)
                    pairs.append((b0, b1))
                    pairs.append((b1, b0))
    elif tag == 2:
        for a in range(1, 7):
            b = val - a
            if 1 <= b <= 6 and (not diff or a != b):
                pairs.append((1 << (a - 1), 1 << (b - 1)))
    else:
        e2 = val >> 4
        e3 = (val >> 2) & 3
        e5 = val & 3
        for a in range(1, 7):
            r2 = e2 - _D_V2[a]
            r3 = e3 - _D_V3[a]
            r5 = e5 - _D_V5[a]
            if 0 <= r2 <= 2 and 0 <= r3 <= 1 and 0 <= r5 <= 1:
                bb = _EXP1_BIT[(r2 << 2) | (r3 << 1) | r5]
                if bb and (not diff or bb != (1 << (a - 1))):
                    pairs.append((1 << (a - 1), bb))
    if not pairs:
        _PAIR_CACHE[key] = 0
        return 0
    tbl = [0] * 64
    for m in range(1, 64):
        rm = 0
        for b0, b1 in pairs:
            if m & b0:
                rm |= b1
        tbl[m] = rm
    res = tuple(tbl)
    _PAIR_CACHE[key] = res
    return res


def _solve_dlx(
    n, row_of, col_of, cages, cand, val, row_free, col_free,
    _bit_to_idx=_BIT_TO_IDX, _dig_bits=_DIG_BITS, _d_v2=_D_V2, _d_v3=_D_V3, _d_v5=_D_V5,
    _exp1_bit=_EXP1_BIT, _bit_to_dig=_BIT_TO_DIG, _lsb_dig=_LSB_DIG, _msb_dig=_MSB_DIG,
    _popcnt=_POPCNT, _pow2=_POW2,
):
    unsolved_info = []
    for cg in cages:
        if cg[0] == 0:
            if val[cg[1]] == 0 or val[cg[2]] == 0:
                unsolved_info.append((1 if (val[cg[1]] or val[cg[2]]) else 2, cg))
        else:
            rk = sum(1 for c in cg[1] if val[c] == 0)
            if rk:
                unsolved_info.append((rk, cg))
    unsolved_info.sort(key=lambda x: x[0])

    c_cnt = len(unsolved_info)
    rd_idx = [-1] * (n * 6)
    cd_idx = [-1] * (n * 6)
    nc = c_cnt
    for r in range(n):
        rf = row_free[r]
        base = r * 6
        while rf:
            lb = rf & -rf
            rd_idx[base + _bit_to_idx[lb]] = nc
            nc += 1
            rf ^= lb
    for c in range(n):
        cf = col_free[c]
        base = c * 6
        while cf:
            lb = cf & -cf
            cd_idx[base + _bit_to_idx[lb]] = nc
            nc += 1
            cf ^= lb

    col_rows = [0] * nc
    f_cmask = []
    f_pack = []
    cage_us = [None] * c_cnt
    fid = 0
    cm_append = f_cmask.append
    pk_append = f_pack.append
    fl_bit = 1 << 28

    for ci, (_, cg) in enumerate(unsolved_info):
        kind = cg[0]
        ci_bit = 1 << ci
        fid_base = fid
        if kind == 0:
            c0, c1 = cg[1], cg[2]
            if val[c0] or val[c1]:
                u = c1 if val[c0] else c0
                cage_us[ci] = (u,)
                ru = row_of[u] * 6
                cu = col_of[u] * 6
                for d, _ in _dig_bits[cand[u]]:
                    a1 = rd_idx[ru + d - 1]
                    a2 = cd_idx[cu + d - 1]
                    bit = 1 << fid
                    col_rows[a1] |= bit
                    col_rows[a2] |= bit
                    cm_append(ci_bit | (1 << a1) | (1 << a2))
                    pk_append(d)
                    fid += 1
            else:
                cage_us[ci] = (c0, c1)
                r0b, c0b = row_of[c0] * 6, col_of[c0] * 6
                r1b, c1b = row_of[c1] * 6, col_of[c1] * 6
                m0, m1, tbl = cand[c0], cand[c1], cg[3]
                for d0, b0 in _dig_bits[m0]:
                    a1 = rd_idx[r0b + d0 - 1]
                    a2 = cd_idx[c0b + d0 - 1]
                    cm0 = ci_bit | (1 << a1) | (1 << a2)
                    for d1, _ in _dig_bits[m1 & tbl[b0]]:
                        a3 = rd_idx[r1b + d1 - 1]
                        a4 = cd_idx[c1b + d1 - 1]
                        bit = 1 << fid
                        col_rows[a1] |= bit
                        col_rows[a2] |= bit
                        col_rows[a3] |= bit
                        col_rows[a4] |= bit
                        cm_append(cm0 | (1 << a3) | (1 << a4))
                        pk_append(d0 | (d1 << 3))
                        fid += 1
            col_rows[ci] = ((1 << (fid - fid_base)) - 1) << fid_base
            continue

        cells = cg[1]
        us = [c for c in cells if val[c] == 0]
        if kind == 1:
            rem_sum = cg[2] - sum(val[c] for c in cells)
        else:
            e2, e3, e5 = cg[2]
            for c in cells:
                vc = val[c]
                if vc:
                    e2 -= _d_v2[vc]
                    e3 -= _d_v3[vc]
                    e5 -= _d_v5[vc]

        k = len(us)
        if k > 2:
            us.sort(key=lambda c: _popcnt[cand[c]])
        cage_us[ci] = tuple(us)
        rs = [row_of[c] for c in us]
        cs = [col_of[c] for c in us]
        ms = [cand[c] for c in us]
        cell_cm, cell_rd, cell_cd = [], [], []
        for j in range(k):
            rb, cb = rs[j] * 6, cs[j] * 6
            rt, rdt, cdt = [0] * 7, [0] * 7, [0] * 7
            for d, _ in _dig_bits[ms[j]]:
                a1 = rd_idx[rb + d - 1]
                a2 = cd_idx[cb + d - 1]
                rdt[d], cdt[d], rt[d] = a1, a2, (1 << a1) | (1 << a2)
            cell_cm.append(rt)
            cell_rd.append(rdt)
            cell_cd.append(cdt)

        last = k - 1
        ru = [0] * n
        cu = [0] * n
        loc_last = [0] * 6
        lbit = 1
        cbase = fid
        rd_last, cd_last, cm_last = cell_rd[last], cell_cd[last], cell_cm[last]
        m_last, r_last, c_last, sh_last = ms[last], rs[last], cs[last], 3 * last

        def _flush():
            nonlocal lbit, cbase
            for dj in range(1, n + 1):
                lm = loc_last[dj - 1]
                if lm:
                    sm = lm << cbase
                    col_rows[rd_last[dj]] |= sm
                    col_rows[cd_last[dj]] |= sm
                    loc_last[dj - 1] = 0
            lbit = 1
            cbase = fid

        def _emit_last(d, cm_acc, pk_acc):
            nonlocal fid, lbit
            loc_last[d - 1] |= lbit
            cm_append(cm_acc | cm_last[d])
            pk_append(pk_acc | (d << sh_last))
            lbit <<= 1
            fid += 1
            if lbit == fl_bit:
                _flush()

        if kind == 1:
            smin = [0] * (k + 1)
            smax = [0] * (k + 1)
            for i in range(last, -1, -1):
                smin[i] = smin[i + 1] + _lsb_dig[ms[i]]
                smax[i] = smax[i + 1] + _msb_dig[ms[i]]

            def _gen_add(i, need, cm_acc, pk_acc):
                if i == last:
                    if 1 <= need <= n:
                        b = 1 << (need - 1)
                        if (m_last & b) and not ((ru[r_last] | cu[c_last]) & b):
                            _emit_last(need, cm_acc, pk_acc)
                    return
                r, c = rs[i], cs[i]
                lo, hi = smin[i + 1], smax[i + 1]
                cmt, rdt, cdt, sh = cell_cm[i], cell_rd[i], cell_cd[i], 3 * i
                for d, b in _dig_bits[ms[i] & ~(ru[r] | cu[c])]:
                    n2 = need - d
                    if lo <= n2 <= hi:
                        sf = fid
                        ru[r] |= b
                        cu[c] |= b
                        _gen_add(i + 1, n2, cm_acc | cmt[d], pk_acc | (d << sh))
                        ru[r] ^= b
                        cu[c] ^= b
                        if fid > sf:
                            blk = ((1 << (fid - sf)) - 1) << sf
                            col_rows[rdt[d]] |= blk
                            col_rows[cdt[d]] |= blk

            _gen_add(0, rem_sum, ci_bit, 0)
        else:
            def _gen_mul(i, r2, r3, r5, cm_acc, pk_acc):
                if i == last:
                    if 0 <= r2 <= 2 and 0 <= r3 <= 1 and 0 <= r5 <= 1:
                        b = _exp1_bit[(r2 << 2) | (r3 << 1) | r5]
                        if (m_last & b) and not ((ru[r_last] | cu[c_last]) & b):
                            _emit_last(_bit_to_dig[b], cm_acc, pk_acc)
                    return
                r, c, ra = rs[i], cs[i], last - i
                cmt, rdt, cdt, sh = cell_cm[i], cell_rd[i], cell_cd[i], 3 * i
                for d, b in _dig_bits[ms[i] & ~(ru[r] | cu[c])]:
                    n2, n3, n5 = r2 - _d_v2[d], r3 - _d_v3[d], r5 - _d_v5[d]
                    if n2 < 0 or n3 < 0 or n5 < 0 or n5 + n3 > ra or n2 + n3 + 2 * n5 > 2 * ra:
                        continue
                    sf = fid
                    ru[r] |= b
                    cu[c] |= b
                    _gen_mul(i + 1, n2, n3, n5, cm_acc | cmt[d], pk_acc | (d << sh))
                    ru[r] ^= b
                    cu[c] ^= b
                    if fid > sf:
                        blk = ((1 << (fid - sf)) - 1) << sf
                        col_rows[rdt[d]] |= blk
                        col_rows[cdt[d]] |= blk

            _gen_mul(0, e2, e3, e5, ci_bit, 0)

        if lbit > 1:
            _flush()
        col_rows[ci] = ((1 << (fid - fid_base)) - 1) << fid_base

    f_clash = [-1] * fid
    chosen = []

    def _clash(f):
        cl = f_clash[f]
        if cl < 0:
            m = f_cmask[f]
            cl = 0
            while m:
                lb = m & -m
                cl |= col_rows[_pow2[lb]]
                m ^= lb
            f_clash[f] = cl
        return cl

    def dlx(avail, need):
        while need:
            best_cnt = 1000000
            best_m = 0
            m_need = need
            forced = -1
            while m_need:
                lb = m_need & -m_need
                co = _pow2[lb]
                m_need ^= lb
                r = avail & col_rows[co]
                if not r:
                    return False
                if (r & (r - 1)) == 0:
                    forced = r.bit_length() - 1
                    break
                cnt = r.bit_count()
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_m = r
            if forced >= 0:
                chosen.append(forced)
                need ^= f_cmask[forced]
                avail &= ~_clash(forced)
                continue
            saved_len = len(chosen)
            bm = best_m
            while bm:
                lb = bm & -bm
                f = lb.bit_length() - 1
                bm ^= lb
                chosen.append(f)
                if dlx(avail & ~_clash(f), need ^ f_cmask[f]):
                    return True
                del chosen[saved_len:]
            return False
        return True

    dlx((1 << fid) - 1, (1 << nc) - 1)
    for f in chosen:
        ci = _pow2[f_cmask[f] & -f_cmask[f]]
        pk = f_pack[f]
        for cell in cage_us[ci]:
            val[cell] = pk & 7
            pk >>= 3
    return val


def _solve_parsed(
    n, nn, full, row_of, col_of, row_bit, col_bit, cell_bit, row_cells, col_cells, peers,
    cand, cages, cell_cbit, cell_csize, q_mask, init_dirty_cages,
    _popcnt=_POPCNT, _bit_to_dig=_BIT_TO_DIG, _bit_to_idx=_BIT_TO_IDX,
    _pow2=_POW2, _lsb_dig=_LSB_DIG, _msb_dig=_MSB_DIG, _range_mask=_RANGE_MASK,
    _d_v2=_D_V2, _d_v3=_D_V3, _d_v5=_D_V5, _v2_min=_V2_MIN, _v2_max=_V2_MAX, _v2_range=_V2_RANGE,
    _exp1_bit=_EXP1_BIT, _bits_tuple=_BITS_TUPLE, _dig_bits=_DIG_BITS,
    _pair_cache=_PAIR_CACHE, _mul_ok_cache=_MUL_OK_CACHE,
    _build_pair_tbl=_build_pair_tbl, _build_mul_ok=_build_mul_ok,
):
    val = [0] * nn
    for c in range(nn):
        if cell_cbit[c]:
            m = cand[c]
            if (m & (m - 1)) == 0:
                q_mask |= cell_bit[c]

    row_free = [full] * n
    col_free = [full] * n
    unassigned = nn
    dirty_cages = init_dirty_cages
    dirty_rows = full
    dirty_cols = full
    n_shift = n << 13

    stack = []
    root_saved = None
    nodes_left = 30

    while True:
        contradiction = False
        while True:
            while q_mask:
                lb = q_mask & -q_mask
                idx = _pow2[lb]
                q_mask ^= lb
                m = cand[idx]
                if m == 0:
                    contradiction = True
                    break
                if val[idx]:
                    if (1 << (val[idx] - 1)) != m:
                        contradiction = True
                        break
                    continue
                if m & (m - 1):
                    continue
                r, c = row_of[idx], col_of[idx]
                if not (row_free[r] & m) or not (col_free[c] & m):
                    contradiction = True
                    break
                val[idx] = _bit_to_dig[m]
                unassigned -= 1
                row_free[r] ^= m
                col_free[c] ^= m
                dirty_cages |= cell_cbit[idx]
                inv = ~m
                for p in peers[idx]:
                    pm = cand[p]
                    if pm & m:
                        nm = pm & inv
                        if nm == 0:
                            contradiction = True
                            break
                        cand[p] = nm
                        dirty_cages |= cell_cbit[p]
                        dirty_rows |= row_bit[p]
                        dirty_cols |= col_bit[p]
                        if (nm & (nm - 1)) == 0:
                            q_mask |= cell_bit[p]
                if contradiction:
                    break
            if contradiction:
                break

            if dirty_cages:
                dc = dirty_cages
                dirty_cages = 0
                while dc:
                    lb = dc & -dc
                    cid = _pow2[lb]
                    dc ^= lb
                    cg = cages[cid]
                    kind = cg[0]
                    pair_tbl = None
                    if kind == 0:
                        c0, c1, pair_tbl = cg[1], cg[2], cg[3]
                    elif kind == 1:
                        cells, tgt = cg[1], cg[2]
                        rem_sum = tgt
                        rem_cnt = 0
                        u0 = u1 = u2 = -1
                        lo = hi = 0
                        for c in cells:
                            vc = val[c]
                            if vc:
                                rem_sum -= vc
                            else:
                                rem_cnt += 1
                                if rem_cnt == 1: u0 = c
                                elif rem_cnt == 2: u1 = c
                                elif rem_cnt == 3: u2 = c
                                mc = cand[c]
                                lo += _lsb_dig[mc]
                                hi += _msb_dig[mc]
                        if rem_cnt == 0:
                            if rem_sum != 0:
                                contradiction = True
                                break
                        elif rem_cnt == 1:
                            if rem_sum < 1 or rem_sum > n:
                                contradiction = True
                                break
                            b = 1 << (rem_sum - 1)
                            m0 = cand[u0]
                            if not (m0 & b):
                                contradiction = True
                                break
                            if m0 != b:
                                cand[u0] = b
                                dirty_rows |= row_bit[u0]
                                dirty_cols |= col_bit[u0]
                                q_mask |= cell_bit[u0]
                        elif rem_cnt == 2:
                            if rem_sum < 2 or rem_sum > 12:
                                contradiction = True
                                break
                            sd = 1 if (row_of[u0] == row_of[u1] or col_of[u0] == col_of[u1]) else 0
                            pk = 256 | (rem_sum << 1) | sd
                            pair_tbl = _pair_cache.get(pk)
                            if pair_tbl is None:
                                pair_tbl = _build_pair_tbl(pk, 2, rem_sum, sd)
                            if not pair_tbl:
                                contradiction = True
                                break
                            c0, c1 = u0, u1
                        elif rem_cnt == 3:
                            if rem_sum < lo or rem_sum > hi:
                                contradiction = True
                                break
                            m0, m1, m2 = cand[u0], cand[u1], cand[u2]
                            r0, c0_c, r1, c1_c, r2, c2_c = row_of[u0], col_of[u0], row_of[u1], col_of[u1], row_of[u2], col_of[u2]
                            p01 = r0 == r1 or c0_c == c1_c
                            p02 = r0 == r2 or c0_c == c2_c
                            p12 = r1 == r2 or c1_c == c2_c
                            o0 = o1 = o2 = 0
                            for d0, b0 in _dig_bits[m0]:
                                s0 = rem_sum - d0
                                for d1, b1 in _dig_bits[m1]:
                                    if p01 and b0 == b1:
                                        continue
                                    d2 = s0 - d1
                                    if 1 <= d2 <= n:
                                        b2 = 1 << (d2 - 1)
                                        if (m2 & b2) and not (p02 and b2 == b0) and not (p12 and b2 == b1):
                                            o0 |= b0
                                            o1 |= b1
                                            o2 |= b2
                            if o0 == 0:
                                contradiction = True
                                break
                            for ux, ox, mx in ((u0, o0, m0), (u1, o1, m1), (u2, o2, m2)):
                                if ox != mx:
                                    cand[ux] = ox
                                    dirty_rows |= row_bit[ux]
                                    dirty_cols |= col_bit[ux]
                                    if (ox & (ox - 1)) == 0:
                                        q_mask |= cell_bit[ux]
                        else:
                            if rem_sum < lo or rem_sum > hi:
                                contradiction = True
                                break
                            if rem_sum - hi + n > 1 or rem_sum - lo + 1 < n:
                                for c in cells:
                                    if val[c]:
                                        continue
                                    mc = cand[c]
                                    need_lo = rem_sum - hi + _msb_dig[mc]
                                    need_hi = rem_sum - lo + _lsb_dig[mc]
                                    if need_lo > _lsb_dig[mc] or need_hi < _msb_dig[mc]:
                                        if need_lo > 6 or need_hi < 1 or need_lo > need_hi:
                                            contradiction = True
                                            break
                                        nm = mc & _range_mask[need_lo if need_lo > 0 else 0][need_hi if need_hi < 7 else 7]
                                        if nm != mc:
                                            if nm == 0:
                                                contradiction = True
                                                break
                                            cand[c] = nm
                                            dirty_cages |= lb
                                            dirty_rows |= row_bit[c]
                                            dirty_cols |= col_bit[c]
                                            if (nm & (nm - 1)) == 0:
                                                q_mask |= cell_bit[c]
                                if contradiction:
                                    break
                    else:
                        cells = cg[1]
                        e2, e3, e5 = cg[2]
                        rem_cnt = 0
                        u0 = u1 = u2 = -1
                        for c in cells:
                            vc = val[c]
                            if vc:
                                e2 -= _d_v2[vc]
                                e3 -= _d_v3[vc]
                                e5 -= _d_v5[vc]
                            else:
                                rem_cnt += 1
                                if rem_cnt == 1: u0 = c
                                elif rem_cnt == 2: u1 = c
                                elif rem_cnt == 3: u2 = c
                        if e2 < 0 or e3 < 0 or e5 < 0:
                            contradiction = True
                            break
                        if rem_cnt == 0:
                            if e2 or e3 or e5:
                                contradiction = True
                                break
                        elif rem_cnt == 1:
                            if e2 > 2 or e3 > 1 or e5 > 1:
                                contradiction = True
                                break
                            b = _exp1_bit[(e2 << 2) | (e3 << 1) | e5]
                            m0 = cand[u0]
                            if not (m0 & b):
                                contradiction = True
                                break
                            if m0 != b:
                                cand[u0] = b
                                dirty_rows |= row_bit[u0]
                                dirty_cols |= col_bit[u0]
                                q_mask |= cell_bit[u0]
                        elif rem_cnt == 2:
                            if e2 > 4 or e3 > 2 or e5 > 2:
                                contradiction = True
                                break
                            sd = 1 if (row_of[u0] == row_of[u1] or col_of[u0] == col_of[u1]) else 0
                            ev = (e2 << 4) | (e3 << 2) | e5
                            pk = 512 | (ev << 1) | sd
                            pair_tbl = _pair_cache.get(pk)
                            if pair_tbl is None:
                                pair_tbl = _build_pair_tbl(pk, 3, ev, sd)
                            if not pair_tbl:
                                contradiction = True
                                break
                            c0, c1 = u0, u1
                        elif rem_cnt == 3:
                            mk = n_shift | 3072 | (e2 << 6) | (e3 << 3) | e5
                            ok_m = _mul_ok_cache.get(mk)
                            if ok_m is None:
                                ok_m = _build_mul_ok(mk, n, 3, e2, e3, e5)
                            if ok_m == 0:
                                contradiction = True
                                break
                            m0, m1, m2 = cand[u0], cand[u1], cand[u2]
                            fm0, fm1, fm2 = m0 & ok_m, m1 & ok_m, m2 & ok_m
                            if not (fm0 and fm1 and fm2):
                                contradiction = True
                                break
                            r0, c0_c, r1, c1_c, r2, c2_c = row_of[u0], col_of[u0], row_of[u1], col_of[u1], row_of[u2], col_of[u2]
                            p01 = r0 == r1 or c0_c == c1_c
                            p02 = r0 == r2 or c0_c == c2_c
                            p12 = r1 == r2 or c1_c == c2_c
                            o0 = o1 = o2 = 0
                            for d0, b0 in _dig_bits[fm0]:
                                a2, a3, a5 = e2 - _d_v2[d0], e3 - _d_v3[d0], e5 - _d_v5[d0]
                                for d1, b1 in _dig_bits[fm1]:
                                    if p01 and b0 == b1:
                                        continue
                                    r2e, r3e, r5e = a2 - _d_v2[d1], a3 - _d_v3[d1], a5 - _d_v5[d1]
                                    if 0 <= r2e <= 2 and 0 <= r3e <= 1 and 0 <= r5e <= 1:
                                        b2 = _exp1_bit[(r2e << 2) | (r3e << 1) | r5e]
                                        if (fm2 & b2) and not (p02 and b2 == b0) and not (p12 and b2 == b1):
                                            o0 |= b0
                                            o1 |= b1
                                            o2 |= b2
                            if o0 == 0:
                                contradiction = True
                                break
                            for ux, ox, mx in ((u0, o0, m0), (u1, o1, m1), (u2, o2, m2)):
                                if ox != mx:
                                    cand[ux] = ox
                                    dirty_rows |= row_bit[ux]
                                    dirty_cols |= col_bit[ux]
                                    if (ox & (ox - 1)) == 0:
                                        q_mask |= cell_bit[ux]
                        else:
                            mk = n_shift | (rem_cnt << 10) | (e2 << 6) | (e3 << 3) | e5
                            ok_m = _mul_ok_cache.get(mk)
                            if ok_m is None:
                                ok_m = _build_mul_ok(mk, n, rem_cnt, e2, e3, e5)
                            if ok_m == 0:
                                contradiction = True
                                break
                            cnt5_has = cnt3_has = cnt3_must = lo2 = hi2 = 0
                            for c in cells:
                                if val[c]:
                                    continue
                                mc = cand[c] & ok_m
                                if mc == 0:
                                    contradiction = True
                                    break
                                if mc != cand[c]:
                                    cand[c] = mc
                                    dirty_cages |= lb
                                    dirty_rows |= row_bit[c]
                                    dirty_cols |= col_bit[c]
                                    if (mc & (mc - 1)) == 0:
                                        q_mask |= cell_bit[c]
                                if mc & 16:
                                    cnt5_has += 1
                                if mc & 36:
                                    cnt3_has += 1
                                    if (mc & 27) == 0:
                                        cnt3_must += 1
                                lo2 += _v2_min[mc]
                                hi2 += _v2_max[mc]
                            if contradiction:
                                break
                            if cnt5_has < e5 or cnt3_has < e3 or cnt3_must > e3 or e2 < lo2 or e2 > hi2:
                                contradiction = True
                                break
                            force5 = cnt5_has == e5 and e5 > 0
                            force3 = cnt3_has == e3 and e3 > 0
                            ban3 = cnt3_must == e3
                            if force5 or force3 or ban3 or (e2 - hi2 + 2 > 0) or (e2 - lo2 < 2):
                                for c in cells:
                                    if val[c]:
                                        continue
                                    mc = cand[c]
                                    nm = mc
                                    if force5 and (nm & 16):
                                        nm = 16
                                    if ban3:
                                        if nm & 27:
                                            nm &= 27
                                    elif force3 and (nm & 36):
                                        nm &= 36
                                    need_lo2 = e2 - hi2 + _v2_max[mc]
                                    need_hi2 = e2 - lo2 + _v2_min[mc]
                                    if need_lo2 > _v2_min[mc] or need_hi2 < _v2_max[mc]:
                                        if need_lo2 > 2 or need_hi2 < 0 or need_lo2 > need_hi2:
                                            contradiction = True
                                            break
                                        nm &= _v2_range[need_lo2 if need_lo2 > 0 else 0][need_hi2 if need_hi2 < 3 else 3]
                                    if nm != mc:
                                        if nm == 0:
                                            contradiction = True
                                            break
                                        cand[c] = nm
                                        dirty_cages |= lb
                                        dirty_rows |= row_bit[c]
                                        dirty_cols |= col_bit[c]
                                        if (nm & (nm - 1)) == 0:
                                            q_mask |= cell_bit[c]
                                if contradiction:
                                    break

                    if pair_tbl is not None:
                        m0, m1 = cand[c0], cand[c1]
                        nm0 = m0 & pair_tbl[m1]
                        if nm0 != m0:
                            if nm0 == 0:
                                contradiction = True
                                break
                            cand[c0] = nm0
                            dirty_rows |= row_bit[c0]
                            dirty_cols |= col_bit[c0]
                            if (nm0 & (nm0 - 1)) == 0:
                                q_mask |= cell_bit[c0]
                            m0 = nm0
                        nm1 = m1 & pair_tbl[m0]
                        if nm1 != m1:
                            if nm1 == 0:
                                contradiction = True
                                break
                            cand[c1] = nm1
                            dirty_rows |= row_bit[c1]
                            dirty_cols |= col_bit[c1]
                            if (nm1 & (nm1 - 1)) == 0:
                                q_mask |= cell_bit[c1]
                if contradiction:
                    break
                if q_mask:
                    continue

            if unassigned == 0:
                return val

            # Bit-parallel hidden singles in dirty rows & cols
            if dirty_rows or dirty_cols:
                if dirty_rows:
                    dl, dirty_rows, lines_t, free_t = dirty_rows, 0, row_cells, row_free
                else:
                    dl, dirty_cols, lines_t, free_t = dirty_cols, 0, col_cells, col_free
                while dl:
                    lb = dl & -dl
                    li = _bit_to_idx[lb]
                    dl ^= lb
                    lf = free_t[li]
                    if not lf:
                        continue
                    o = t = 0
                    lc = lines_t[li]
                    for j in lc:
                        mc = cand[j]
                        t |= o & mc
                        o |= mc
                    if o != full:
                        contradiction = True
                        break
                    h = (o ^ t) & lf
                    if h:
                        for j in lc:
                            hit = cand[j] & h
                            if hit:
                                if hit & (hit - 1):
                                    contradiction = True
                                    break
                                cand[j] = hit
                                q_mask |= cell_bit[j]
                        if contradiction:
                            break
                if contradiction:
                    break
                if q_mask or dirty_cols:
                    continue

            if not dirty_cages:
                break

        if contradiction:
            if not stack:
                break
            cand, val, row_free, col_free, unassigned, br_actions = stack.pop()
            cell_b, bit_b = br_actions.pop()
            if br_actions:
                stack.append((cand.copy(), val.copy(), row_free.copy(), col_free.copy(), unassigned, br_actions))
            cand[cell_b] = bit_b
            q_mask = cell_bit[cell_b]
            dirty_cages = 0
            dirty_rows = row_bit[cell_b]
            dirty_cols = col_bit[cell_b]
            continue

        if root_saved is None:
            root_saved = (cand.copy(), val.copy(), row_free.copy(), col_free.copy())

        if nodes_left <= 0:
            rcand, rval, rrf, rcf = root_saved
            return _solve_dlx(n, row_of, col_of, cages, rcand, rval, rrf, rcf)
        nodes_left -= 1

        best_c = -1
        best_p = 7
        best_cs = 99
        for i in range(nn):
            if val[i] == 0:
                p = _popcnt[cand[i]]
                if p < best_p or (p == best_p and cell_csize[i] < best_cs):
                    best_p, best_c, best_cs = p, i, cell_csize[i]
                    if p == 2 and best_cs == 2:
                        break

        br_actions = None
        if best_p > 2:
            for lines_t, free_t in ((row_cells, row_free), (col_cells, col_free)):
                for li in range(n):
                    lf = free_t[li]
                    if not lf:
                        continue
                    lc = lines_t[li]
                    while lf:
                        lb = lf & -lf
                        lf ^= lb
                        c_a = c_b = -1
                        cnt = 0
                        for cell in lc:
                            if cand[cell] & lb:
                                cnt += 1
                                if cnt == 1: c_a = cell
                                elif cnt == 2: c_b = cell
                                else: break
                        if cnt == 2:
                            br_actions = [(c_b, lb), (c_a, lb)]
                            break
                    if br_actions is not None:
                        break
                if br_actions is not None:
                    break

        if br_actions is None:
            br_actions = [(best_c, b) for b in reversed(_bits_tuple[cand[best_c]])]

        cell_b, bit_b = br_actions.pop()
        if br_actions:
            stack.append((cand.copy(), val.copy(), row_free.copy(), col_free.copy(), unassigned, br_actions))
        cand[cell_b] = bit_b
        q_mask = cell_bit[cell_b]
        dirty_cages = 0
        dirty_rows = row_bit[cell_b]
        dirty_cols = col_bit[cell_b]

    rcand, rval, rrf, rcf = root_saved
    return _solve_dlx(n, row_of, col_of, cages, rcand, rval, rrf, rcf)


def main():
    gc.disable()
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")

    in_name = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_name = name
            break

    with open(os.path.join(in_dir, in_name), "rb") as f:
        lines = f.read().splitlines()

    t_cnt = int(lines[0])
    idx = 1
    out_chunks = []
    out_append = out_chunks.append
    fmt_map = _FMT
    geom_cache, build_geom = _GEOM_CACHE, _build_geom
    fact_cache, build_fact = _FACT_CACHE, _build_fact
    mul_ok_cache, build_mul_ok = _MUL_OK_CACHE, _build_mul_ok
    pair_cache, build_pair_tbl = _PAIR_CACHE, _build_pair_tbl
    solve_parsed = _solve_parsed

    bit_to_dig = _BIT_TO_DIG
    for _ in range(t_cnt):
        n = lines[idx][0] - 48
        idx += 1
        g = geom_cache.get(n)
        if g is None:
            g = build_geom(n)
        nn, full, row_of, col_of, row_bit, col_bit, cell_bit, row_cells, col_cells, peers = g
        n_shift = n << 13
        cand = [full] * nn
        cages = []
        cages_append = cages.append
        cell_cbit = [0] * nn
        cell_csize = [1] * nn
        q_mask = 0
        init_dirty_cages = 0
        cov = 0

        while cov < nn:
            parts = lines[idx].split()
            idx += 1
            lp = len(parts)
            if lp == 3:
                tgt = parts[0][0] - 48
                cell = (parts[1][0] - 48) * n + (parts[2][0] - 48)
                cand[cell] = 1 << (tgt - 1)
                q_mask |= cell_bit[cell]
                cov += 1
                continue
            tgt = int(parts[0])
            op_b = parts[1][0]
            cid = len(cages)
            cbit = 1 << cid
            if lp == 6:
                c0 = (parts[2][0] - 48) * n + (parts[3][0] - 48)
                c1 = (parts[4][0] - 48) * n + (parts[5][0] - 48)
                cell_cbit[c0] = cell_cbit[c1] = cbit
                cell_csize[c0] = cell_csize[c1] = 2
                cov += 2
                if op_b == 45:  # '-'
                    pk = 128 | tgt
                    tbl = pair_cache.get(pk)
                    if tbl is None:
                        tbl = build_pair_tbl(pk, 0, tgt, 1)
                elif op_b == 47:  # '/'
                    pk = (tgt << 1) | 1
                    tbl = pair_cache.get(pk)
                    if tbl is None:
                        tbl = build_pair_tbl(pk, 1, tgt, 1)
                elif op_b == 43:  # '+'
                    sd = 1 if (row_of[c0] == row_of[c1] or col_of[c0] == col_of[c1]) else 0
                    pk = 256 | (tgt << 1) | sd
                    tbl = pair_cache.get(pk)
                    if tbl is None:
                        tbl = build_pair_tbl(pk, 2, tgt, sd)
                else:  # '*'
                    fc = fact_cache.get(tgt)
                    if fc is None:
                        fc = build_fact(tgt)
                    e2, e3, e5 = fc
                    sd = 1 if (row_of[c0] == row_of[c1] or col_of[c0] == col_of[c1]) else 0
                    ev = (e2 << 4) | (e3 << 2) | e5
                    pk = 512 | (ev << 1) | sd
                    tbl = pair_cache.get(pk)
                    if tbl is None:
                        tbl = build_pair_tbl(pk, 3, ev, sd)
                cages_append((0, c0, c1, tbl))
                mi = tbl[full] & full
                cand[c0] &= mi
                cand[c1] &= mi
            else:
                k = (lp - 2) >> 1
                if k == 3:
                    c0 = (parts[2][0] - 48) * n + (parts[3][0] - 48)
                    c1 = (parts[4][0] - 48) * n + (parts[5][0] - 48)
                    c2 = (parts[6][0] - 48) * n + (parts[7][0] - 48)
                    cells = (c0, c1, c2)
                    cell_cbit[c0] = cell_cbit[c1] = cell_cbit[c2] = cbit
                    cell_csize[c0] = cell_csize[c1] = cell_csize[c2] = 3
                else:
                    cells = tuple((parts[j][0] - 48) * n + (parts[j + 1][0] - 48) for j in range(2, lp, 2))
                    for c in cells:
                        cell_cbit[c] = cbit
                        cell_csize[c] = k
                cov += k
                init_dirty_cages |= cbit
                if op_b == 43:  # '+'
                    cages_append((1, cells, tgt))
                else:  # '*'
                    fc = fact_cache.get(tgt)
                    if fc is None:
                        fc = build_fact(tgt)
                    e2, e3, e5 = fc
                    mk = n_shift | (k << 10) | (e2 << 6) | (e3 << 3) | e5
                    mi = mul_ok_cache.get(mk)
                    if mi is None:
                        mi = build_mul_ok(mk, n, k, e2, e3, e5)
                    for c in cells:
                        cand[c] &= mi
                    cages_append((2, cells, fc))

        if not cages:
            out_append(fmt_map[n] % tuple(bit_to_dig[m] for m in cand))
            continue

        sol = solve_parsed(
            n, nn, full, row_of, col_of, row_bit, col_bit, cell_bit, row_cells, col_cells, peers,
            cand, cages, cell_cbit, cell_csize, q_mask, init_dirty_cages,
        )
        out_append(fmt_map[n] % tuple(sol))

    out_name = in_name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as f:
        f.write("".join(out_chunks).encode("ascii"))


if __name__ == "__main__":
    main()
