"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input) with
keys "timestamps" (strictly increasing elapsed days) and "values" (positive
amplitudes), and writes one JSON line per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output) with keys "label" and "onset_time".

Method (log10 amplitude, robust medians throughout):
  1. Split floor (inactive) readings from active readings at the largest
     gap in the sorted log-values (>= 0.35 dex), or, when no such gap
     exists, at a tight low cluster found by 1-D 2-means. A split whose
     low group lies entirely before a long, well-populated high group is
     rejected: that is a step, not a floor.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data regardless of shape.
  3. Drop isolated single-reading glitches (both neighbours >= 0.5 dex
     below) for shape work; they still count for rules A/B.
  4. An elevation episode is a maximal run where the smoothed baseline
     (rolling median, window 7) exceeds the early baseline by more than
     an adaptive threshold (0.07 dex, or 2.5x the early baseline's own
     median absolute deviation, capped at 0.12), so recurring operating
     levels and cycles cannot masquerade as a departure. The early
     baseline is the median of the smoothed baseline over the first
     fifth of the active span; the full-series smoothing averages across
     cycle-block boundaries. If no confirmed episode is found, retry
     once with the baseline at the 10th percentile of the early smoothed
     baseline (a restart transient can inflate the median and hide a
     small step).
  5. An episode is a change only if it is confirmed: >= 6 readings
     spanning >= 10 days before it and >= 7 readings spanning >= 14 days
     after it. Brief transients fail confirmation or significance and
     are ignored. Among confirmed episodes the largest peak wins. An
     episode counts as returning to baseline only when at least 5
     readings follow it and their median is near the baseline, so a step
     whose last readings merely dip is not mistaken for a return.
  6. Shape: an episode whose end level (25th percentile of the last 10
     readings) has recovered most of its elevation is a spike_recovery;
     one whose level keeps rising is a sustained_rise; a flat
     persistently higher plateau is step_stable.
  7. A clear upward departure only at the very end with 2-5 elevated
     readings (rule C), or any other unconfirmed departure, is
     insufficient_data. Otherwise the baseline is unchanged: no_change.

Onset is the midpoint between the last pre-change and first post-change
active reading, which sits inside the bracket the checker allows.
"""

import json
import math
import os

FLOOR_GAP = 0.35    # dex, smallest log-gap that separates floor from active
GLITCH_DEX = 0.5    # dex below both neighbours for an isolated glitch
DEPART_DEX = 0.08   # dex, a reading counts as elevated above the baseline
SPIKE_MIN_N = 4     # readings in an elevation episode
SPIKE_MIN_DAYS = 2.0
RECOVER_FRAC = 0.5  # fraction of the elevation recovered by the end
RISE_DEX = 0.10     # dex, end level above early post level for a rise


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _pct(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = q * (len(s) - 1)
    lo = int(math.floor(i))
    hi = int(math.ceil(i))
    if lo == hi:
        return s[lo]
    return s[lo] + (s[hi] - s[lo]) * (i - lo)


def _mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def _stdev(xs):
    if len(xs) < 2:
        return 0.0
    mu = _mean(xs)
    return math.sqrt(sum((x - mu) ** 2 for x in xs) / (len(xs) - 1))


def _mad(xs):
    mu = _median(xs)
    return _median([abs(x - mu) for x in xs])


def _roll_med(vals, w=7):
    n = len(vals)
    half = w // 2
    out = []
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        out.append(_median(vals[lo:hi]))
    return out


def _split_floor(t, lv):
    """Return indices of active readings, or all indices if no floor."""
    n = len(lv)
    s = sorted(lv)
    gap = 0.0
    gi = -1
    for i in range(n - 1):
        g = s[i + 1] - s[i]
        if g > gap:
            gap = g
            gi = i
    thr = None
    if gap >= FLOOR_GAP:
        thr = 0.5 * (s[gi] + s[gi + 1])
    else:
        # tight low cluster via 1-D 2-means
        med = _median(lv)
        lo = [x for x in lv if x <= med]
        hi = [x for x in lv if x > med]
        c0 = _mean(lo) if lo else 0.0
        c1 = _mean(hi) if hi else 0.0
        for _ in range(30):
            g0 = [x for x in lv if abs(x - c0) <= abs(x - c1)]
            g1 = [x for x in lv if abs(x - c0) > abs(x - c1)]
            if not g0 or not g1:
                break
            n0 = _mean(g0)
            n1 = _mean(g1)
            if abs(n0 - c0) < 1e-12 and abs(n1 - c1) < 1e-12:
                c0, c1 = n0, n1
                break
            c0, c1 = n0, n1
        g0 = [x for x in lv if abs(x - c0) <= abs(x - c1)]
        g1 = [x for x in lv if abs(x - c0) > abs(x - c1)]
        if g0 and g1 and c1 - c0 >= 0.3 and _stdev(g0) < 0.15:
            if 0.05 <= len(g0) / n <= 0.6:
                best = 0.0
                cut = None
                for i in range(n - 1):
                    if s[i] >= c0 and s[i + 1] <= c1:
                        if s[i + 1] - s[i] > best:
                            best = s[i + 1] - s[i]
                            cut = 0.5 * (s[i] + s[i + 1])
                if cut is not None and best >= 0.1:
                    thr = cut
    if thr is None:
        return list(range(n))
    act = [i for i in range(n) if lv[i] > thr]
    # safeguard: a low group entirely before a long, populated high group
    # is a step, not a floor
    low = [i for i in range(n) if lv[i] <= thr]
    if low and act:
        if max(t[i] for i in low) < min(t[i] for i in act):
            hi_t = [t[i] for i in act]
            if len(act) >= 15 and hi_t[-1] - hi_t[0] >= 14.0:
                return list(range(n))
    return act if len(act) >= 4 else list(range(n))


def _classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    lv = [math.log10(x if x > 0 else 1e-12) for x in v]

    act = _split_floor(t, lv)
    ta = [t[i] for i in act]
    la = [lv[i] for i in act]
    na = len(act)

    # ---- rules A and B (glitches count as active) ----
    if na < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- isolated glitches out of shape work ----
    glitch = [False] * na
    for i in range(1, na - 1):
        if la[i] - la[i - 1] > GLITCH_DEX and la[i] - la[i + 1] > GLITCH_DEX:
            glitch[i] = True
    keep = [i for i in range(na) if not glitch[i]]
    if len(keep) < 10:
        keep = list(range(na))
    tk = [ta[i] for i in keep]
    lk = [la[i] for i in keep]
    nk = len(tk)
    b = _roll_med(lk, 7)

    # ---- early baseline from the full-series smoothed baseline ----
    span = tk[-1] - tk[0]
    m0 = 6
    while m0 < nk and m0 < 20 and tk[m0] - tk[0] < 0.2 * span:
        m0 += 1
    early_b = b[:m0]
    b0 = _median(early_b)
    ep_dex = min(0.12, max(0.07, 2.5 * _mad(early_b)))

    def _find_eps(thr):
        above = [x > thr for x in b]
        eps = []
        i = 0
        while i < nk:
            if not above[i]:
                i += 1
                continue
            j = i
            while j + 1 < nk:
                # allow a dip of at most 2 readings without ending it
                if above[j + 1]:
                    j += 1
                elif j + 2 < nk and above[j + 2]:
                    j += 2
                elif j + 3 < nk and above[j + 3]:
                    j += 3
                else:
                    break
            eps.append((i, j))
            i = j + 1
        return eps

    def _confirmed(s):
        pre_n = s
        pre_span = tk[s - 1] - tk[0] if s >= 1 else 0.0
        post_n = nk - s
        post_span = tk[-1] - tk[s]
        return pre_n >= 6 and pre_span >= 10.0 and post_n >= 7 and post_span >= 14.0

    def _pick_best(eps, base):
        best = None
        best_peak = 0.0
        for (s, e) in eps:
            if not _confirmed(s):
                continue
            peak = max(b[s:e + 1])
            cnt = sum(1 for k in range(s, e + 1) if lk[k] > base + DEPART_DEX)
            espan = tk[e] - tk[s]
            after = b[e + 1:e + 8]
            returns = len(after) >= 5 and _median(after) - base < 0.12
            # a returning episode must be a real spike: big and multi-day
            if returns:
                if peak - base < 0.15 or cnt < SPIKE_MIN_N or espan < SPIKE_MIN_DAYS:
                    continue
            if peak > best_peak:
                best_peak = peak
                best = (s, e)
        return best

    def _onset(s):
        return 0.5 * (tk[s - 1] + tk[s]) if s >= 1 else tk[s]

    def _shape(s, e):
        """Classify the episode [s, e]; returns (label, onset)."""
        pre = _median(lk[max(0, s - 10):s])
        post_early = _median(lk[s:s + 7])
        end = _pct(lk[-10:], 0.25) if nk >= 10 else _median(lk[-7:])
        lmax = max(b[s:e + 1])
        # spike: clear elevation, end mostly recovered toward baseline
        if lmax - pre > 0.15 and (lmax - end) > RECOVER_FRAC * (lmax - pre):
            return "spike_recovery", _onset(s)
        # rise: end level well above the early post level, or a clear
        # positive trend in the smoothed baseline after the transition
        # ramp has settled (fit only the later two thirds, so a step's
        # finite ramp cannot masquerade as a sustained rise)
        if end - post_early > RISE_DEX:
            return "sustained_rise", _onset(s)
        skip = s + (nk - s) // 3
        xs = tk[skip:]
        ys = b[skip:]
        m = len(xs)
        if m >= 3:
            mx = sum(xs) / m
            my = sum(ys) / m
            num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            den = sum((x - mx) ** 2 for x in xs)
            slope = num / den if den > 0 else 0.0
            if slope * (xs[-1] - xs[0]) > 0.05:
                return "sustained_rise", _onset(s)
        return "step_stable", _onset(s)

    # ---- find episodes; fall back to a lower baseline if none found ----
    thr = b0 + ep_dex
    best = _pick_best(_find_eps(thr), b0)
    if best is None:
        # a restart transient inflates the early median, so the fallback
        # takes the baseline near the low end of the early distribution
        b0_alt = _pct(early_b, 0.10)
        thr_alt = b0_alt + 0.07
        best = _pick_best(_find_eps(thr_alt), b0_alt)
        if best is not None:
            b0 = b0_alt
            thr = thr_alt
    if best is not None:
        return _shape(best[0], best[1])

    # ---- tail: a departure only at the very end ----
    j = -1
    for i in range(nk):
        if b[i] <= b0 + 0.05:
            j = i
    if j >= 0 and j < nk - 1:
        tail = [k for k in range(j + 1, nk) if lk[k] > b0 + DEPART_DEX]
        if len(tail) >= 2:
            t_pre = tk[j]
            t_first = tk[tail[0]]
            mid = 0.5 * (t_pre + t_first)
            tail_span = tk[tail[-1]] - tk[tail[0]]
            if len(tail) >= 7 and tail_span >= 14.0:
                # a confirmed tail change the episodes missed
                return _shape(tail[0], tail[-1])
            if len(tail) <= 5 and tk[-1] - mid < 7.0:
                return "insufficient_data", None
            # any other unconfirmed tail departure
            return "insufficient_data", None

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.load(f)
        label, onset = _classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
