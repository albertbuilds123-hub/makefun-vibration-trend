#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads irregularly sampled vibration series (JSON lines with `timestamps`
and `values`) from MAKEFUN_INPUT_DIR and writes one JSON line per case
(`label`, `onset_time`) to the matching file in MAKEFUN_OUTPUT_DIR.
Python 3.13 standard library only.

Method (all in log space, so a change is a relative move):
  1. drop the low floor readings logged while the sensor is inactive;
  2. drop isolated glitches against a local median;
  3. find the change-point by the split that maximises the mean
     difference, then walk back to where the rise first departs;
  4. label by the early/late/peak medians: a lasting rise is a step
     when it flattens at the end and sustained when it keeps rising,
     a peak that recovers is a spike, and a tail-only departure with
     2-5 elevated readings is insufficient data (rule C).
"""
import json
import math
import os
import statistics


def pct(vals, q):
    s = sorted(vals)
    if not s:
        return 0.0
    i = (len(s) - 1) * q
    lo, hi = int(i), min(int(i) + 1, len(s) - 1)
    f = i - lo
    return s[lo] * (1 - f) + s[hi] * f


def classify(t, v):
    """Return (label, onset_time). t: days, v: positive amplitudes."""
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    # active readings: drop anything far below the 60th percentile
    # (the low floor logged during inactive periods)
    ref = pct(v, 0.60)
    act = [i for i in range(n) if v[i] > 0.3 * ref]
    if len(act) < 15:
        return "insufficient_data", None
    t0, t1 = t[act[0]], t[act[-1]]
    if t1 - t0 < 14:
        return "insufficient_data", None
    # glitch removal on active readings (timestamps stay for rules A/B)
    la = [math.log(v[i]) for i in act]
    ta = [t[i] for i in act]
    keep = []
    for j in range(len(la)):
        lo = max(0, j - 3)
        hi = min(len(la), j + 4)
        neigh = [la[k] for k in range(lo, hi) if k != j]
        med = statistics.median(neigh) if neigh else la[j]
        if abs(la[j] - med) > math.log(3.0):
            continue
        keep.append(j)
    if len(keep) < 15:
        return "insufficient_data", None
    lt = [ta[j] for j in keep]
    lv = [la[j] for j in keep]
    m = len(lv)
    # baselines: first and last thirds (by count)
    third = max(1, m // 3)
    early = statistics.median(lv[:third])
    late = statistics.median(lv[-third:])
    # smoothed log series (window 5) and peak (window 3, so a short
    # spike is not washed out)
    smooth = []
    smooth3 = []
    for j in range(m):
        lo = max(0, j - 2)
        hi = min(m, j + 3)
        smooth.append(statistics.median(lv[lo:hi]))
        lo3 = max(0, j - 1)
        hi3 = min(m, j + 2)
        smooth3.append(statistics.median(lv[lo3:hi3]))
    peak = max(smooth3)
    # change point: split maximising the mean difference
    best_k, best_d = None, -1.0
    pref = [0.0]
    for x in lv:
        pref.append(pref[-1] + x)
    for k in range(6, m - 6):
        d = abs(pref[k] / k - (pref[m] - pref[k]) / (m - k))
        if d > best_d:
            best_d, best_k = d, k
    if best_k is None:
        return "no_change", None
    # onset: change-point, refined by walking back when the rise began
    # before the change-point (readings just before it are already well
    # above the early baseline)
    q = max(1, m // 4)
    early_q = statistics.median(lv[:q])
    mad = statistics.median([abs(x - early_q) for x in lv[:q]]) if lv[:q] else 0.0
    thresh = early_q + max(math.log(1.08), 2.0 * mad)
    onset = None
    onset_idx = best_k
    pre = lv[max(0, best_k - 10):best_k]
    pre_med = statistics.median(pre) if pre else early_q
    if pre_med > early_q + math.log(1.25):
        for j in range(best_k):
            if smooth[j] > thresh:
                nxt = smooth[j:j + 3]
                if len(nxt) >= 2 and all(x > thresh for x in nxt):
                    seg = smooth[j:best_k + 1]
                    if seg and statistics.median(seg) > thresh:
                        onset = lt[j]
                        onset_idx = j
                        break
    if onset is None:
        onset = lt[best_k]
    # shape
    late_vs_early = late - early
    SMALL = math.log(1.15)
    BIG = math.log(1.35)
    if late_vs_early < SMALL and peak - early < BIG:
        return "no_change", None
    # a spike: the peak is far above the late level, and the late level
    # is much closer to the early level than the peak is
    if peak - late > math.log(1.40) and late_vs_early < 0.5 * (peak - early):
        label = "spike_recovery"
        # onset: walk back from the peak to where the elevation begins
        # (the change-point is unreliable for a brief spike)
        p = max(range(m), key=lambda j: smooth3[j])
        spike_thresh = early + math.log(1.20)
        j = p
        while j > 0 and smooth3[j - 1] > spike_thresh:
            j -= 1
        onset = lt[j]
        onset_idx = j
    elif late_vs_early >= SMALL:
        # step (flat after onset) or sustained (keeps rising after onset)?
        post = lv[onset_idx:]
        if len(post) >= 4:
            h = len(post) // 2
            post_slope = statistics.median(post[h:]) - statistics.median(post[:h])
        else:
            post_slope = 0.0
        if post_slope > math.log(1.20):
            label = "sustained_rise"
        else:
            label = "step_stable"
    else:
        return "no_change", None
    # confirmation: a change needs enough follow-up after onset
    # (rule C: a tail-only departure with 2-5 elevated readings and
    # under 7 days from the first elevated reading to the last active
    # reading is insufficient_data, not a change)
    post_idx = [j for j in range(m) if lt[j] >= onset]
    if len(post_idx) < 7:
        return "insufficient_data", None
    elev = [j for j in post_idx if lv[j] > early + math.log(1.35)]
    if 2 <= len(elev) <= 5:
        if t1 - lt[elev[0]] < 7:
            return "insufficient_data", None
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
