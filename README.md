# Vibration Trend Classification and Onset Estimation

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/albertbuilds123-hub/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/albertbuilds123-hub/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

An entry for the [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty on [make.fun](https://make.fun/r/t6bk768d) — $20, one paid place.

`main.py` (Python 3.13 standard library only) reads an irregularly sampled
vibration series — a JSON line with `timestamps` (elapsed days) and `values`
(positive amplitudes) — and writes one JSON line with `label` and
`onset_time`:

- `sustained_rise` — the baseline keeps rising through the end;
- `step_stable` — the baseline moves to a persistent higher plateau;
- `spike_recovery` — a genuine multi-reading elevation that recovers
  toward the earlier baseline;
- `no_change` — the baseline stays essentially unchanged;
- `insufficient_data` — fewer than 15 active readings, an active span
  under 14 days, or a tail-only departure with 2–5 elevated readings
  (rule C).

Method, all in log space so a change is a relative move: drop the low
floor readings logged while the sensor is inactive, drop isolated glitches
against a local median, find the change-point by the split that maximises
the mean difference, walk back to where the rise first departs, then label
by the early / late / peak medians. A lasting rise is a step when it
flattens at the end and sustained when it keeps rising; a peak that
recovers is a spike.

It passes all 8 public examples in the kit (checked with the kit's
reference checker) and runs a 30,000-reading case in ~0.2 s, well under the
1.2 s cap per case.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Each `*.in` file in the input directory produces a matching `*.out` file
with `{"label": ..., "onset_time": ...}`.
