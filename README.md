# Vibration Trend Classification

[![make.fun · Vibration Trend Classification](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yamamoto78/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yamamoto78/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`
($20, winner-take-all, free entry).

## What it does

`main.py` (Python 3.13, standard library only, fully offline and
deterministic) reads one JSON line per `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) with keys `timestamps` (strictly increasing elapsed
days) and `values` (positive amplitudes), and writes one JSON line per
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) with
keys `label` and `onset_time`:

- `sustained_rise` — baseline keeps rising through the end
- `step_stable` — moves to a persistent higher plateau
- `spike_recovery` — a genuine multi-reading, multi-day elevation that
  then recovers fully or mostly toward the earlier baseline
- `no_change` — baseline essentially unchanged
- `insufficient_data` — rules A/B/C (see below)

## Method

All work is done in log10 amplitude, with robust medians throughout:

1. **Floor split.** Inactive (floor) readings are separated from active
   readings at the largest gap in the sorted log-values (≥ 0.35 dex),
   or, when no such gap exists, at a tight low cluster found by 1-D
   2-means. A split whose low group lies entirely before a long,
   well-populated high group is rejected: that is a step, not a floor.
2. **Rules A/B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data` regardless of shape. Glitches
   count as active readings here.
3. **Glitch removal.** Isolated single-reading spikes (≥ 0.5 dex above
   both neighbours) are dropped for shape work only.
4. **Elevation episodes.** The smoothed baseline (rolling median,
   window 7) is compared with an early baseline — the median of the
   smoothed baseline over the first fifth of the active span. An
   episode is a maximal run where the smoothed baseline exceeds it by
   more than an adaptive threshold (0.07 dex, or 2.5× the early
   baseline's own median absolute deviation, capped at 0.12 dex), so
   recurring operating levels and cycles cannot masquerade as a
   departure. If no confirmed episode is found, the search is retried
   once with the baseline at the 10th percentile of the early smoothed
   baseline: a restart transient can inflate the median and hide a
   small step.
5. **Confirmation.** An episode is a change only if it is confirmed:
   ≥ 6 readings spanning ≥ 10 days before it and ≥ 7 readings spanning
   ≥ 14 days after it. Brief transients fail confirmation or
   significance and are ignored. Among confirmed episodes the largest
   peak wins. An episode counts as returning to baseline only when at
   least 5 readings follow it and their median is near the baseline,
   so a step whose last readings merely dip is not mistaken for a
   return.
6. **Shape.** An episode whose end level (25th percentile of the last
   10 readings) has recovered most of its elevation is a
   `spike_recovery`; one whose level keeps rising is a
   `sustained_rise` (end level ≥ 0.10 dex above the early post level,
   or a positive trend of ≥ 0.05 dex over the later two thirds of the
   post-onset period, after the transition ramp has settled); a flat
   persistently higher plateau is `step_stable`.
7. **Tail / rule C.** A clear upward departure only at the very end
   with 2–5 elevated readings, or any other unconfirmed departure, is
   `insufficient_data`. Otherwise the baseline is unchanged:
   `no_change`.

**Onset** is the midpoint between the last pre-change and first
post-change active reading, which sits inside the bracket the checker
allows (within 4 days of the interval between the adjacent raw readings
bracketing the reference onset).

## Validation

Score on the 8 public examples shipped in the kit, using the kit's own
official checker (`examples/reference/checker/main.ts`):

| example | expected | got | onset (got / want) | result |
|---|---|---|---|---|
| dev-1 | sustained_rise | sustained_rise | 41.27 / 42.09 | PASS |
| dev-2 | no_change | no_change | — | PASS |
| dev-3 | insufficient_data | insufficient_data | — | PASS |
| dev-4 | step_stable | step_stable | 74.088 / 74.088 | PASS |
| dev-5 | no_change | no_change | — | PASS |
| dev-6 | step_stable | step_stable | 50.39 / 50.99 | PASS |
| dev-7 | spike_recovery | spike_recovery | 38.71 / 38.99 | PASS |
| dev-8 | no_change | no_change | — | PASS |

**8/8 pass.**

Timing (single CPU, `taskset -c 0`, the grader's constraint): each
public example ~0.04 s (limit 1.2 s); a worst-case 30,000-reading input
takes 0.16 s. Two runs from different working directories produce
byte-identical outputs.

## Judgement calls

Where the rules leave a judgement call, the choices made here are:

- **Active/floor split.** Largest log-gap ≥ 0.35 dex, else a tight
  low cluster (1-D 2-means, centres ≥ 0.3 dex apart, low-cluster
  stdev < 0.15 dex). A low group entirely before a long high group is
  a step, not a floor.
- **Cycle vs. departure.** The episode threshold adapts to the early
  baseline's own spread (2.5× MAD, floor 0.07 dex, cap 0.12 dex);
  recurring operating levels in the examples sit ~0.05 dex from the
  baseline centre, while the smallest real step is ~0.10 dex.
- **Onset.** Midpoint between the last pre-change and first
  post-change active reading.
- **Unconfirmed departures** (failing the ≥6 pre / ≥7 post / ≥10-day /
  ≥14-day confirmation) are reported as `insufficient_data` rather
  than guessed as a change.
- **Rise vs. step.** A step's finite ramp is excluded from the trend
  fit (only the later two thirds of the post-onset period are fitted),
  so a ramp cannot masquerade as a sustained rise; a rise needs
  ≥ 0.10 dex end-minus-early-post or ≥ 0.05 dex of later trend.
- **Spike recovery.** The end level is the 25th percentile of the last
  10 readings (robust to a few high readings at the very end), and a
  spike needs ≥ 50% recovery of its elevation.

## Files

- `main.py` — the entrypoint (only file the grader runs)
- `README.md` — this file
- `LICENSE` — MIT

## Licence

MIT — see `LICENSE`.
