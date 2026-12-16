# faers-signal-stability

**A safety signal that appears in one year of FAERS often disappears in another. This repository measures how often.**

Across 1,748 drug-event pairs with data in every year from 2016 to 2025,
**983 of the 1,487 pairs that ever met the standard signalling criterion (66.1%)
failed to meet it in at least one other year.** Among pairs with at least 100
reports in *every* year, 36% still flip.

![Signal instability across report years](results/signal_stability.png)

---

## Why this matters

Pharmacovigilance teams screen spontaneous-reporting databases with
disproportionality analysis. The reporting odds ratio (ROR) is computed for each
drug-event pair, and a pair is flagged when the lower bound of its 95% confidence
interval exceeds 1 with at least three supporting cases.

That flag is a decision. It feeds label changes, periodic safety reports and
regulatory correspondence. It is reported as a binary: signal, or not.

The question this repository asks is whether that binary is stable. If the same
pair, drawn from the same database, crosses the threshold in 2019 and falls back
below it in 2021, then the flag is partly a property of *which window was queried*
rather than of the drug.

## What was measured

For each of 12 drugs across ten calendar years, the 2x2 contingency table was
built from openFDA report counts:

|            | event E | not E |
|------------|---------|-------|
| **drug D** | a       | b     |
| **not D**  | c       | d     |

ROR = ad/bc, with the Woolf standard error and a 95% confidence interval. A pair
is a *signal* in a given year when the CI lower bound exceeds 1 and a >= 3.

A pair *flips* when it signals in at least one year and does not signal in at
least one other year. Only pairs with data in all ten years are counted, so
flipping is never caused by a pair simply being absent.

## Results

| | |
|---|---|
| Drugs | 12 |
| Years | 2016-2025 |
| Drug-event-year rows analysed | 34,072 |
| Pairs present in all ten years | 1,748 |
| Pairs signalling in at least one year | 1,487 |
| **Pairs that flip** | **983 (66.1%)** |
| Median fold-range of ROR across years | 2.94x |

### The obvious objection, and the answer

The first response to this result is that it is small-number noise: rare pairs
have wide confidence intervals, so of course they wander across the threshold.

So the same analysis was repeated on progressively better-populated pairs,
requiring a minimum number of reports in *every* year:

| Minimum reports per year | Pairs | Flipped | Median ROR fold-range |
|---|---|---|---|
| >= 3   | 1,398 | 63.9% | 2.77x |
| >= 10  | 1,162 | 58.6% | 2.47x |
| >= 30  | 903   | 52.7% | 2.24x |
| >= 100 | 434   | **35.9%** | 2.10x |

Restricting to pairs supported by at least 100 reports in every single year
roughly halves the flipping rate - and still leaves more than a third of pairs
changing their signal status depending on the window queried. The median ROR
still varies about two-fold across years. Small counts explain part of this
effect; they do not explain it away.

## What this is not

This is **not** a new discovery. That disproportionality measures depend on
reporting period is established in the pharmacovigilance literature - the Weber
effect, notoriety bias following media or regulatory attention, and shifts in
reporter mix (consumer versus health professional) are all documented causes.

What this repository contributes is a measurement on a current FAERS snapshot,
a quantification of how much of the instability survives a case-count filter,
and a small reusable implementation that anyone can point at their own drug list.

It is also **not** a claim about any of the twelve drugs. A flipping pair is not
evidence of a safety problem, and a stable pair is not evidence of safety.

## Limitations

These are the reasons not to over-read the numbers above.

- **FAERS is spontaneous reporting.** There is no denominator of exposed
  patients, so no incidence and no risk can be computed. ROR measures
  disproportionality *within the report database only*.
- **Reports are not verified** and do not establish causation. A report means
  someone submitted it, nothing more.
- **One report can name many drugs.** A report naming five drugs contributes to
  all five, so pairs are not independent.
- **Drug attribution** uses `patient.drug.openfda.generic_name`. Reports whose
  product text does not map to a normalised generic name are missed entirely.
- **Events are restricted** to the 500 most frequently reported MedDRA preferred
  terms in each year, because openFDA caps `count` at 500 without an API key.
  Rarer events, which are exactly where instability would be worst, are excluded.
  This makes the headline figure conservative.
- **`receivedate` is the date FDA received the report**, not the date of the
  event, so reports lag exposure by an unknown and varying interval.
- **The background is all of FAERS.** No stratification by age, sex, indication
  or reporter type was applied, so confounding by indication is not addressed.
- **Reporting conventions change.** Part of the year-to-year movement is a
  property of the database rather than of the drugs, which is precisely the
  point, but it means the direction of any individual pair's drift should not be
  interpreted.
- Alternative measures (PRR, information component, EBGM with Bayesian
  shrinkage) were not computed. Shrinkage estimators are explicitly designed to
  stabilise small counts and would be the natural comparison; that is the
  obvious next step and is **not** done here.

## What to do about it

The practical implication is small and cheap: when a disproportionality signal
is reported, report its stability alongside it. Running the same analysis over
several disjoint windows costs almost nothing and turns a binary flag into a
flag plus a statement of how reliably it has held. A pair that signals in nine
years of ten is a different object from one that signals in two.

## Reproducing

```bash
pip install -r requirements.txt

python src/fetch.py                 # ~260 openFDA requests, a few minutes
python src/analyse.py               # ROR, CIs, stability tables
python src/figure.py                # results/signal_stability.png
pytest tests/ -q                    # 9 tests on the ROR maths and signal rule
```

`data/faers_counts_raw.csv.gz` is committed, so `analyse.py` and `figure.py` run
without re-fetching. openFDA data were retrieved on 2026-12-16; the API reported
a last-updated date of 2026-10-28. Re-fetching later will give different numbers,
which is the subject of the repository rather than a flaw in it.

## Layout

```
src/fetch.py        openFDA retrieval
src/ror.py          2x2 construction, ROR, confidence interval, signal rule
src/analyse.py      per-year ROR and per-pair stability
src/figure.py       the figure above
tests/test_ror.py   unit tests for the maths
data/               raw counts as retrieved
results/            ror_by_year, pair_stability, summary.json, figure
```

The ROR arithmetic is isolated in `src/ror.py` and tested separately because
every number in this README depends on it, and an error there would be wrong but
entirely plausible.

## Data source and licence

Adverse event reports from the FDA Adverse Event Reporting System via the
[openFDA API](https://open.fda.gov/apis/drug/event/). openFDA states that the
data are not validated and should not be used to make medical decisions.

Code released under the MIT Licence.
