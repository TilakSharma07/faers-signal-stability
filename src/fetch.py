"""Fetch FAERS report counts from openFDA.

Pulls, for each drug x year, the number of reports naming that drug and the
count of each reported reaction term, plus the per-year totals needed for the
2x2 table. Writes data/faers_counts_raw.csv.gz.

openFDA without an API key allows count limit<=500 and ~1000 requests/day.
This script issues roughly 20 + 2*len(DRUGS)*len(YEARS) requests.
"""
import time, argparse, pathlib
import pandas as pd, requests

BASE = "https://api.fda.gov/drug/event.json"

DRUGS = ["methotrexate", "metformin", "gabapentin", "tacrolimus", "cyclosporine",
         "latanoprost", "isotretinoin", "imatinib", "rifampin", "isoniazid",
         "amiodarone", "tildrakizumab"]
YEARS = list(range(2016, 2026))
REACTION_FIELD = "patient.reaction.reactionmeddrapt.exact"
TOP_N = 500          # openFDA caps count limit at 500 without an API key


def query(**params):
    """GET with retries. openFDA returns 404 when a search matches nothing."""
    for attempt in range(5):
        r = requests.get(BASE, params=params, timeout=60)
        if r.status_code == 200:
            return r.json()
        if r.status_code == 404:
            return None
        time.sleep(1.5 * (attempt + 1))
    r.raise_for_status()


def window(year):
    return f"receivedate:[{year}0101 TO {year}1231]"


def main(out):
    totals, events = {}, {}
    for y in YEARS:
        totals[y] = query(search=window(y), limit=1)["meta"]["results"]["total"]
        d = query(search=window(y), count=REACTION_FIELD, limit=TOP_N)
        events[y] = {r["term"]: r["count"] for r in d["results"]}
        time.sleep(0.3)

    rows = []
    for drug in DRUGS:
        for y in YEARS:
            s = f'patient.drug.openfda.generic_name:"{drug}" AND {window(y)}'
            meta = query(search=s, limit=1)
            n_drug = 0 if meta is None else meta["meta"]["results"]["total"]
            if n_drug == 0:
                time.sleep(0.25)
                continue
            counts = query(search=s, count=REACTION_FIELD, limit=TOP_N)
            if counts:
                for r in counts["results"]:
                    rows.append({"drug": drug, "year": y, "event": r["term"],
                                 "a": r["count"], "n_drug": n_drug,
                                 "n_event": events[y].get(r["term"]),
                                 "N": totals[y]})
            time.sleep(0.25)

    df = pd.DataFrame(rows)
    assert len(df) > 0, "no rows fetched"
    assert df.a.min() > 0
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False, compression="gzip")
    print(f"{len(df):,} drug-event-year rows -> {out}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="data/faers_counts_raw.csv.gz")
    main(p.parse_args().out)
