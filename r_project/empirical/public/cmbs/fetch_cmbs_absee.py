#!/usr/bin/env python3
"""
Download and parse SEC EDGAR Form ABS-EE (Reg AB II) monthly loan-level
cash-flow disclosures for U.S. Commercial Mortgage-Backed Securities (CMBS).

Public data source: https://www.sec.gov/edgar (100% public, no login required).
Respects SEC EDGAR fair-access guidelines: custom User-Agent and a strict
global rate limiter capped at 6.5 requests/sec (below SEC's 10 req/sec limit).
Run from r_project/:  SEC_USER_AGENT="Name contact" python3 empirical/public/cmbs/fetch_cmbs_absee.py
Resumable per trust (writes per-trust CSVs, then merges into cmbs_loan_monthly_panel.csv).
"""
import concurrent.futures
import csv
import json
import os
import ssl
import threading
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("empirical/data_in/public_datasets/sec_cmbs_absee")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# The SEC asks for a name and a contact address: set SEC_USER_AGENT before running.
HEADERS = {"User-Agent": os.environ.get("SEC_USER_AGENT", "research script")}
CTX = ssl.create_default_context()

# 6 conduit CMBS trusts spanning 2017-2021 issuance vintages (~500+ CRE loans)
TRUSTS = [
    ("0001695924", "WFCM_2017_RC1", 2017),
    ("0001700668", "CGCMT_2017_P7", 2017),
    ("0001729832", "WFCM_2018_C43", 2018),
    ("0001763001", "WFCM_2019_C49", 2019),
    ("0001799385", "WFCM_2020_C55", 2020),
    ("0001851817", "WFCM_2021_C59", 2021),
]

LOAN_FIELDS = [
    "assetNumber",
    "reportingPeriodBeginningDate",
    "reportingPeriodEndDate",
    "originationDate",
    "originalLoanAmount",
    "originalTermLoanNumber",
    "originalAmortizationTermNumber",
    "originalInterestOnlyTermNumber",
    "maturityDate",
    "originalInterestRatePercentage",
    "interestRateSecuritizationPercentage",
    "interestOnlyIndicator",
    "balloonIndicator",
    "scheduledPrincipalBalanceSecuritizationAmount",
    "reportPeriodBeginningScheduleLoanBalanceAmount",
    "reportPeriodEndActualBalanceAmount",
    "reportPeriodEndScheduledLoanBalanceAmount",
    "reportPeriodInterestRatePercentage",
    "servicerTrusteeFeeRatePercentage",
    "totalScheduledPrincipalInterestDueAmount",
    "scheduledInterestAmount",
    "scheduledPrincipalAmount",
    "unscheduledPrincipalCollectedAmount",
    "prepaymentPremiumYieldMaintenanceReceivedAmount",
    "otherInterestAdjustmentAmount",
    "otherPrincipalAdjustmentAmount",
    "totalPrincipalInterestAdvancedOutstandingAmount",
    "paidThroughDate",
    "paymentStatusLoanCode",
    "modifiedIndicator",
    "liquidationPrepaymentCode",
    "liquidationPrepaymentDate",
    "realizedLossToTrustAmount",
    "netLiquidationProceedsAmount",
    "repurchaseAmount",
    "NumberProperties",
]

PROP_FIELDS = [
    "propertyTypeCode",
    "propertyState",
    "propertyCity",
    "valuationSecuritizationAmount",
    "mostRecentValuationAmount",
    "mostRecentValuationDate",
    "revenueSecuritizationAmount",
    "mostRecentRevenueAmount",
    "netOperatingIncomeSecuritizationAmount",
    "mostRecentNetOperatingIncomeAmount",
    "physicalOccupancySecuritizationPercentage",
    "mostRecentPhysicalOccupancyPercentage",
]

COLS = ["trust_id", "trust_vintage", "cik", "filing_date"] + LOAN_FIELDS + PROP_FIELDS


class RateLimiter:
    def __init__(self, rate_per_sec: float = 6.5):
        self.min_interval = 1.0 / rate_per_sec
        self.lock = threading.Lock()
        self.next_time = time.monotonic()

    def wait(self):
        with self.lock:
            now = time.monotonic()
            if now < self.next_time:
                sleep_for = self.next_time - now
                self.next_time += self.min_interval
            else:
                sleep_for = 0.0
                self.next_time = now + self.min_interval
        if sleep_for > 0:
            time.sleep(sleep_for)


LIMITER = RateLimiter(rate_per_sec=6.5)


def fetch_bytes(url: str, retries: int = 3) -> bytes:
    for attempt in range(retries):
        try:
            LIMITER.wait()
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=25, context=CTX) as resp:
                return resp.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def get_all_absee_filings(cik: str):
    sub = json.loads(fetch_bytes(f"https://data.sec.gov/submissions/CIK{cik.zfill(10)}.json"))
    filings = []

    def extract(block):
        for i, form in enumerate(block.get("form", [])):
            if form == "ABS-EE":
                filings.append((block["filingDate"][i], block["accessionNumber"][i]))

    extract(sub["filings"]["recent"])
    for extra in sub["filings"].get("files", []):
        extract(json.loads(fetch_bytes(f"https://data.sec.gov/submissions/{extra['name']}")))

    seen = set()
    out = []
    for fdate, adsh in sorted(filings):
        if adsh not in seen:
            seen.add(adsh)
            out.append((fdate, adsh))
    return out


def parse_ex102_xml(xml_bytes: bytes, trust_id: str, trust_vintage: int, cik: str, filing_date: str):
    root = ET.fromstring(xml_bytes)
    rows = []
    for asset in root:
        rec = {
            "trust_id": trust_id,
            "trust_vintage": trust_vintage,
            "cik": cik,
            "filing_date": filing_date,
        }
        props = []
        for ch in asset:
            tag = ch.tag.split("}")[-1]
            if tag == "property":
                p = {}
                for pch in ch:
                    ptag = pch.tag.split("}")[-1]
                    if ptag in PROP_FIELDS and pch.text:
                        p[ptag] = pch.text.strip()
                props.append(p)
            elif tag in LOAN_FIELDS and ch.text:
                rec[tag] = ch.text.strip()
        if props:
            p0 = props[0]
            for pf in PROP_FIELDS:
                rec[pf] = p0.get(pf, "")
            if len(props) > 1:
                for sum_field in [
                    "valuationSecuritizationAmount",
                    "mostRecentValuationAmount",
                    "revenueSecuritizationAmount",
                    "mostRecentRevenueAmount",
                    "netOperatingIncomeSecuritizationAmount",
                    "mostRecentNetOperatingIncomeAmount",
                ]:
                    vals = []
                    for p in props:
                        if p.get(sum_field):
                            try:
                                vals.append(float(p[sum_field]))
                            except ValueError:
                                pass
                    if vals:
                        rec[sum_field] = f"{sum(vals):.2f}"
        rows.append(rec)
    return rows


def fetch_one_filing(args):
    cik, trust_id, vintage, fdate, adsh = args
    adsh_nodash = adsh.replace("-", "")
    base_url = f"https://www.sec.gov/Archives/edgar/data/{int(cik)}/{adsh_nodash}"
    try:
        idx_data = json.loads(fetch_bytes(f"{base_url}/index.json"))
        xmls = [
            it for it in idx_data["directory"]["item"]
            if it["name"].lower().endswith(".xml")
            and "103" not in it["name"].lower()
            and int(it.get("size") or 0) > 40000
        ]
        if not xmls:
            return fdate, [], None
        xml_name = sorted(xmls, key=lambda x: int(x.get("size") or 0), reverse=True)[0]["name"]
        xml_bytes = fetch_bytes(f"{base_url}/{xml_name}")
        return fdate, parse_ex102_xml(xml_bytes, trust_id, vintage, cik, fdate), None
    except Exception as e:
        return fdate, [], f"{fdate} ({adsh}): {e}"


def preserve_completed_trust_from_partial():
    partial = OUT_DIR / "cmbs_loan_monthly_panel.csv"
    t1_path = OUT_DIR / "trust_WFCM_2017_RC1.csv"
    if partial.exists() and not t1_path.exists():
        rows = []
        with open(partial, encoding="utf-8") as f:
            rdr = csv.DictReader(f)
            for r in rdr:
                if r.get("trust_id") == "WFCM_2017_RC1":
                    rows.append(r)
        if len(rows) >= 9000:
            with open(t1_path, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=COLS, extrasaction="ignore")
                w.writeheader()
                w.writerows(rows)
            print(f"[PRESERVED] WFCM_2017_RC1 ({len(rows)} rows) -> {t1_path.name}", flush=True)


def main():
    preserve_completed_trust_from_partial()
    summaries = []

    for cik, trust_id, vintage in TRUSTS:
        t_path = OUT_DIR / f"trust_{trust_id}.csv"
        filings = get_all_absee_filings(cik)
        if t_path.exists() and t_path.stat().st_size > 100000:
            with open(t_path, encoding="utf-8") as f:
                rdr = csv.DictReader(f)
                rows = list(rdr)
            uniq = set(r["assetNumber"] for r in rows)
            print(f"[{trust_id}] SKIP exists ({len(rows)} rows, {len(uniq)} loans)", flush=True)
            summaries.append({
                "trust_id": trust_id, "trust_vintage": vintage, "cik": cik,
                "n_filings": len(filings),
                "first_filing": filings[0][0] if filings else "",
                "last_filing": filings[-1][0] if filings else "",
                "n_unique_loans": len(uniq), "n_loan_months": len(rows), "n_failed": 0,
            })
            continue

        t0 = time.time()
        print(f"[{trust_id}] Fetching {len(filings)} ABS-EE filings ({filings[0][0]} .. {filings[-1][0]})...", flush=True)
        tasks = [(cik, trust_id, vintage, fd, adsh) for fd, adsh in filings]
        all_rows = []
        failed = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
            for fdate, rows, err in ex.map(fetch_one_filing, tasks):
                if err:
                    failed += 1
                    if failed <= 3:
                        print(f"  WARN {trust_id} {err}", flush=True)
                else:
                    all_rows.extend(rows)

        all_rows.sort(key=lambda r: (r.get("filing_date", ""), r.get("assetNumber", "")))
        with open(t_path, "w", newline="", encoding="utf-8") as fout:
            w = csv.DictWriter(fout, fieldnames=COLS, extrasaction="ignore")
            w.writeheader()
            w.writerows(all_rows)
        uniq = set(r.get("assetNumber", "") for r in all_rows)
        print(
            f"[{trust_id}] DONE in {time.time()-t0:.1f}s: {len(all_rows)} loan-months, {len(uniq)} loans, {failed} failed",
            flush=True,
        )
        summaries.append({
            "trust_id": trust_id, "trust_vintage": vintage, "cik": cik,
            "n_filings": len(filings),
            "first_filing": filings[0][0] if filings else "",
            "last_filing": filings[-1][0] if filings else "",
            "n_unique_loans": len(uniq), "n_loan_months": len(all_rows), "n_failed": failed,
        })

    # Merge all per-trust CSVs into cmbs_loan_monthly_panel.csv
    panel_path = OUT_DIR / "cmbs_loan_monthly_panel.csv"
    total = 0
    with open(panel_path, "w", newline="", encoding="utf-8") as fout:
        w = csv.DictWriter(fout, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for _, trust_id, _ in TRUSTS:
            t_path = OUT_DIR / f"trust_{trust_id}.csv"
            if t_path.exists():
                with open(t_path, encoding="utf-8") as fin:
                    for r in csv.DictReader(fin):
                        w.writerow(r)
                        total += 1

    meta_path = OUT_DIR / "cmbs_trusts_summary.csv"
    with open(meta_path, "w", newline="", encoding="utf-8") as fmeta:
        w = csv.DictWriter(fmeta, fieldnames=list(summaries[0].keys()))
        w.writeheader()
        w.writerows(summaries)

    print(f"\nALL DONE! Merged {total} total loan-month rows into {panel_path}", flush=True)


if __name__ == "__main__":
    main()
