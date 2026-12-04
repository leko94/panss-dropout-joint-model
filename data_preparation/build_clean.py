"""
Build a clean analysis dataset from the original SPSS file.

Decisions, all auditable:
  * Patient key is TRIAL + CRFID. CRFID alone is reused across trials (1,612
    distinct values for 2,151 patients), so using it alone silently merges
    patients from different trials.
  * XTIME == 99 rows are EXCLUDED. They are the trial endpoint records and they
    are last-observation-carried-forward: the value equals the patient's last
    real visit for 97% of patients (92.5% of those who left early). They are not
    a further visit.
  * PANSS is reconstructed: at week 0 it is BASPANSS (PANSS_CH is missing for
    every baseline row); afterwards it is BASPANSS + PANSS_CH.
  * Week is XTIME, the number of weeks since baseline.
  * Dose is the RANDOMISED dose parsed from RANDGRP, not XRXMODB. XRXMODB is the
    mode dose actually taken, which is post-randomisation (it responds to
    tolerability and to dropout) and is 2 mg for placebo patients. XRXMODB is
    kept in the file but flagged.
  * Each trial's scheduled visit grid is derived as the weeks attended by at
    least half its patients; visits off that grid (nine rows in all) are kept but
    flagged, not forced into a neighbouring slot.
"""
import pyreadstat, pandas as pd, numpy as np, re, os, sys

# usage: python build_clean.py "<path to Schizophrenia Data Set.sav>" <output folder>
# The SPSS file is held by the South African Medical Research Council and is not distributed.
SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
os.makedirs(OUT, exist_ok=True)

raw, meta = pyreadstat.read_sav(SRC)
log = []
def note(s):
    log.append(s); print(s)

note(f"source rows {len(raw)}, columns {len(raw.columns)}")
raw["PatientID"] = raw.TRIAL.str.strip() + "-" + raw.CRFID.astype(int).astype(str)
note(f"distinct CRFID {raw.CRFID.nunique()}; distinct TRIAL+CRFID {raw.PatientID.nunique()}"
     "  -> CRFID is not unique across trials, so the composite key is used")

# --- separate the LOCF endpoint records before anything else ---
ep = raw[raw.XTIME == 99].copy()
d  = raw[raw.XTIME != 99].copy()
note(f"endpoint (XTIME=99) rows removed: {len(ep)} on {ep.PatientID.nunique()} patients")

# --- reconstruct PANSS ---
for frame in (d, ep):
    frame["PANSS"] = np.where(frame.XTIME == 0, frame.BASPANSS, frame.BASPANSS + frame.PANSS_CH)
note(f"baseline rows with PANSS_CH present: {int(d.loc[d.XTIME==0,'PANSS_CH'].notna().sum())}"
     " (none: baseline PANSS comes from BASPANSS)")

# evidence that the endpoint record is carried forward
realv = d[d.PANSS.notna()].sort_values(["PatientID", "XTIME"])
last = realv.groupby("PatientID").agg(lw=("XTIME", "last"), lp=("PANSS", "last"))
chk = last.join(ep.groupby("PatientID").PANSS.last().rename("epp"), how="inner").dropna()
eq = np.isclose(chk.lp, chk.epp)
note(f"endpoint record equals the last real visit for {eq.mean()*100:.1f}% of patients "
     f"({eq[chk.lw == 8].mean()*100:.1f}% of completers, {eq[chk.lw < 8].mean()*100:.1f}% of early leavers)")

# --- drop rows with no usable PANSS ---
n0 = len(d); d = d[d.PANSS.notna()].copy()
note(f"rows without a usable PANSS removed: {n0 - len(d)}")
d = d[(d.PANSS >= 30) & (d.PANSS <= 210)]
note(f"PANSS range after cleaning: {d.PANSS.min():.0f} to {d.PANSS.max():.0f} (scale limits 30-210)")

# --- randomised dose from the randomisation group ---
def dose(g):
    m = re.search(r"(\d+)\s*MG", str(g).upper())
    return float(m.group(1)) if m else np.nan
d["RandGroup"] = d.RANDGRP.str.strip()
d["DoseRandomised_mg"] = d.RandGroup.map(dose)
d["FlexibleDose"] = d.DoseRandomised_mg.isna() & (d.XTREAT.str.strip() != "PLACEBO")
note("randomised doses: " + ", ".join(
    f"{k}={'NA' if pd.isna(v) else int(v)}" for k, v in
    d.groupby("RandGroup").DoseRandomised_mg.first().items()))

# --- scheduled visit grid per trial ---
d["Trial"] = d.MAININVS.str.strip(); d["TrialID"] = d.TRIAL.str.strip()
npat = d.groupby("Trial").PatientID.nunique()
grid = {}
for t, s in d.groupby("Trial"):
    att = s.groupby("XTIME").PatientID.nunique()
    grid[t] = sorted(att[att >= 0.5 * npat[t]].index.tolist())
    note(f"{t:10s} n={npat[t]:5d}  scheduled weeks {grid[t]}")
d["OnSchedule"] = [w in grid[t] for w, t in zip(d.XTIME, d.Trial)]
note(f"off-schedule visits kept but flagged: {int((~d.OnSchedule).sum())} rows")

# --- tidy long file ---
long = pd.DataFrame({
    "PatientID": d.PatientID, "Trial": d.Trial, "TrialID": d.TrialID,
    "Investigator": d.INVEST.str.strip(),
    "Treatment": d.XTREAT.str.strip(), "RandGroup": d.RandGroup,
    "DoseRandomised_mg": d.DoseRandomised_mg, "FlexibleDose": d.FlexibleDose,
    "WeeksFromBaseline": d.XTIME.astype(float),
    "PANSS": d.PANSS.astype(float),
    "BaselinePANSS": d.BASPANSS.astype(float),
    "PANSSChangeFromBaseline": d.PANSS_CH.astype(float),
    "OnSchedule": d.OnSchedule,
    "ModeDoseTaken_mg_postbaseline": d.XRXMODB.astype(float),
    "CGI_Severity": d.CGI_SEV.astype(float),
    "BaselineBPRS": d.BASBPRS.astype(float),
}).sort_values(["Trial", "PatientID", "WeeksFromBaseline"]).reset_index(drop=True)

# --- patient-level file ---
rows = []
for pid, g in long[long.OnSchedule].groupby("PatientID"):
    t = g.Trial.iloc[0]; gr = grid[t]
    weeks = sorted(g.WeeksFromBaseline.unique())
    final = gr[-1]
    lastv = max(weeks)
    pattern = "".join("1" if w in weeks else "0" for w in gr)
    k = len(weeks)
    monotone = pattern[:k] == "1" * k and "1" not in pattern[k:]
    nxt = [w for w in gr if w > lastv]
    rows.append(dict(
        PatientID=pid, Trial=t, TrialID=g.TrialID.iloc[0],
        Treatment=g.Treatment.iloc[0], RandGroup=g.RandGroup.iloc[0],
        DoseRandomised_mg=g.DoseRandomised_mg.iloc[0], FlexibleDose=bool(g.FlexibleDose.iloc[0]),
        BaselinePANSS=g.BaselinePANSS.iloc[0],
        nVisits=k, LastVisitWeek=lastv, FinalScheduledWeek=final,
        CompletedTrial=int(lastv == final), Dropout=int(lastv != final),
        DropoutIntervalStart=lastv if lastv != final else np.nan,
        DropoutIntervalEnd=(nxt[0] if nxt else np.nan) if lastv != final else np.nan,
        AttendancePattern=pattern, MonotoneAttendance=int(monotone),
        FirstPANSS=g.PANSS.iloc[0], LastPANSS=g.PANSS.iloc[-1]))
pat = pd.DataFrame(rows).sort_values(["Trial", "PatientID"]).reset_index(drop=True)

note("\npatient-level summary:")
for t, s in pat.groupby("Trial"):
    note(f"  {t:10s} n={len(s):5d}  dropouts {s.Dropout.sum():4d} ({100*s.Dropout.mean():4.1f}%)"
         f"  final scheduled week {s.FinalScheduledWeek.iloc[0]:.0f}"
         f"  intermittent attendance {int((1-s.MonotoneAttendance).sum()):3d}")
note("\nby treatment:")
note(pat.groupby(["Trial", "Treatment"]).agg(
    n=("PatientID", "size"), dropouts=("Dropout", "sum"),
    pct=("Dropout", lambda x: round(100*x.mean(), 1))).to_string())

long.to_csv(f"{OUT}/panss_long.csv", index=False)
pat.to_csv(f"{OUT}/panss_patient.csv", index=False)
open(f"{OUT}/build_log.txt", "w").write("\n".join(log))
print(f"\nlong {long.shape}  patient {pat.shape}")
