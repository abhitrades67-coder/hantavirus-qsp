# -*- coding: utf-8 -*-
"""Re-derive every number quoted in the results and check it against the text.

The tables are generated from outputs/ by build_tables.py and cannot drift.
The numbers quoted in running prose can, so each one is recomputed here from
the same CSV files and compared with the sentence that carries it. A mismatch
fails the build.

Values are compared as they are written, that is after rounding to the number
of digits the manuscript uses, so a claim is accepted only if it reads the way
the data say it should. The rounding is not chosen here: pc() implements the
convention the Methods state, which is one decimal place for percentages and
one significant figure below 0.1%, and pc3() the single declared exception,
the ribavirin ablation comparison, which turns on a difference smaller than
0.1 percentage points and so is given to three places.

Usage, from the repository root:
    python "manuscript/Biomedicine & Pharmacotherapy/_src/check_numbers.py"
"""
import csv
import io
import math
import os
import re
import statistics as st
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(PKG))
OUT = os.path.join(REPO, "outputs")

fails = []


def rd(name):
    with io.open(os.path.join(OUT, name), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


MAN = io.open(os.path.join(HERE, "manuscript.md"), encoding="utf-8").read()
BODY = MAN.split("## References")[0]


def says_anywhere(fragment, label):
    """As says(), but searches the whole document, captions and table
    footnotes included. Those sit after "## References" in the source, so
    says() never saw them; a wrong citation in a figure legend survived
    every run of this checker until it was found by hand."""
    if fragment in MAN:
        print("  ok    %-46s %s" % (label, fragment[:76]))
    else:
        fails.append(label)
        print("  FAIL  %-46s not in the document: %s" % (label, fragment[:76]))


def says(fragment, label):
    """The manuscript must contain this exact fragment."""
    if fragment in BODY:
        print("  ok    %-46s %s" % (label, fragment[:76]))
    else:
        fails.append(label)
        print("  FAIL  %-46s not in the text: %s" % (label, fragment[:76]))


def num(x):
    return float(x)


def pcv(x):
    """A percentage as the stated convention writes it, without the sign:
    one decimal place, or one significant figure below 0.1%, where one
    decimal place would record every such value as zero. Identical to
    pcv() in build_tables.py, so text and tables round alike. Written with
    explicit decimal places rather than str(float(...)), which switches to
    exponent form ('8e-05') below 1e-4."""
    x = float(x)
    if x == 0:
        return "0.0"
    if abs(x) < 0.1:
        s = "%.*f" % (-int(math.floor(math.log10(abs(x)))), x)
        if abs(float(s)) < 0.1:          # 0.096 rounds up into the next decade
            return s
    return "%.1f" % x


def pc(x):
    return pcv(x) + "%"


def pc3(x):
    """Three decimal places: the declared exception, used only where a
    comparison turns on less than 0.1 percentage points."""
    return "%.3f%%" % float(x)


# -------------------------------------------------- the representative patient
print("\n== representative placebo patient ==")
D = {r["quantity"]: num(r["value"]) for r in rd("representative_placebo.csv")}
# The viral peak is reported on the INFECTION clock, because since
# symptom_onset_day became 10 on 2026-12-17 the peak falls before t = 0 of the
# therapeutic simulation and the post-onset maximum is the value at the window
# edge, not the peak. The article gives both: the peak, and the viraemia the
# patient presents with.
says("peaked at %.2f × 10^7^ copies ml^−1^ on day %.1f after infection"
     % (D["V_peak_inf"] / 1e7, D["t_V_peak_inf"]), "peak viral load and day")
says("falls %.1f days before the patient presents" % abs(D["t_V_peak_rel_onset"]),
     "viral peak relative to onset")
says("from %.2f × 10^7^ copies ml^−1^ at onset" % (D["V_at_onset"] / 1e7),
     "viraemia at symptom onset")
says("permeability at %.1f on day %.1f" % (D["P_peak"], D["t_P_peak"]),
     "permeability peak")
says("renal injury at %.1f on day %.1f" % (D["K_peak"], D["t_K_peak"]),
     "renal injury peak")
says("platelet nadir of %.0f" % D["PLT_nadir"], "platelet nadir")
says("pulmonary injury peaking at %.1f" % D["L_peak"], "pulmonary injury peak")
says("Mortality was %s" % pc(D["mortality_pct"]), "mortality")
# The horizon sentences quote the 21-day and 42-day placebo mortality and were
# unchecked until 2026-12-09, so a recalibration could leave them stale. The
# 42-day figure is the placebo column of the duration sweep.
_h42 = 100 * num([r for r in rd("duration_start_data.csv")][0]["placebo_mortality"])
says("insensitive to extending it (%s at 21 days, %s at 42 days)"
     % (pc(D["mortality_pct"]), pc(_h42)), "horizon, main text")
says("dialysis risk %s" % pc(D["dialysis_pct"]), "dialysis risk")
says("support risk %s" % pc(D["ecmo_pct"]), "extracorporeal support risk")
says("infected cells reach %.2f × 10^6^" % (D["I_peak_inf"] / 1e6),
     "infected-cell peak")
# Evaluated at the true peak, on the infection clock, for the reason above.
m = re.search(r"within ([\d.]+)% of \*pI\*/\*c\*", BODY)
if m and num(m.group(1)) >= D["V_peak_inf_vs_pI_over_c_pct"]:
    print("  ok    %-46s stated bound %s%% holds (actual %.4f%%)"
          % ("quasi-steady-state bound", m.group(1),
             D["V_peak_inf_vs_pI_over_c_pct"]))
else:
    fails.append("quasi-steady-state bound")
    print("  FAIL  quasi-steady-state bound: actual %.4f%%"
          % D["V_peak_inf_vs_pI_over_c_pct"])

ce = {r["arm"]: r for r in rd("clinical_endpoints.csv")}
says("placebo mortality averaged %s"
     % pc(100 * num(ce["placebo"]["mortality_risk_mean"])), "population mean")
says("median of %s"
     % pc(100 * num(ce["placebo"]["mortality_median"])), "population median")

# ------------------------------------------------------------ mechanism weights
print("\n== mechanism weights ==")
W = {(r["quantity"], r["component"]): num(r["percent"])
     for r in rd("mechanism_weights.csv")}


def w(q, c):
    return W[(q, c)]


says("Renal injury contributes %s"
     % pc(w("Mortality probability", "Renal injury (peak and integral)")),
     "renal share")
says("pulmonary injury %s"
     % pc(w("Mortality probability", "Pulmonary injury")), "pulmonary share")
says("cytokine term contributes %s"
     % pc(w("Mortality probability", "Pro-inflammatory cytokines")),
     "cytokine share")
says("%s of infected-cell removal"
     % pc(w("Infected-cell clearance", "NK-mediated")), "NK share")
says("natural turnover (%s)"
     % pc(w("Infected-cell clearance", "Natural turnover")), "turnover share")
says("killing (%s)"
     % pc(w("Infected-cell clearance", "CD8+ killing")), "CD8 share")
ab = (w("Viral clearance", "IgM neutralisation")
      + w("Viral clearance", "IgG neutralisation"))
says("%s of viral clearance" % pc(ab), "antibody share")
says("at most %s"
     % pc(w("Type I interferon", "Maximum suppression of viral production")),
     "interferon suppression")
says("runs at %s of its capacity"
     % pc(w("Cytokine auto-amplification", "Fraction of capacity used")),
     "cytokine auto-amplification")

# --------------------------------------------- antiviral effect and the window
print("\n== antiviral effect and treatment window ==")
win = {(r["arm"], int(num(r["treatment_day"]))): r
       for r in rd("treatment_window.csv")}
pl_auc = num(win[("ribavirin", 1)]["placebo_V_AUC"])
pl_mort = 100 * num(win[("ribavirin", 1)]["placebo_mortality"])


def auc_pct(arm):
    return 100 * num(win[(arm, 1)]["V_AUC"]) / pl_auc


says("integral to %s of placebo" % pc(auc_pct("ribavirin")),
     "ribavirin exposure")
says("favipiravir to %s" % pc(auc_pct("favipiravir")), "favipiravir exposure")
says("combination reached %s" % pc(auc_pct("combination")),
     "combination exposure")


def mort(arm, day):
    return 100 * num(win[(arm, day)]["mortality_prob"])


def rrr(arm, day):
    return num(win[(arm, day)]["RRR"])


says("combination mortality was %s," % pc(mort("combination", 1)),
     "combination day 1 mortality")
says("%s relative reduction" % pc(rrr("combination", 1)),
     "combination day 1 reduction")
says("falling to %s (%s) by day 4"
     % (pc(mort("combination", 4)), pc(rrr("combination", 4))),
     "combination day 4")
says("%s (%s) by day 7"
     % (pc(mort("combination", 7)), pc(rrr("combination", 7))),
     "combination day 7")
says("Ribavirin gave %s on day 1 (%s)"
     % (pc(mort("ribavirin", 1)), pc(rrr("ribavirin", 1))), "ribavirin day 1")
says("falling to %s on day 7 (%s)"
     % (pc(mort("ribavirin", 7)), pc(rrr("ribavirin", 7))), "ribavirin day 7")
says("gave %s on day 1 (%s) and %s on day 2"
     % (pc(mort("favipiravir", 1)), pc(rrr("favipiravir", 1)),
        pc(mort("favipiravir", 2))), "favipiravir days 1 and 2")

org = rd("organ_peak_data.csv")
plc = rd("organ_peak_placebo.csv")
pm = {k: st.median(num(r[k]) for r in plc) for k in plc[0]}
KEYS = ["P_peak", "K_peak", "L_peak"]


def trio(arm):
    """The three compartment peaks as a percentage of placebo, written the
    way the manuscript lists them: 'a%, b% and c%'."""
    r = [x for x in org
         if x["arm"] == arm and int(num(x["treatment_day"])) == 1][0]
    v = [pc(100 * num(r[k]) / pm[k]) for k in KEYS]
    return "%s, %s and %s" % tuple(v)


says("injury to %s of placebo" % trio("ribavirin"), "ribavirin organ")
says("combination to %s" % trio("combination"), "combination organ")
says("favipiravir reached %s" % trio("favipiravir"), "favipiravir organ")
for day, word in ((5, "By day 5"), (7, "by day 7")):
    lo = min(100 * num(r[k]) / pm[k] for r in org
             if int(num(r["treatment_day"])) == day for k in KEYS)
    stated = re.search(r"%s .{0,60}?at or above (\d+)%%" % word, BODY)
    if stated and int(stated.group(1)) <= lo:
        print("  ok    %-46s day %d lower bound %s%% holds (actual %.2f%%)"
              % ("organ injury floor", day, stated.group(1), lo))
    else:
        fails.append("organ injury floor day %d" % day)
        print("  FAIL  organ injury floor day %d: actual minimum %.4f%%"
              % (day, lo))

# ------------------------------------------- the assumed incubation interval
print("\n== the assumed incubation interval ==")
# This block replaced the "duration rather than timing" checks on 2026-12-17.
# Those pinned a day-1 favipiravir penalty that the article now withdraws: it
# was an artifact of symptom_onset_day = 5. The checks below pin the result
# that replaced it, which is read from R/burnin_sensitivity.R.
bs = rd("burnin_sensitivity.csv")
B = {int(num(r["symptom_onset_day"])): r for r in bs}

PLT_LO, PLT_HI = 1.0, 6.0          # reported nadir window, [25]
VCLR_MAX = 16.0                    # reported clearance, [26]
CD8_MAX = 14.0                     # reported CD8+ peak, [20]
TRIAL_RRR = 100 * (10 / 117 - 3 / 125) / (10 / 117)

# Every row must still meet the single calibration target, or the comparison
# between rows is not a like-for-like one and the whole argument fails.
_mort = [100 * num(r["placebo_mortality"]) for r in bs]
if max(abs(m - 8.547008547008547) for m in _mort) < 5e-3:
    print("  ok    %-46s 8.5%% at every interval from %g to %g days"
          % ("calibration target held across the scan",
             min(B), max(B)))
else:
    fails.append("calibration target held across the scan")
    print("  FAIL  calibration target held across the scan: %.4f to %.4f%%"
          % (min(_mort), max(_mort)))


def _window(pred):
    return sorted(k for k, r in B.items() if pred(r))


plt_ok = _window(lambda r: PLT_LO <= num(r["plt_nadir_day"]) <= PLT_HI)
says("requires an interval between %d and %d days" % (min(plt_ok), max(plt_ok)),
     "platelet nadir window")

vclr_ok = _window(lambda r: num(r["viral_clear_day"]) <= VCLR_MAX)
says("requires at least %d days" % min(vclr_ok), "viraemia clearance window")

cd8_ok = _window(lambda r: num(r["cd8_peak_day"]) <= CD8_MAX)
says("requires more than %d days" % (min(cd8_ok) - 2), "CD8 peak window")

trial_ok = _window(lambda r: num(r["ceiling_rrr"]) >= TRIAL_RRR)
says("requires an interval of %d to %d days" % (min(trial_ok), max(trial_ok)),
     "interval the trial effect requires")

# The two requirements must not intersect, or the article's central claim is
# wrong. This is the one check that would invalidate the result outright.
if set(plt_ok) & set(trial_ok):
    fails.append("the two requirements do not intersect")
    print("  FAIL  the two requirements do not intersect: overlap at %s"
          % sorted(set(plt_ok) & set(trial_ok)))
else:
    print("  ok    %-46s nadir %s vs trial %s, disjoint"
          % ("the two requirements do not intersect", plt_ok, trial_ok))

says("%s unadjusted reduction between them" % pc(TRIAL_RRR), "trial unadjusted RRR")
says("raises the day-1 reduction only to %s at a 10-day interval"
     % pc(num(B[10]["ceiling_rrr"])), "ceiling at 10 days")
says("and to %s at 13 days" % pc(num(B[13]["ceiling_rrr"])), "ceiling at 13 days")
says("it reaches %s and %s" % (pc(num(B[4]["ceiling_rrr"])),
                               pc(num(B[5]["ceiling_rrr"]))), "ceiling at 4 and 5 days")
says("day-1 ribavirin gives %s against a placebo %s, a reduction of %s"
     % (pc(100 * num(B[10]["ribavirin_mortality"])),
        pc(100 * num(B[10]["placebo_mortality"])),
        pc(num(B[10]["ribavirin_rrr"]))), "ribavirin at the adopted interval")
says("pool is %s intact at symptom onset for a 5-day interval, %s intact at 7 days"
     % (pc(100 * num(B[5]["target_frac_onset"])),
        pc(100 * num(B[7]["target_frac_onset"]))), "target-cell pool at onset")

hum = {num(r["antibody_scaling"]): r for r in rd("humoral_scan.csv")}
_d = [num(r["day1_minus_day2_points"]) for r in hum.values()]
if all(x < 0 for x in _d):
    print("  ok    %-46s day 1 better than day 2 at every scaling"
          % "no start-day reversal at any humoral strength")
else:
    fails.append("no start-day reversal at any humoral strength")
    print("  FAIL  no start-day reversal at any humoral strength: %s" % _d)

# ------------------------------------------- ribavirin non-antiviral terms
print("\n== ribavirin non-antiviral terms ==")
abl = {r["scenario"]: r for r in rd("ablation_summary.csv")}


def am_(k):
    return 100 * num(abl[k]["mortality_prob"])


# The one place the manuscript gives three decimals, because the difference
# it reports is smaller than 0.1 percentage points.
says("mortality from %s to %s"
     % (pc3(am_("ribavirin_day1_default")),
        pc3(am_("ribavirin_day1_no_immuno"))), "immunomodulatory ablation")
# Injury indices follow the stated convention (one decimal place); only the
# mortality comparison takes the three-place exception.
says("renal injury unchanged at %.1f"
     % num(abl["ribavirin_day1_default"]["K_peak"]), "renal injury unchanged")
says("raised mortality to %s and renal injury to %.1f"
     % (pc3(am_("ribavirin_day1_no_endothelial")),
        num(abl["ribavirin_day1_no_endothelial"]["K_peak"])),
     "endothelial ablation")
says("together (%s)" % pc3(am_("ribavirin_day1_no_nonantiviral")), "all three")
says("recovery term alone raised mortality to %s"
     % pc3(am_("ribavirin_day1_no_recovery")), "recovery ablation")
says("(%s by default, %s without the endothelial effect)"
     % (pc3(am_("combination_day1_default")),
        pc3(am_("combination_day1_no_endothelial"))), "combination ablation")

# -------------------------------------------------------- adaptive immunity
print("\n== adaptive immunity ==")
# ad/am used to be defined by the "duration rather than timing" block, which
# was removed on 2026-12-17; they are defined here now so this block stands on
# its own.
ad = rd("adaptive_peak_data.csv")
adp = rd("adaptive_peak_placebo.csv")
am = {k: st.median(num(r[k]) for r in adp) for k in adp[0]}
dev = max(abs(100 * num(r[k]) / am[k] - 100) for r in ad
          for k in ("CD8_E_peak", "CD4_peak"))
m = re.search(r"within ([\d.]+)% of placebo across all arms", BODY)
if m and num(m.group(1)) >= dev:
    print("  ok    %-46s stated %s%% holds (actual %.4f%%)"
          % ("CD8 and CD4 invariance", m.group(1), dev))
else:
    fails.append("CD8 and CD4 invariance")
    print("  FAIL  CD8 and CD4 invariance: actual %.4f%%" % dev)


def apct(arm, day, key):
    r = [x for x in ad
         if x["arm"] == arm and int(num(x["treatment_day"])) == day][0]
    return 100 * num(r[key]) / am[key]


says("IgM reaches %s of placebo with day-1 favipiravir and %s"
     % (pc(apct("favipiravir", 1, "IgM_peak")),
        pc(apct("combination", 1, "IgM_peak"))), "IgM modulation")
igg = [100 * num(r["IgG_peak"]) / am["IgG_peak"] for r in ad]
says("IgG modulation runs between %s and %s" % (pc(min(igg)), pc(max(igg))),
     "IgG modulation")

# ----------------------------------------------------- post-exposure prophylaxis
print("\n== post-exposure prophylaxis ==")
pep = rd("preexposure_results.csv")
says("All %d prophylaxis scenarios" % len(pep), "scenario count")
early = [num(r["V_peak"]) for r in pep
         if r["arm"] != "placebo" and int(num(r["pep_day"])) <= 1]
says("between %.2f × 10^3^ and %.2f × 10^3^ copies ml^−1^"
     % (min(early) / 1e3, max(early) / 1e3), "day 0 to 1 peaks")


def pv(arm, day, key="V_peak"):
    return num([r for r in pep if r["arm"] == arm
                and int(num(r["pep_day"])) == day][0][key])


says("against %.2f × 10^7^ for placebo" % (pv("placebo", 0) / 1e7),
     "placebo peak")
d2 = min(pv(a, 2) for a in ("favipiravir", "combination"))
says("reached only %.2f × 10^4^" % (d2 / 1e4), "day 2 lowest peak")
import math
for arm, sci in (("combination", 1e6), ("favipiravir", 1e7),
                 ("ribavirin", 1e7)):
    says("%.2f × 10^%d^"
         % (pv(arm, 5) / sci, int(round(math.log10(sci)))),
         "day 5 %s peak" % arm)
    says(pc(100 * pv(arm, 5, "mortality_prob")), "day 5 %s mortality" % arm)

# ---------------------------------------- what the calibration datum identifies
print("\n== what the calibration datum identifies ==")
ridge = {num(r["f"]): r for r in rd("identifiability_ridge.csv")}
a, b = ridge[1], ridge[100]
# Along the ridge the calibration-visible mortality barely moves, so the text
# states a bound rather than two values that would round to the same figure.
spread = abs(num(b["placebo_mortality"]) - num(a["placebo_mortality"]))
m = re.search(r"placebo mortality by less than ([\d.]+) percentage points", BODY)
if m and num(m.group(1)) >= spread:
    print("  ok    %-46s stated bound %s pp holds (actual %.4f pp)"
          % ("ridge mortality", m.group(1), spread))
else:
    fails.append("ridge mortality")
    print("  FAIL  ridge mortality: actual spread %.4f percentage points"
          % spread)
says("renal injury from %.1f to %.1f" % (num(a["K_peak"]), num(b["K_peak"])),
     "ridge renal")
says("pulmonary injury from %.1f to %.1f"
     % (num(a["L_peak"]), num(b["L_peak"])), "ridge pulmonary")
says("nadir from %.0f µl^−1^ to %.0f µl^−1^" % (
    num(a["PLT_nadir"]), num(b["PLT_nadir"])), "ridge platelet nadir")
says("dialysis risk from %s to %s"
     % (pc(num(a["dialysis_risk"])), pc(num(b["dialysis_risk"]))),
     "ridge dialysis")
says("falls from %.2f × 10^7^ to %.2f × 10^5^ copies"
     % (num(a["V_peak"]) / 1e7, num(b["V_peak"]) / 1e5), "ridge viral peak")
says("reduction from %s to %s"
     % (pc(num(a["combo_day1_RRR"])), pc(num(b["combo_day1_RRR"]))),
     "ridge RRR")

# ------------------------------------------------- the profiles, one at a time
print("\n== one parameter at a time ==")
prof = [r for r in rd("identifiability_profile.csv")
        if r["consistent"] == "TRUE" and r["combo_RRR"] not in ("", "NA")]
by = {}
for r in prof:
    by.setdefault(r["label"], []).append(num(r["combo_RRR"]))
says("benefits between %s and %s"
     % (pc(min(by["Viral production rate (p)"])),
        pc(max(by["Viral production rate (p)"]))),
     "viral production span")
says("constant between %s and %s"
     % (pc(min(by["Infection rate (beta)"])),
        pc(max(by["Infection rate (beta)"]))),
     "infection rate span")
allr = [x for v in by.values() for x in v]
says("benefits from %d%% to %d%%"
     % (round(min(allr)), round(max(allr))), "overall span")

# ------------------------------------------- the joint region, all at once
print("\n== all parameters at once ==")
J = {r["quantity"]: num(r["value"]) for r in rd("identifiability_joint.csv")}
says("interval runs from %s to %s" % (pc(J["ci_lower_pct"]), pc(J["ci_upper_pct"])),
     "binomial interval")
says("rejects only %d of the %d designs" % (J["n_rejected"], J["n_established"]),
     "designs rejected")
says("remaining %d the predicted" % J["n_consistent"], "designs retained")
says("runs from %s to %s" % (pc(J["rrr_min"]), pc(J["rrr_max"])), "joint span")
says("interquartile range of %s to %s and a median of %s"
     % (pc(J["rrr_q1"]), pc(J["rrr_q3"]), pc(J["rrr_median"])),
     "joint quartiles")
# The abstract states the same joint figures in its own words, so the checks
# above do not reach them. Without these two the abstract could keep a stale
# count after a rerun changed the Results.
says("and %s to %s across %d jointly varied designs"
     % (pc(J["rrr_min"]), pc(J["rrr_max"]), J["n_consistent"]),
     "abstract joint span and count")
# Round, do not ceil. math.ceil turned a sampled maximum of 98.09% into a
# reported 99%, which overstated the widest single-parameter span by almost a
# point and disagreed with table 2, which prints 98.1 for the same quantity.
says("spans %d%% to %d%% singly"
     % (round(min(allr)), round(max(allr))),
     "abstract single-parameter span")
# The same span is restated in the discussion; both must agree.
says("consistent with a %d%% reduction and with a %d%% one."
     % (round(min(allr)), round(max(allr))),
     "discussion single-parameter span")

# --------------------------------------------------- global sensitivity
print("\n== global sensitivity ==")
gsa = io.open(os.path.join(OUT, "gsa_summary.txt"), encoding="utf-8",
              errors="replace").read()
m = re.search(r"n_established .*?:\s+(\d+) \(", gsa)
n_est = int(m.group(1))
m = re.search(r"excluded \(never established\):\s+(\d+)", gsa)
n_exc = int(m.group(1))
says("established on the placebo arm in %d of %d sampled parameter sets"
     % (n_est, n_est + n_exc), "establishment count")
says("undefined for the other %d" % n_exc, "excluded count")
m = re.search(r"mortality \[ALL designs.*?median=([\d.]+)%\s+IQR=\[([\d.]+), ([\d.]+)\]",
              gsa)
says("median of %s (interquartile range %s to %s) across all"
     % tuple(pc(num(g)) for g in m.groups()), "placebo mortality all")
m = re.search(r"mortality \[ESTABLISHING.*?median=([\d.]+)%\s+IQR=\[([\d.]+), ([\d.]+)\]",
              gsa)
says("%s (%s to %s) across the %d"
     % tuple(list(pc(num(g)) for g in m.groups()) + [n_est]),
     "placebo mortality subset")

prcc = {(r["outcome"], r["parameter"]): num(r["prcc"]) for r in rd("gsa_prcc.csv")
        if "prcc" in r and r["prcc"] not in ("", "NA")}
out_rrr = [k for k in prcc if "RRR" in k[0]]
oc = out_rrr[0][0] if out_rrr else None
if oc:
    says("viral production (−%.2f), infectivity (−%.2f) and clearance (+%.2f)"
         % (abs(prcc[(oc, "p")]), abs(prcc[(oc, "beta")]), prcc[(oc, "c")]),
         "RRR drivers")
    # The previous check asserted the phrase "survived adjustment at -0.03"
    # and a magnitude only, so it passed while the text claimed significance
    # for a parameter whose adjusted p is 0.55. Test the adjusted p as well.
    padj = {(r["outcome"], r["parameter"]): num(r["p_adj"])
            for r in rd("gsa_prcc.csv")
            if r.get("p_adj") not in (None, "", "NA")}
    # The eight drug parameters the design samples. EC50_F is the interferon
    # half-maximal constant, not a drug parameter, and does not belong here:
    # listing it would let the text name an interferon constant as a drug one.
    DRUG = ("Emax_RBV", "EC50_RBV", "CL_RBV", "Emax_FAV", "EC50_FAV", "psi",
            "k_form", "k_elim_RTP")
    PD = ("Emax_RBV", "EC50_RBV", "Emax_FAV", "EC50_FAV", "psi")
    missing = [d for d in DRUG if (oc, d) not in prcc or (oc, d) not in padj]
    if missing:
        fails.append("drug parameters present in the design")
        print("  FAIL  %-46s not in gsa_prcc.csv: %s"
              % ("drug parameters present in the design", ", ".join(missing)))
    says("the eight drug parameters sampled", "number of drug parameters")
    assert len(DRUG) == 8
    surviving = [d for d in DRUG
                 if (oc, d) in padj and padj[(oc, d)] < 0.05]
    if surviving:
        fails.append("no PD parameter survives adjustment")
        print("  FAIL  %-46s significant after adjustment: %s"
              % ("no PD parameter survives adjustment", ", ".join(surviving)))
    else:
        print("  ok    %-46s none of %d has adjusted p < 0.05"
              % ("no PD parameter survives adjustment", len(DRUG)))
    says("none of which survived adjustment", "no PD significance claimed")
    # Which parameter is largest is read from the data, not assumed, so the
    # sentence fails if another drug parameter overtakes the one it names.
    top = max(DRUG, key=lambda d: abs(prcc[(oc, d)]))
    top_pd = max(PD, key=lambda d: abs(prcc[(oc, d)]))
    if top != "k_elim_RTP" or top_pd != "EC50_FAV":
        fails.append("largest drug and pharmacodynamic coefficients")
        print("  FAIL  %-46s largest drug %s, largest PD %s"
              % ("largest drug and pharmacodynamic coefficients", top, top_pd))
    else:
        print("  ok    %-46s %s and %s"
              % ("largest drug and pharmacodynamic coefficients", top, top_pd))
    says("elimination rate of the active favipiravir metabolite at +%.2f "
         "(adjusted *p* = %.2f)"
         % (prcc[(oc, "k_elim_RTP")], padj[(oc, "k_elim_RTP")]),
         "largest drug coefficient")
    says("favipiravir half-maximal concentration at −%.2f (adjusted *p* = %.2f)"
         % (abs(prcc[(oc, "EC50_FAV")]), padj[(oc, "EC50_FAV")]),
         "largest PD coefficient")
    says("viral drive on permeability (−%.2f) and the permeability drive on "
         "renal injury (−%.2f)"
         % (abs(prcc[(oc, "k_PV")]), abs(prcc[(oc, "k_KP")])),
         "RRR drivers, permeability and renal")
    # the three viral kinetic parameters and these two are the five largest
    order = sorted((k[1] for k in prcc if k[0] == oc),
                   key=lambda d: -abs(prcc[(oc, d)]))
    if set(order[:5]) != {"p", "beta", "c", "k_PV", "k_KP"}:
        fails.append("five largest RRR drivers")
        print("  FAIL  %-46s %s" % ("five largest RRR drivers", order[:5]))
    else:
        print("  ok    %-46s %s" % ("five largest RRR drivers", ", ".join(order[:5])))

# ------------------------------------------------------------- limitations
print("\n== limitations ==")
says("It peaks near %d " % round(D["C_RBV_peak_ribavirin_day1"]),
     "ribavirin exposure peak")
says("peaking at %.1f, %.1f and %.1f rather than"
     % (D["P_peak"], D["K_peak"], D["L_peak"]), "arbitrary-unit peaks")

# ------------------------------------------------- supplementary table S3
# S3 is the one table in the package whose model column is typed rather than
# generated, because the other column is read out of the literature. Check the
# typed half against the same representative-patient record the text uses.
print("\n== supplementary table S3 ==")
SUP = io.open(os.path.join(HERE, "supplementary.md"), encoding="utf-8").read()
S3 = SUP.split("Table S3.")[1].split("Table S4.")[0]


def s3(fragment, label):
    if fragment in S3:
        print("  ok    %-46s %s" % (label, fragment[:76]))
    else:
        fails.append("S3 " + label)
        print("  FAIL  %-46s not in table S3: %s" % (label, fragment[:76]))


s3("%.0f" % D["PLT_nadir"], "platelet nadir")
s3("Day %d to %d" % (int(D["t_PLT_nadir"]), int(D["t_PLT_nadir"]) + 1),
   "platelet nadir timing")
s3("$%.2f \\times 10^{7}$ copies" % (D["V_peak"] / 1e7), "peak viraemia")
s3(pc(D["mortality_pct"]), "placebo mortality")
s3(pc(D["dialysis_pct"]), "dialysis requirement")
s3("%.1f g dl" % D["Hgb_drop_ribavirin_day1"], "haemoglobin decline")
s3("%.1f copies ml$^{-1}$ remaining at day 21"
   % D["V_day21"], "viraemia at day 21")
s3("falling below $10^{4}$ on day %.1f" % D["t_V_below_1e4"],
   "viraemia below threshold")
s3("| Day %.1f |" % D["t_CD8_E_peak"], "CD8 peak timing")

# The Discussion states the same two comparisons, so check them there too.
says("falls on day %.1f" % D["t_PLT_nadir"], "nadir timing in discussion")

# The supplement's horizon note quotes both placebo figures in its own words,
# which no check reached before 2026-12-09.
print("\n== supplementary prose ==")
_sup_horizon = ("at %s mortality at 21 days and %s at 42 days"
                % (pc(D["mortality_pct"]), pc(_h42)))
if _sup_horizon in SUP:
    print("  ok    %-46s %s" % ("horizon, supplement", _sup_horizon[:76]))
else:
    fails.append("horizon, supplement")
    print("  FAIL  %-46s not in the supplement: %s"
          % ("horizon, supplement", _sup_horizon[:76]))

print("\n== summary ==")
if fails:
    print("  %d of the checks above failed" % len(fails))
    for f in fails:
        print("    - %s" % f)
else:
    print("  every number quoted in the text matches the data")
sys.exit(1 if fails else 0)
