"""Generate synthetic microbiology culture reports with gold-standard labels.

Distributions (report types, specimen sources, positivity, organisms, number of
isolates, susceptibility results, MIC strings) and the canned lab comments come
from data/profile/demo_profile.json, built from the MIMIC-IV demo by
build_profile.py. The four report layouts, quantity bins, call-back text,
correction text and resistance-marker comments are authored here (see README).

Every labeled value records the character span of the text it came from, so
extractors can be scored on evidence as well as values.

Usage:
    # development set: oversampled positives
    python scripts/generate_reports.py data/profile/demo_profile.json data/synthetic --n 1000 --seed 42
    # prevalence-matched test set: the demo's real culture mix and positivity
    python scripts/generate_reports.py data/profile/demo_profile.json data/synthetic_prevalence_test --n 1000 --seed 4242 --mode prevalence
"""

import argparse
import json
import random
from datetime import datetime, timedelta
from pathlib import Path

# ---------------------------------------------------------------- vocabularies

# Canonical organism names for labels. Anything not listed is title-cased.
CANONICAL = {
    "ESCHERICHIA COLI": "Escherichia coli",
    "STAPH AUREUS COAG +": "Staphylococcus aureus",
    "KLEBSIELLA PNEUMONIAE": "Klebsiella pneumoniae",
    "KLEBSIELLA OXYTOCA": "Klebsiella oxytoca",
    "PSEUDOMONAS AERUGINOSA": "Pseudomonas aeruginosa",
    "ENTEROCOCCUS SP.": "Enterococcus species",
    "ENTEROCOCCUS FAECALIS": "Enterococcus faecalis",
    "ENTEROCOCCUS FAECIUM": "Enterococcus faecium",
    "PROTEUS MIRABILIS": "Proteus mirabilis",
    "STAPHYLOCOCCUS, COAGULASE NEGATIVE": "Coagulase-negative Staphylococcus",
    "VIRIDANS STREPTOCOCCI": "Viridans group streptococci",
    "STREPTOCOCCUS ANGINOSUS (MILLERI) GROUP": "Streptococcus anginosus group",
    "CITROBACTER FREUNDII COMPLEX": "Citrobacter freundii complex",
    "ACINETOBACTER BAUMANNII COMPLEX": "Acinetobacter baumannii complex",
    "STENOTROPHOMONAS MALTOPHILIA": "Stenotrophomonas maltophilia",
    "BETA STREPTOCOCCUS GROUP B": "Streptococcus agalactiae (group B)",
    "BETA STREPTOCOCCUS GROUP G": "Beta-hemolytic Streptococcus group G",
    "YEAST": "Yeast",
    "CANDIDA ALBICANS": "Candida albicans",
    "CANDIDA ALBICANS, PRESUMPTIVE IDENTIFICATION": "Candida albicans",
    "CORYNEBACTERIUM SPECIES (DIPHTHEROIDS)": "Corynebacterium species",
}

# Abbreviated surface forms seen in real reports (noise injection).
ABBREVIATIONS = {
    "ESCHERICHIA COLI": ["E. COLI", "E.coli"],
    "STAPH AUREUS COAG +": ["S. AUREUS", "STAPHYLOCOCCUS AUREUS", "Staph aureus"],
    "KLEBSIELLA PNEUMONIAE": ["K. PNEUMONIAE", "K.pneumoniae"],
    "PSEUDOMONAS AERUGINOSA": ["P. AERUGINOSA", "P.aeruginosa"],
    "PROTEUS MIRABILIS": ["P. MIRABILIS"],
    "STAPHYLOCOCCUS, COAGULASE NEGATIVE": ["CoNS", "COAG NEG STAPH"],
    "ENTEROCOCCUS SP.": ["ENTEROCOCCUS"],
}

# Gram reaction and morphology, for gram stains and preliminary reports.
MORPHOLOGY = {
    "gnr": ("GRAM NEGATIVE ROD(S).", "Gram-negative rods"),
    "gpc_clusters": ("GRAM POSITIVE COCCI. IN PAIRS AND CLUSTERS.", "Gram-positive cocci in clusters"),
    "gpc_chains": ("GRAM POSITIVE COCCI IN CHAINS.", "Gram-positive cocci in chains"),
    "yeast": ("BUDDING YEAST.", "Yeast"),
}
GRAM_GROUP = {
    "ESCHERICHIA COLI": "gnr", "KLEBSIELLA PNEUMONIAE": "gnr", "KLEBSIELLA OXYTOCA": "gnr",
    "PSEUDOMONAS AERUGINOSA": "gnr", "PROTEUS MIRABILIS": "gnr", "CITROBACTER FREUNDII COMPLEX": "gnr",
    "ACINETOBACTER BAUMANNII COMPLEX": "gnr", "STENOTROPHOMONAS MALTOPHILIA": "gnr",
    "ENTEROBACTER CLOACAE COMPLEX": "gnr", "SERRATIA MARCESCENS": "gnr", "MORGANELLA MORGANII": "gnr",
    "STAPH AUREUS COAG +": "gpc_clusters", "STAPHYLOCOCCUS, COAGULASE NEGATIVE": "gpc_clusters",
    "VIRIDANS STREPTOCOCCI": "gpc_chains", "STREPTOCOCCUS ANGINOSUS (MILLERI) GROUP": "gpc_chains",
    "ENTEROCOCCUS SP.": "gpc_chains", "ENTEROCOCCUS FAECALIS": "gpc_chains", "ENTEROCOCCUS FAECIUM": "gpc_chains",
    "BETA STREPTOCOCCUS GROUP B": "gpc_chains", "BETA STREPTOCOCCUS GROUP G": "gpc_chains",
    "YEAST": "yeast", "CANDIDA ALBICANS": "yeast", "CANDIDA ALBICANS, PRESUMPTIVE IDENTIFICATION": "yeast",
}
ENTEROBACTERALES = {"ESCHERICHIA COLI", "KLEBSIELLA PNEUMONIAE", "KLEBSIELLA OXYTOCA", "PROTEUS MIRABILIS",
                    "PROTEUS VULGARIS GROUP", "CITROBACTER FREUNDII COMPLEX", "ENTEROBACTER CLOACAE COMPLEX",
                    "SERRATIA MARCESCENS", "MORGANELLA MORGANII", "PROVIDENCIA STUARTII"}
ENTEROCOCCI = {"ENTEROCOCCUS SP.", "ENTEROCOCCUS FAECALIS", "ENTEROCOCCUS FAECIUM"}

# Quantity bins (authored; the demo's quantity column is empty).
URINE_QTY = [(">100,000 ORGANISMS/ML.", ">=100K"), ("10,000-100,000 ORGANISMS/ML.", "10K-100K"),
             ("<10,000 organisms/ml.", "<10K"), (">100,000 CFU/mL", ">=100K"), ("50,000-100,000 CFU/mL", "10K-100K")]
URINE_QTY_W = [45, 25, 8, 15, 7]
SEMIQUANT = [("RARE GROWTH", "rare"), ("SPARSE GROWTH", "sparse"), ("MODERATE GROWTH", "moderate"), ("HEAVY GROWTH", "heavy")]
SEMIQUANT_W = [15, 30, 35, 20]

# Report mix and minimum positivity for the development set (authored). The demo
# is 47% blood cultures, 95% of them negative, so positives are oversampled there.
# The prevalence-matched test set (--mode prevalence) uses the demo's own mix and
# positivity instead.
TYPE_WEIGHTS = {"urine": 30, "blood": 25, "respiratory": 15, "wound": 10, "fluid": 7, "tissue": 5, "mrsa_screen": 8}
POSITIVE_FLOOR = 0.40

CALLERS = ["RN A. LEE", "RN M. OKAFOR", "DR. K. PATEL", "RN S. NGUYEN", "DR. J. MORALES", "RN T. HANSEN"]
UNITS = ["5 WEST", "MICU", "SICU", "ED", "4 NORTH", "CCU"]

ESBL_ORGS = {"ESCHERICHIA COLI", "KLEBSIELLA PNEUMONIAE", "KLEBSIELLA OXYTOCA", "PROTEUS MIRABILIS"}
ESBL_RATE_IF_CEPH_R = 0.7   # the rest are 3rd-gen cephalosporin R without ESBL (e.g. AmpC)
CRE_RATE = 0.04             # authored: the demo has no carbapenem-resistant Enterobacterales
CARBAPENEMS = ("MEROPENEM", "IMIPENEM", "ERTAPENEM")
CEPHALOSPORINS = ("CEFAZOLIN", "CEFUROXIME", "CEFTRIAXONE", "CEFOTAXIME", "CEFTAZIDIME", "CEFEPIME")
STATED_COMMENT_RATE = 0.5   # share of MRSA, VRE and CRE isolates whose report names the marker

MARKER_COMMENTS = {
    "MRSA": ["METHICILLIN RESISTANT STAPH AUREUS (MRSA).",
             "Oxacillin RESISTANT Staphylococci MUST be reported as also RESISTANT to other penicillins, "
             "cephalosporins, carbacephems, carbapenems, and beta-lactamase inhibitor combinations. "
             "This isolate is MRSA."],
    "VRE": ["VANCOMYCIN RESISTANT ENTEROCOCCUS (VRE).",
            "VRE isolated. Contact precautions per infection prevention policy."],
    "ESBL": ["This isolate is an extended-spectrum beta-lactamase (ESBL) producer. Resistant to all "
             "penicillins, cephalosporins and aztreonam.",
             "ESBL PRODUCER. Contact precautions per infection prevention policy."],
    "CRE": ["CARBAPENEM-RESISTANT ENTEROBACTERALES (CRE). Infection prevention notified.",
            "Isolate meets the definition of CRE. Sent for carbapenemase testing."],
}
BLOOD_CONTAMINANT = ("Coagulase-negative staphylococci isolated from 1 of 2 sets. "
                     "Possible skin contaminant; clinical correlation required.")
PRELIM_NEG = {"blood": "NO GROWTH TO DATE. Culture will be held for 5 days.",
              "default": "NO GROWTH TO DATE at 24 hours. Culture continuing."}
REJECTED_CULTURE = "CULTURE NOT PERFORMED. Specimen rejected due to poor quality (see gram stain)."

# Four report layouts (authored), so extraction is not tested on one template.
# status: how each result status is printed. wrap: wrap free text at this width.
LAYOUTS = {
    "standard": {
        "status": {"Final": "FINAL", "Preliminary": "PRELIMINARY", "Corrected": "CORRECTED"},
        "gram": "GRAM STAIN:", "culture": "CULTURE:", "susc": "SUSCEPTIBILITY (MIC, mcg/mL): ISOLATE #{n} {name}",
        "comment": "COMMENT: ", "susc_style": "table", "wrap": None,
        "pending": "IDENTIFICATION AND SUSCEPTIBILITY TO FOLLOW.",
        "corrected": "***CORRECTED REPORT*** PREVIOUSLY REPORTED AS {wrong}. ISOLATE #1 CORRECTLY IDENTIFIED AS SHOWN ABOVE.",
    },
    "compact": {
        "status": {"Final": "Final", "Preliminary": "Prelim", "Corrected": "Corrected"},
        "gram": "Gram stain:", "culture": "Culture result:", "susc": "Sensitivities ({name}):",
        "comment": "Note: ", "susc_style": "inline", "wrap": 100,
        "pending": "ID/AST to follow.",
        "corrected": "Corrected result - previously reported as {wrong}. Current identification is correct.",
    },
    "comma": {
        "status": {"Final": "F", "Preliminary": "P", "Corrected": "C"},
        "gram": "SMEAR:", "culture": "CX:", "susc": "AST #{n} {name}:",
        "comment": "CMT: ", "susc_style": "comma", "wrap": 78,
        "pending": "ID TO FOLLOW.",
        "corrected": "CORR: PREV RPT {wrong}. ISOLATE #1 ID CORRECTED.",
    },
    "reference_lab": {
        "status": {"Final": "FINAL", "Preliminary": "PRELIMINARY", "Corrected": "AMENDED"},
        "gram": "DIRECT GRAM STAIN", "culture": "CULTURE FINDINGS", "susc": "ANTIMICROBIAL SUSCEPTIBILITY - ORGANISM {n}: {name}",
        "comment": "Laboratory comment: ", "susc_style": "table", "wrap": 64,
        "pending": "Identification and susceptibility testing in progress.",
        "corrected": "AMENDED REPORT: Organism 1 was previously reported as {wrong}. The identification above replaces it.",
    },
}

# ------------------------------------------------------------------ helpers

class Report:
    """Builds report text while recording character spans for labels."""

    def __init__(self, wrap=None):
        self.parts, self.pos, self.col, self.wrap = [], 0, 0, wrap

    def add(self, text):
        start = self.pos
        self.parts.append(text)
        self.pos += len(text)
        nl = text.rfind("\n")
        self.col = len(text) - nl - 1 if nl >= 0 else self.col + len(text)
        return [start, self.pos]

    def line(self, text=""):
        self.add(text + "\n")

    def add_text(self, text, indent="  "):
        """Add free text, wrapped at the layout's width. Returns the span of the text
        itself (a wrapped span includes its line breaks and indentation)."""
        if self.col == 0:
            self.add(indent)
        if not self.wrap:
            return self.add(text)
        start = None
        for k, word in enumerate(text.split(" ")):
            if k and self.col + 1 + len(word) > self.wrap:
                self.add("\n" + indent)
            elif k:
                self.add(" ")
            span = self.add(word)
            start = span[0] if start is None else start
        return [start, self.pos]

    def text(self):
        return "".join(self.parts)


def classify_no_isolate(phrase):
    """Label for a culture with no reported isolate, set by what the phrase says
    (the demo mixes these phrases in one pool). Returns (growth, contamination_flag)."""
    p = phrase.upper()
    if "CANCELLED" in p or "NOT PERFORMED" in p:
        return "Not performed", False
    if "CONTAMINATION" in p:
        return "Contaminated", True
    if ">=3" in p.replace(" ", ""):
        return "Mixed flora", False
    if "COMMENSAL RESPIRATORY FLORA" in p and "ABSENT" not in p:
        return "Normal flora only", False
    if "<10,000" in p.replace(" ", "") or "NO SIGNIFICANT GROWTH" in p:
        return "Below threshold", False
    return "No growth", False


def is_rejection(phrase):
    return "upper respiratory secretions" in phrase


def is_sputum_screen(phrase):
    return "epithelial cells/100X field" in phrase


def pick_gram_stain(rng, profile, rtype, spec, orgs):
    """Gram stain text that fits the specimen.

    Sputum-quality screens (PMNs and epithelial cells per 100X field) appear only on
    respiratory specimens, and a rejection only on expectorated sputum. Cytospin
    comments apply to sterile fluids only.
    """
    pool = {}
    for p, n in profile["gram_stain_phrases"].items():
        if is_rejection(p) and spec != "SPUTUM":
            continue
        if is_sputum_screen(p) and rtype != "respiratory":
            continue
        if "cytospin" in p and rtype != "fluid":
            continue
        pool[p] = n
    groups = {GRAM_GROUP.get(o) for o in orgs}
    matching = [p for p in pool for k in groups
                if k and MORPHOLOGY[k][0].split(".")[0] in p and not is_rejection(p)]
    if matching and rng.random() < 0.6:  # smear agrees with what grew
        return rng.choice(matching)
    return wchoice(rng, pool)


def wchoice(rng, d):
    keys = list(d)
    return rng.choices(keys, weights=[d[k] for k in keys])[0]


def canonical(org):
    return CANONICAL.get(org, org.title())


def surface(rng, org, noisy):
    if noisy and org in ABBREVIATIONS and rng.random() < 0.6:
        return rng.choice(ABBREVIATIONS[org])
    return org


def sample_sir(rng, profile, org, drug):
    stats = profile["antibiogram"][org][drug]
    interp = wchoice(rng, stats["SIR"])
    return interp, mic_for(rng, profile, org, drug, interp)


def mic_for(rng, profile, org, drug, interp):
    mics = profile["antibiogram"].get(org, {}).get(drug, {}).get("mic", {}).get(interp)
    if not mics:  # borrow from any organism with that drug and interpretation
        pool = [m for o in profile["antibiogram"].values() for x, s in o.items() if x == drug
                for m in s.get("mic", {}).get(interp, [])]
        mics = pool
    return rng.choice(mics) if mics else None


# --------------------------------------------------------------- generation

def make_isolates(rng, profile, rtype, n):
    orgs = dict(profile["report_types"][rtype]["organisms"])
    chosen = []
    for _ in range(n):
        if not orgs:
            break
        org = wchoice(rng, orgs)
        orgs.pop(org)
        chosen.append(org)
    return chosen


def antibiogram(rng, profile, org, rtype):
    """Pick a susceptibility panel, then the resistance phenotype it shows.

    Returns the panel and {marker: how it is shown}. MRSA, VRE and CRE can be
    shown by a comment ("stated") or only by a resistant row ("inferred"). ESBL is
    always stated, by a comment or a confirmation row, because 3rd-generation
    cephalosporin resistance alone does not prove ESBL (AmpC producers are resistant too).
    """
    drugs = dict(profile["antibiogram"].get(org, {}))
    if rtype != "urine":
        drugs.pop("NITROFURANTOIN", None)  # reported on urine isolates only
    if not drugs:
        return [], {}
    panel = {d: sample_sir(rng, profile, org, d) for d in drugs}
    panel = {d: v for d, v in panel.items() if v[1] is not None}  # no MIC ever observed: leave the drug out
    markers = {}

    def force_r(*names):
        for d in names:
            if d in panel:
                mic = mic_for(rng, profile, org, d, "R")
                if mic is None:
                    panel.pop(d)
                else:
                    panel[d] = ("R", mic)

    def stated_or_inferred():
        return "comment" if rng.random() < STATED_COMMENT_RATE else "row"

    if org == "STAPH AUREUS COAG +" and panel.get("OXACILLIN", ("S",))[0] == "R":
        force_r("OXACILLIN", "CEFAZOLIN")
        markers["MRSA"] = stated_or_inferred()
    if org in ENTEROCOCCI and panel.get("VANCOMYCIN", ("S",))[0] == "R":
        markers["VRE"] = stated_or_inferred()
    if org in ESBL_ORGS and panel.get("CEFTRIAXONE", ("S",))[0] == "R" and rng.random() < ESBL_RATE_IF_CEPH_R:
        # ESBL producers are reported resistant to all penicillins and cephalosporins,
        # which is what the ESBL comments say.
        force_r("AMPICILLIN", *CEPHALOSPORINS)
        markers["ESBL"] = rng.choice(["comment", "confirmation"])
    if org in ENTEROBACTERALES:
        if rng.random() < CRE_RATE:
            force_r("MEROPENEM", "CEFTRIAXONE", "CEFTAZIDIME", "CEFEPIME", "PIPERACILLIN/TAZO")
        if any(panel.get(c, ("S",))[0] == "R" for c in CARBAPENEMS):
            markers["CRE"] = stated_or_inferred()
    rows = [{"antibiotic": d, "mic": m, "interpretation": i} for d, (i, m) in sorted(panel.items())]
    return rows, markers


def report_delay(rng, rtype, status, positive, ttp_hours):
    """Time from collection to this report.

    Blood: a final negative is reported at 5 days; a positive is reported after it
    flags (preliminary 1.5-3 hours after it flags, after the call, final 1-3 days later with ID and
    susceptibilities). Other cultures: preliminary at ~1 day, final at 1-3 days
    (tissue and sterile fluids up to 4 days).
    """
    m = rng.randint(0, 59)
    if rtype == "blood":
        if not positive:
            return timedelta(days=5, minutes=rng.randint(0, 180)) if status != "Preliminary" \
                else timedelta(hours=rng.randint(20, 48), minutes=m)
        if status == "Preliminary":
            return timedelta(hours=ttp_hours, minutes=rng.randint(95, 180))  # after the call
        return timedelta(hours=ttp_hours + rng.randint(24, 72), minutes=m)
    if status == "Preliminary":
        return timedelta(hours=rng.randint(16, 30), minutes=m)
    longest = 96 if rtype in ("tissue", "fluid") else 72
    return timedelta(hours=rng.randint(20, longest), minutes=m)


def write_header(r, layout, status_text, spec, test, acc, collected, reported, ev):
    if layout == "standard":
        r.line("MICROBIOLOGY REPORT")
        r.add(f"Accession: {acc}    Status: ")
        ev["result_status"] = r.add(status_text)
        r.line()
        r.add("Specimen: ")
        ev["specimen_type"] = r.add(spec)
        r.line(f"    Test: {test}")
        r.line(f"Collected: {collected:%m/%d/%Y %H:%M}    Reported: {reported:%m/%d/%Y %H:%M}")
    elif layout == "compact":
        r.add(f"MICRO CULTURE RESULT | Acc# {acc.replace('-', '')} | Report status: ")
        ev["result_status"] = r.add(status_text)
        r.line()
        r.add("Source: ")
        ev["specimen_type"] = r.add(spec.title())
        r.line(f" | Procedure: {test.capitalize()}")
        r.line(f"Coll {collected:%m/%d/%y %H%M}  Rptd {reported:%m/%d/%y %H%M}")
    elif layout == "comma":
        r.add(f"MICROBIOLOGY RESULT  ACC {acc}  STATUS ")
        ev["result_status"] = r.add(status_text)
        r.line()
        r.add("SPEC ")
        ev["specimen_type"] = r.add(spec)
        r.line(f"  ORDER {test}  COLL {collected:%Y-%m-%d %H:%M}  RPT {reported:%Y-%m-%d %H:%M}")
    else:  # reference_lab
        r.line("REFERENCE LABORATORY REPORT - MICROBIOLOGY")
        r.line("Performed at: Regional Reference Laboratory")
        r.line(f"Patient specimen ID: {acc}")
        r.add("Specimen source: ")
        ev["specimen_type"] = r.add(spec)
        r.line()
        r.line(f"Test ordered: {test}")
        r.line(f"Date collected: {collected:%B %d, %Y}    Date reported: {reported:%B %d, %Y}")
        r.add("Result status: ")
        ev["result_status"] = r.add(status_text)
        r.line()
    r.line()


def write_isolate(r, layout, i, name_or_morph, q):
    """One isolate line. Returns (span of the name or morphology, span of quantity)."""
    qspan = None
    if layout == "standard":
        r.add(f"  {i + 1}. ")
        if q:
            qspan = r.add(q)
            r.add(" ")
        nspan = r.add(name_or_morph)
        r.line("" if name_or_morph.endswith(".") else ".")
    elif layout == "compact":
        r.add("  ")
        nspan = r.add(name_or_morph)
        if q:
            r.add(" - ")
            qspan = r.add(q)
        r.line()
    elif layout == "comma":
        r.add(f"  #{i + 1} ")
        nspan = r.add(name_or_morph)
        if q:
            r.add(", ")
            qspan = r.add(q)
        r.line()
    else:  # reference_lab
        r.add(f"  Organism {i + 1}: ")
        nspan = r.add(name_or_morph)
        r.line()
        if q:
            r.add("    Quantity: ")
            qspan = r.add(q)
            r.line()
    return nspan, qspan


def write_susceptibility(r, layout, L, n, name, panel, rng):
    """Write one isolate's susceptibilities. Returns {antibiotic: span of its row}."""
    spans = {}
    r.line()
    r.line(L["susc"].format(n=n, name=name))
    style = L["susc_style"]
    if style == "table":
        for row in panel:
            r.add("  ")
            spans[row["antibiotic"]] = r.add(f"{row['antibiotic']:<22}{row['mic']:>8}   {row['interpretation']}")
            r.line()
    elif style == "inline":
        words = {"S": "S", "I": "I", "R": "R"}
        for row in panel:
            r.add("  ")
            spans[row["antibiotic"]] = r.add(f"{row['antibiotic'].title()}: {words[row['interpretation']]} (MIC {row['mic']})")
            r.line()
    else:  # comma list, wrapped
        r.add("  ")
        for k, row in enumerate(panel):
            piece = f"{row['antibiotic']} {row['interpretation']}({row['mic']})"
            if k:
                r.add(",")
                if r.col + 1 + len(piece) > L["wrap"]:
                    r.add("\n  ")
                else:
                    r.add(" ")
            spans[row["antibiotic"]] = r.add(piece)
        r.line()
    return spans


def write_confirmation_row(r, layout, L):
    r.add("  ")
    if L["susc_style"] == "table":
        span = r.add(f"{'ESBL CONFIRMATION':<22}{'POS':>8}")
    elif L["susc_style"] == "inline":
        span = r.add("ESBL confirmation test: Positive")
    else:
        span = r.add("ESBL CONFIRM POS")
    r.line()
    return span


def critical_call_text(layout, who, unit, t, read_back):
    if layout == "standard":
        return f"CRITICAL VALUE: Positive blood culture called to {who} ({unit}) at {t}" + (", read back verified." if read_back else ".")
    if layout == "compact":
        return f"Critical result: called to {who}, {unit}, {t}" + ("; read-back done." if read_back else ".")
    if layout == "comma":
        return f"CRIT: POS BC CALLED {who} {unit} {t.replace(':', '')}" + (" RB" if read_back else "")
    return (f"Critical result notification: spoke with {who} ({unit}) at {t}. "
            + ("Read-back confirmed." if read_back else "Read-back not documented."))


def generate_one(rng, profile, idx, start_date, mode="dev"):
    if mode == "prevalence":
        rtype = wchoice(rng, {k: v["n_specimens"] for k, v in profile["report_types"].items()})
        rp = profile["report_types"][rtype]
        positive = rng.random() < rp["positive_rate"]
    else:
        rtype = wchoice(rng, TYPE_WEIGHTS)
        rp = profile["report_types"][rtype]
        floor = 0.25 if rtype == "mrsa_screen" else POSITIVE_FLOOR
        positive = rng.random() < max(rp["positive_rate"], floor)
    layout = rng.choice(list(LAYOUTS))
    L = LAYOUTS[layout]
    noisy = rng.random() < 0.35
    tags = ["abbreviation"] if noisy else []
    n_iso = int(wchoice(rng, rp["isolates_per_positive"])) if positive else 0
    orgs = make_isolates(rng, profile, rtype, n_iso) if positive else []
    spec = wchoice(rng, rp["spec_type_desc"])

    # Gram stain (direct specimens). Decided before the header, because a rejected
    # sputum means no culture result at all.
    gram = None
    if rtype in ("respiratory", "wound", "tissue", "fluid") and rng.random() < 0.6:
        gram = pick_gram_stain(rng, profile, rtype, spec, orgs)
    rejected = gram is not None and is_rejection(gram)
    if rejected:
        positive, orgs = False, []

    # Status. A rejection is a final result.
    status = "Final"
    if not rejected and rng.random() < 0.2:
        status = "Preliminary"
    elif not rejected and positive and rtype != "mrsa_screen" and rng.random() < 0.12:
        status = "Corrected"

    prefix_id = "PRV" if mode == "prevalence" else "SYN"
    labels = {"report_id": f"{prefix_id}-{idx:05d}", "layout": layout, "report_type": rtype,
              "specimen_type": spec, "result_status": status, "growth": None, "contamination_flag": False,
              "isolates": [], "gram_stain": None, "critical_call": None, "evidence": {}}
    ev = labels["evidence"]
    r = Report(L["wrap"])

    collected = start_date + timedelta(minutes=rng.randint(0, 365 * 24 * 60))
    # Times to positivity and report times (authored; minutes vary).
    ttp_hours = rng.randint(9, 40)
    reported = collected + report_delay(rng, rtype, status, positive and not rejected, ttp_hours)
    test = {"urine": "URINE CULTURE", "blood": "BLOOD CULTURE, ROUTINE", "respiratory": "RESPIRATORY CULTURE",
            "wound": "WOUND CULTURE", "tissue": "TISSUE CULTURE", "fluid": "FLUID CULTURE",
            "mrsa_screen": "MRSA SCREEN"}[rtype]
    acc = f"M{collected:%y}-{rng.randint(10000, 99999)}"
    write_header(r, layout, L["status"][status], spec, test, acc, collected, reported, ev)

    if gram:
        r.line(L["gram"])
        ev["gram_stain"] = r.add_text(gram)
        r.line()
        r.line()
        labels["gram_stain"] = {"text": gram}

    r.line(L["culture"])
    if rejected:
        tags.append("rejected_specimen")
        labels["growth"] = "Not performed"
        ev["growth"] = r.add_text(REJECTED_CULTURE)
        r.line()
        return finish(r, labels, tags)

    if rtype == "mrsa_screen":
        if positive:
            labels["growth"] = "Growth"
            span = r.add_text("POSITIVE FOR METHICILLIN RESISTANT STAPH AUREUS.")
            r.line()
            labels["isolates"].append({"organism": "Staphylococcus aureus", "morphology": None,
                                       "identification_pending": False, "quantity_text": None, "quantity_bucket": None,
                                       "resistance_markers": [{"marker": "MRSA", "source": "stated"}],
                                       "susceptibilities": []})
            ev["isolates[0].organism"] = ev["isolates[0].resistance_markers.MRSA"] = ev["growth"] = span
        else:
            labels["growth"] = "No growth"
            ev["growth"] = r.add_text("No MRSA isolated.")
            r.line()
            tags.append("negation")
        return finish(r, labels, tags)

    if not positive:
        if status == "Preliminary":
            phrase = PRELIM_NEG["blood" if rtype == "blood" else "default"]
        elif rtype == "urine" and rng.random() < 0.35:
            phrase = wchoice(rng, rp["positive_comments"])  # contamination comments
        else:
            phrase = wchoice(rng, rp["negative_comments"]) if rp["negative_comments"] else "NO GROWTH."
        ev["growth"] = r.add_text(phrase)
        r.line()
        labels["growth"], labels["contamination_flag"] = classify_no_isolate(phrase)
        if labels["contamination_flag"]:
            ev["contamination_flag"] = ev["growth"]
            tags.append("contamination")
        if labels["growth"] == "Not performed":
            tags.append("cancelled")
        if labels["growth"] in ("Mixed flora", "Below threshold"):
            tags.append(labels["growth"].lower().replace(" ", "_"))
        return finish(r, labels, tags)

    # Positive culture
    labels["growth"] = "Growth"
    pending = status == "Preliminary" and rng.random() < 0.6
    if pending:
        tags.append("id_pending")
    blood_contaminant = (rtype == "blood" and orgs[0] == "STAPHYLOCOCCUS, COAGULASE NEGATIVE"
                         and len(orgs) == 1 and not pending and rng.random() < 0.7)
    if rtype == "blood":
        sets = "1 of 2" if blood_contaminant else rng.choice(["1 of 2", "2 of 2", "2 of 2", "1 of 1"])
        r.add_text(f"Positive in {sets} sets. Time to positivity {ttp_hours} hours.")
        r.line()

    susc_blocks = []
    for i, org in enumerate(orgs):
        group = GRAM_GROUP.get(org)
        iso = {"organism": None, "morphology": MORPHOLOGY[group][1] if group else None,
               "identification_pending": False, "quantity_text": None, "quantity_bucket": None,
               "resistance_markers": [], "susceptibilities": []}
        key = f"isolates[{i}]"
        if rtype == "urine":
            q, bucket = rng.choices(URINE_QTY, weights=URINE_QTY_W)[0]
        elif rtype == "blood":
            q, bucket = None, None
        else:
            q, bucket = rng.choices(SEMIQUANT, weights=SEMIQUANT_W)[0]
        if q:
            iso["quantity_text"], iso["quantity_bucket"] = q, bucket
        if pending and group:
            morph = MORPHOLOGY[group][0] if layout == "standard" else MORPHOLOGY[group][0].rstrip(".")
            nspan, qspan = write_isolate(r, layout, i, morph, q)
            ev[f"{key}.morphology"] = nspan
            r.add_text(L["pending"], indent="    ")
            r.line()
            iso["identification_pending"] = True
        else:
            name = surface(rng, org, noisy)
            nspan, qspan = write_isolate(r, layout, i, name, q)
            ev[f"{key}.organism"] = nspan
            iso["organism"] = canonical(org)
            if blood_contaminant:
                ev["contamination_flag"] = r.add_text(BLOOD_CONTAMINANT, indent="    ")
                r.line()
                labels["contamination_flag"] = True
                tags.append("contamination")
            elif status != "Preliminary":
                panel, markers = antibiogram(rng, profile, org, rtype)
                iso["susceptibilities"] = panel
                if panel:
                    susc_blocks.append((i, org, name, panel, markers, iso))
        if qspan:
            ev[f"{key}.quantity"] = qspan
        labels["isolates"].append(iso)

    first = next((k for k in ev if k.startswith("isolates[0].") and not k.endswith("quantity")), None)
    if first:
        ev["growth"] = ev[first]

    # Corrected report: wrong ID first reported, then corrected.
    if status == "Corrected" and labels["isolates"] and labels["isolates"][0]["organism"]:
        wrong = rng.choice([o for o in rp["organisms"] if canonical(o) != labels["isolates"][0]["organism"]] or ["YEAST"])
        r.add_text(L["corrected"].format(wrong=wrong))
        r.line()
        tags.append("corrected")

    # Abbreviated workup / commensal flora comments seen with positives
    if rp["positive_comments"] and rtype in ("respiratory", "wound", "tissue", "fluid") and rng.random() < 0.5:
        r.add_text(wchoice(rng, rp["positive_comments"]))
        r.line()

    # Susceptibilities and resistance markers
    for i, org, name, panel, markers, iso in susc_blocks:
        row_spans = write_susceptibility(r, layout, L, i + 1, name, panel, rng)
        for marker, shown_by in sorted(markers.items()):
            evkey = f"isolates[{i}].resistance_markers.{marker}"
            if shown_by == "confirmation":
                ev[evkey] = write_confirmation_row(r, layout, L)
                source = "stated"
            elif shown_by == "comment":
                r.add("  " + L["comment"])
                ev[evkey] = r.add_text(rng.choice(MARKER_COMMENTS[marker]), indent="  ")
                r.line()
                source = "stated"
            else:  # only a resistant row shows it
                drug = {"MRSA": "OXACILLIN", "VRE": "VANCOMYCIN"}.get(marker) or next(
                    c for c in CARBAPENEMS if c in row_spans and iso_row_r(panel, c))
                ev[evkey] = row_spans[drug]
                source = "inferred"
                tags.append("inferred_marker")
            iso["resistance_markers"].append({"marker": marker, "source": source})
        if org in ESBL_ORGS and iso_row_r(panel, "CEFTRIAXONE") and "ESBL" not in markers:
            tags.append("ceph_r_without_esbl")  # must NOT be labeled ESBL

    # Critical call for positive blood cultures
    if rtype == "blood":
        who, unit = rng.choice(CALLERS), rng.choice(UNITS)
        # Called within 15-90 minutes of the bottle flagging positive.
        t = (collected + timedelta(hours=ttp_hours, minutes=rng.randint(15, 90))).strftime("%H:%M")
        read_back = rng.random() < 0.9
        r.line()
        ev["critical_call"] = r.add_text(critical_call_text(layout, who, unit, t, read_back), indent="")
        r.line()
        labels["critical_call"] = {"recipient": who, "time": t, "read_back": read_back}

    return finish(r, labels, tags)


def iso_row_r(panel, drug):
    return any(row["antibiotic"] == drug and row["interpretation"] == "R" for row in panel)


def finish(r, labels, tags):
    text = r.text()
    labels["evidence"] = {k: {"start": s, "end": e, "text": text[s:e]} for k, (s, e) in labels["evidence"].items()}
    return {"report_id": labels["report_id"], "layout": labels["layout"], "text": text,
            "labels": labels, "tags": sorted(set(tags))}


def summarize(reports, mode, seed):
    """Type mix, positivity and layout counts for a set. Print these next to every score table."""
    n = len(reports)
    lab = [r["labels"] for r in reports]
    types = sorted({l["report_type"] for l in lab})
    summary = {"mode": mode, "seed": seed, "n_reports": n,
               "type_mix": {t: round(sum(l["report_type"] == t for l in lab) / n, 3) for t in types},
               "positivity_overall": round(sum(l["growth"] == "Growth" for l in lab) / n, 3),
               "positivity_by_type": {t: round(sum(l["growth"] == "Growth" for l in lab if l["report_type"] == t)
                                               / max(1, sum(l["report_type"] == t for l in lab)), 3) for t in types},
               "layouts": {k: sum(r["layout"] == k for r in reports) for k in LAYOUTS},
               "tags": {}}
    for r in reports:
        for t in r["tags"]:
            summary["tags"][t] = summary["tags"].get(t, 0) + 1
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("profile")
    ap.add_argument("outdir")
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mode", choices=["dev", "prevalence"], default="dev",
                    help="dev: oversampled positives for development. prevalence: the demo's real mix and positivity, for testing.")
    args = ap.parse_args()

    profile = json.load(open(args.profile))
    rng = random.Random(args.seed)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    start = datetime(2025, 1, 1)
    reports = [generate_one(rng, profile, i + 1, start, args.mode) for i in range(args.n)]

    with open(out / "reports.jsonl", "w") as f:
        for rep in reports:
            f.write(json.dumps(rep) + "\n")
    with open(out / "sample_reports.txt", "w") as f:
        for rep in reports[:25]:
            f.write(f"===== {rep['report_id']}  layout: {rep['layout']}  tags: {', '.join(rep['tags']) or 'none'}\n{rep['text']}\n")
    summary = summarize(reports, args.mode, args.seed)
    with open(out / "set_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"wrote {len(reports)} reports to {out / 'reports.jsonl'}")
    print(json.dumps({k: summary[k] for k in ("type_mix", "positivity_overall", "layouts")}))


if __name__ == "__main__":
    main()
