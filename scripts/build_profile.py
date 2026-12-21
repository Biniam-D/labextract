"""Build a statistical profile of microbiology culture results from the
MIMIC-IV Clinical Database Demo (open access, ODbL).

The profile holds only aggregate counts and canned lab phrases, no patient
rows. generate_reports.py samples from it to write synthetic culture reports.

Usage:
    python scripts/build_profile.py data/raw/microbiologyevents_demo.csv.gz data/profile/demo_profile.json
"""

import json
import sys
from collections import Counter, defaultdict

import pandas as pd

# Culture tests in scope, mapped to a short report type key.
CULTURE_TESTS = {
    "URINE CULTURE": "urine",
    "Blood Culture, Routine": "blood",
    "RESPIRATORY CULTURE": "respiratory",
    "WOUND CULTURE": "wound",
    "TISSUE": "tissue",
    "FLUID CULTURE": "fluid",
    "MRSA SCREEN": "mrsa_screen",
}

# org_name values that are not an organism identification.
NOT_ORGANISMS = {
    "CANCELLED", "POSITIVE", "NEGATIVE", "MIXED BACTERIAL FLORA",
    "GRAM POSITIVE RODS", "GRAM NEGATIVE ROD(S)",
}
MRSA_SCREEN_POSITIVE = "POSITIVE FOR METHICILLIN RESISTANT STAPH AUREUS"


def clean(text):
    return " ".join(str(text).split())


def main(src, dst):
    d = pd.read_csv(src)
    d = d[d.test_name.isin(CULTURE_TESTS)].copy()
    d["report_type"] = d.test_name.map(CULTURE_TESTS)
    d["comments"] = d.comments.where(d.comments.notna() & (d.comments.str.strip() != "___"))

    profile = {"source": "MIMIC-IV Clinical Database Demo, hosp/microbiologyevents",
               "report_types": {}, "antibiogram": {}, "gram_stain_phrases": []}

    for rtype, g in d.groupby("report_type"):
        specimens = g.groupby("micro_specimen_id")
        n_spec = specimens.ngroups
        org_counts, n_isolates, neg_comments, pos_comments = Counter(), Counter(), Counter(), Counter()
        spec_types = Counter(g.drop_duplicates("micro_specimen_id").spec_type_desc)
        n_pos = 0
        for _, s in specimens:
            orgs = s.org_name.dropna()
            orgs = orgs.replace({MRSA_SCREEN_POSITIVE: "STAPH AUREUS COAG +"})
            orgs = orgs[~orgs.isin(NOT_ORGANISMS)]
            isolates = s[s.org_name.isin(orgs.unique()) | (s.org_name == MRSA_SCREEN_POSITIVE)]
            isolates = isolates.drop_duplicates(["org_name", "isolate_num"])
            comments = [clean(c) for c in s.comments.dropna().unique()]
            if len(orgs):
                n_pos += 1
                n_isolates[min(len(isolates), 3)] += 1
                org_counts.update(orgs.unique())
                pos_comments.update(comments)
            else:
                neg_comments.update(comments)
        profile["report_types"][rtype] = {
            "n_specimens": n_spec,
            "positive_rate": round(n_pos / n_spec, 3),
            "spec_type_desc": dict(spec_types),
            "organisms": dict(org_counts.most_common()),
            "isolates_per_positive": {str(k): v for k, v in sorted(n_isolates.items())},
            "negative_comments": dict(neg_comments.most_common()),
            "positive_comments": dict(pos_comments.most_common()),
        }

    # Antibiogram: per organism and antibiotic, S/I/R counts and observed MIC strings.
    ab = d[d.ab_name.notna() & d.interpretation.isin(["S", "I", "R"])]
    abg = defaultdict(dict)
    for (org, drug), g in ab.groupby(["org_name", "ab_name"]):
        abg[org][drug] = {
            "SIR": dict(Counter(g.interpretation)),
            "mic": {k: sorted(set(v.dropna().astype(str))) for k, v in g.groupby("interpretation").dilution_text},
        }
    profile["antibiogram"] = abg

    # Gram stain phrases (the demo's GRAM STAIN test, all specimen types).
    gs = pd.read_csv(src)
    gs = gs[(gs.test_name == "GRAM STAIN") & gs.comments.notna() & (gs.comments.str.strip() != "___")]
    profile["gram_stain_phrases"] = dict(Counter(gs.comments.map(clean)).most_common())

    with open(dst, "w") as f:
        json.dump(profile, f, indent=2)
    for k, v in profile["report_types"].items():
        print(f"{k:12s} specimens={v['n_specimens']:4d} positive_rate={v['positive_rate']:.2f} organisms={len(v['organisms'])}")
    print(f"antibiogram organisms={len(abg)}  gram stain phrases={len(profile['gram_stain_phrases'])}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
