# LabExtract: synthetic microbiology culture reports

Synthetic culture reports with gold-standard labels, for testing extraction of structured results from free-text microbiology reports. Distributions and canned lab phrases come from the open-access MIMIC-IV Clinical Database Demo.

## Files

| Path | What it is |
| --- | --- |
| `data/raw/microbiologyevents_demo.csv.gz` | MIMIC-IV demo `hosp/microbiologyevents` table (100 patients, ODbL license) |
| `scripts/build_profile.py` | Builds aggregate distributions and phrase lists from the demo table |
| `data/profile/demo_profile.json` | The profile: counts and canned phrases only, no patient rows |
| `scripts/generate_reports.py` | Generates reports plus labels with evidence spans |
| `data/synthetic/` | **Development set**: 1,000 reports, oversampled positives (seed 42) |
| `data/synthetic_prevalence_test/` | **Prevalence-matched test set**: 1,000 reports at the demo's real culture mix and positivity (seed 4242) |
| `*/set_summary.json` | Culture-type mix, positivity, layout counts and hard-case counts for that set |
| `*/sample_reports.txt` | The first 25 reports of that set as plain text |
| `notebooks/01_demo_to_synthetic_walkthrough.ipynb` | Every step from the demo table to the two sets, with outputs (HTML copy alongside) |

## How to run

```
pip install pandas
python scripts/build_profile.py data/raw/microbiologyevents_demo.csv.gz data/profile/demo_profile.json
python scripts/generate_reports.py data/profile/demo_profile.json data/synthetic --n 1000 --seed 42
python scripts/generate_reports.py data/profile/demo_profile.json data/synthetic_prevalence_test --n 1000 --seed 4242 --mode prevalence
```

## Record format

Each line of `reports.jsonl` has `report_id`, `layout`, `text`, `labels` and `tags`.

`labels` fields: `layout`, `report_type`, `specimen_type`, `result_status` (Final, Preliminary, Corrected), `growth` (Growth, No growth, Normal flora only, Mixed flora, Below threshold, Contaminated, Not performed), `contamination_flag`, `isolates[]`, `gram_stain`, `critical_call` and `evidence`.

Each isolate has `organism`, `morphology`, `identification_pending`, `quantity_text`, `quantity_bucket`, `susceptibilities[]` and `resistance_markers[]`. Each marker is `{"marker": "MRSA", "source": "stated" | "inferred"}`.

`evidence` maps a field path (for example `isolates[0].organism` or `isolates[0].resistance_markers.MRSA`) to the start and end character offsets and the exact text. In wrapped layouts, an evidence span can include a line break.

`tags` mark the hard cases: `abbreviation`, `negation`, `contamination`, `cancelled`, `mixed_flora`, `below_threshold`, `id_pending`, `corrected`, `inferred_marker`, `ceph_r_without_esbl`, `rejected_specimen`.

## Report layouts

Each report uses one of four layouts, chosen at random and recorded in `layout`:

| Layout | Status words | Isolates | Susceptibilities | Wrapping |
| --- | --- | --- | --- | --- |
| `standard` | FINAL / PRELIMINARY / CORRECTED | Numbered, quantity first | Aligned table | None |
| `compact` | Final / Prelim / Corrected | Not numbered, quantity after | `Drug: S (MIC <=1)` lines | 100 characters |
| `comma` | F / P / C | `#1 name, quantity` | Comma list `DRUG S(<=1)` | 78 characters |
| `reference_lab` | FINAL / PRELIMINARY / AMENDED | `Organism 1:` with quantity line | Aligned table | 64 characters |

## Annotation rules built into the labels

- **Stated vs inferred markers.** A marker is `stated` when the report text names it (a comment, an ESBL confirmation row or a positive MRSA screen). It is `inferred` when only a resistant row shows it: MRSA from oxacillin R in *S. aureus*, VRE from vancomycin R in *Enterococcus*, CRE from carbapenem R in an Enterobacterales isolate. Inferred markers are interpretation, not extraction, and are scored separately.
- **ESBL** is labeled only when the text says ESBL or there is an ESBL confirmation row. It is never inferred from ceftriaxone or other 3rd-generation cephalosporin resistance, because AmpC producers are resistant too. Reports with ceftriaxone R and no ESBL statement are tagged `ceph_r_without_esbl` and must not be labeled ESBL.
- **CRE** is labeled only when stated or when a carbapenem is R. CRE is a group (Enterobacterales such as *E. coli*, *Klebsiella*, *Enterobacter*), not one organism. Carbapenem-resistant *Pseudomonas* or *Acinetobacter* is not CRE.
- **Rejected specimens.** Only expectorated sputum can be rejected for upper respiratory contamination. A rejected specimen has status Final, no culture result, and `growth` = Not performed.
- **Cultures with no reported isolate are labeled by what the text says**, not by which demo phrase list it came from:
    - contamination wording ("consistent with skin and/or genital contamination", "contamination with mixed fecal flora"): Contaminated, `contamination_flag` true
    - "TEST CANCELLED" or "TEST NOT PERFORMED": Not performed
    - "mixed bacterial types (>=3)... abbreviated workup": Mixed flora
    - "<10,000 organisms/ml" or "No significant growth": Below threshold (bacteria grew, below the reporting threshold)
    - "Commensal Respiratory Flora" with a quantity: Normal flora only
    - "NO GROWTH" (including "NO GROWTH, <1000 CFU/ml"): No growth
- **ESBL panels** show every reported cephalosporin and ampicillin as R, matching the ESBL comments.
- A corrected or amended report is labeled with the corrected organism, not the one previously reported.
- An isolate with identification pending has `organism: null` and a `morphology` from the gram stain.

## How results must be reported

- **Score by layout.** Report every metric for each of the four layouts. Never pool results on these template-based sets with results on the hand-written hard set.
- **Score both sets.** Report every metric on the development set and on the prevalence-matched test set, and print that set's `set_summary.json` (culture-type mix and positivity) next to each score table.
- **Score stated and inferred markers separately.**

## What comes from the demo and what is authored

From the MIMIC-IV demo:
- Specimen sources per culture type, and organism frequencies per culture type
- Positivity rate and number of isolates per positive culture (used as-is in the prevalence-matched set)
- Antibiotic panels per organism, S/I/R frequencies and MIC strings (a drug with no MIC observed for that result is left out of the panel)
- All negative, contamination, commensal flora, abbreviated workup and gram stain phrases

Authored in `generate_reports.py`:
- The four report layouts, accession numbers and dates
- For the development set only: the culture-type mix and a 40% minimum positivity
- Quantity bins (the demo's quantity column is empty)
- Organism abbreviations, preliminary and corrected report wording, the blood culture contaminant comment and critical-value call text
- Timing: times to positivity of 9-40 hours; critical calls 15-90 minutes after the culture flags positive; final negative blood cultures reported at 5 days; other finals at 1-3 days (tissue and fluids up to 4); preliminaries at about 1 day
- Marker comments and the ESBL confirmation row; the ESBL rate among ceftriaxone-R isolates (70%); a 4% CRE rate in Enterobacterales (the demo has no CRE)

## Limits that must be disclosed with any results

1. **Templated text.** The demo's 1,821 comments contain only 120 distinct texts, and the reports are built from four authored layouts. A rules baseline can do unusually well on this text. Scores will overstate real-world performance until they are confirmed on hand-written reports and, if possible, real reports from other labs.
2. **Prevalence.** The development set raises positivity to at least 40% per culture type (blood cultures go from 5% to about 40%) and changes the culture-type mix (blood is 25% of the set vs 47% in the demo). Precision and other prevalence-dependent metrics from the development set do not reflect real-world rates. Use the prevalence-matched test set for those.
3. **One source lab.** The phrases come from one hospital's LIS (Beth Israel Deaconess, via MIMIC). The demo covers 97 patients, so rare organisms and resistance patterns have very small counts.
4. Not validated for clinical use.
