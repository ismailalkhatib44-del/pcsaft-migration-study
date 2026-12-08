# PC-SAFT migration study

Companion evidence for the scientific-software migration case study. This repository remains **private for author review**; no visibility change is part of this update.

## Current paper materials

Use [`releases/20261209/`](releases/20261209/), not the older figure exports at the repository root. The current set contains main Figures 1–8, SI Figures S1–S4, supporting numeric data, the audited Astra-6.2 targeted results, and the three-model whole-source comparison. The SI has seven sections and five tables, with no standalone Astra-6.2 section. Full manuscript drafts are not deposited here.

## Study accounting

The study contains **480 unique initial migration replicates** and **510 experiment observations**, including 30 reused coverage controls:

| Experiment | Unique initial replicates | Experiment observations |
| --- | ---: | ---: |
| Baseline, original four models (single and four-stage prompts) | 240 | 240 |
| Astra-6.2 baseline, single prompt | 30 | 30 |
| Public-coverage comparison | 150 | 180 |
| Documentation-level comparison | 30 | 30 |
| Whole-source Titan comparison, three models | 30 | 30 |
| Total | 480 | 510 |

The main single-prompt baseline uses 150 replicates (five models × three starting conditions × ten replicates). The original four-stage comparison contains 120 replicates and is reported in the SI. Repairs are additional model calls and saved submissions, not new replicates. Reused controls are not counted twice as unique originals. Exploratory runs are excluded.

## Included and excluded

See [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md) for the manuscript wording. Included materials comprise shareable manifests, prompt/instruction templates, evaluation definitions and tolerances, reference data, derived scores, scientific failure summaries, resource records, and figure data. Older `study/` and `figure_data/` exports remain as provenance; current release files identify their source and checksums.

**Reviewer-inspection artifacts are now included:** [858 saved project versions](reviewer_artifacts/20261209/PROJECT_INDEX.csv), covering all 480 replicates, and screened evaluator/repair logs. There are 811 complete review copies and 47 partial copies with flagged third-party files withheld. All included Julia files are byte-identical to the saved originals. Privacy changes apply only to explicitly marked exported files. See [reviewer-artifact documentation](reviewer_artifacts/20261209/README.md), [file-level omissions](reviewer_artifacts/20261209/WITHHELD_FILES.json), and the [screening summary](reviewer_artifacts/20261209/SCREENING_SUMMARY.json).

**Still not included:** full input/setup files, legacy Fortran, papers or reproduced contents, raw model request/response streams, and files withheld by screening. Unredacted originals remain in the local archive. Some projects depend on withheld data files and are supplied for inspection, not claimed as complete runnable packages. This is not a complete standalone replay bundle. The earlier private ZIP contains only the original 816 versions; the current reviewer export also covers later extensions. Some operational scripts retain local archive dependencies. No new blanket licence or legal-clearance claim is attached to generated material.

## Astra-6.2 evaluation record

The whole-source extension contains ten replicates, all initially accepted, with all 330 VLE states passing. The targeted extension contains thirty replicates. The recorded initial public result was 29/30 after an evaluator memory failure; scientific re-evaluation of the saved original and both resulting repairs passed public, private suite A, and all 33 private-suite-B states. The audited initial scientific result is 30/30, as is the selected result. The two actual repair calls remain in the resource records and are not presented as necessary scientific corrections. Original scores, logs, and selection history remain unchanged locally.

## Reference and publication limits

Native-source agreement, independent computational agreement, and experimental validation are different claims. These generated codes are research outputs, not a recommendation to replace a community-maintained thermodynamic package. Publication, licensing clearance, and any external archival deposit remain separate author decisions.

The older staging manifests describe earlier snapshots (440 and 450 originals); they are retained without rewriting history. `releases/20261209/RELEASE_MANIFEST.json` describes the current addition. Archived field names such as `trial`, `lineage`, `artifact`, `source_free`, and `augmented` are retained in machine-readable records; narrative equivalents are replicate, saved submission, code-free, and extended public suite.
