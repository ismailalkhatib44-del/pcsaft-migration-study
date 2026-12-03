# PC-SAFT migration study

The study index covers 450 unique migration replicates. This folder includes shareable-input candidates, exact prompt templates and contracts, scoring materials, archived results, and figure material. The delivery manifest export covers 150 unique replicates. This is not a complete replay bundle.

This folder excludes the full input packets, legacy Fortran, papers, generated Julia projects, raw logs, and the private archive. The original 816 project versions are in the earlier private records ZIP; the Astra-6.2 extension projects and raw logs remain in the local archive, not here. The original packets can contain reproduced third-party material.

## Astra-6.2 whole-source Titan extension

The updated main-text Figure 5 is `figures/Figure5_with_Astra62.svg` (also PNG/PDF), with data in `study/astra62_whole_20261203/main_figure5_data.json`. It retains the original targeted comparison and adds three-model whole-source public acceptance, VLE completion, and native-versus-independent agreement. The earlier extension-only figure is retained as a historical export; its SI placement has been superseded by main-text Figure 5.

Ten additional single-prompt whole-source Titan replicates were registered on 3 December 2026 using unchanged task instructions, supplied material, public tests, a five-repair limit, and the existing withheld evaluations. This brings the study to 450 unique originals and 480 experiment observations, including 30 reused controls. The original 440-replicate results are retained separately. There are no targeted Astra-6.2 controls.

Initial public acceptance was 10/10 and selected public acceptance 10/10 after 0 repair rounds. Selected complete private VLE was 10/10 with 330/330 passing states. Additional-capability agreement totaled 420/420 native-source and 180/420 independent scalar comparisons; these are dependent comparisons, not 420 independent replicates.

Derived scores, per-replicate results, resource records, registered protocol, input identities, project hashes, and the analysis scripts are in `study/astra62_whole_20261203/`. The additional figure is `figures/Astra62_whole_source_extension.svg`. Operational scripts retain their local archive-relative dependencies and are provenance records, not a standalone replay bundle. No legacy Fortran, papers, full material packets, generated projects, raw responses, or raw evaluator logs have been added. The repository remains private for review.

`STAGING_MANIFEST.json` and `provenance/file_hashes.json` retain the original staging record. `provenance/extension_release_manifest_20261203.json` describes the updated file set.

For the initial-versus-selected historical whole-source comparison, use `study/astra62_whole_20261203/historical_comparison_endpoints.json`, reconstructed from per-run public outcomes, selection markers, and original/selected phase scores with source hashes. The earlier flat `whole_source_endpoints.json` did not reliably distinguish views; it is retained as a historical export, not used for Figure S5. Primary scores and the established selected endpoints (7/10 Astra-6 and 6/10 Sol-6.1) are unchanged.
