# Generated projects and repair/evaluator records

This is a screened reviewer export for the 480 unique migration replicates. It includes 858 saved project versions: 480 initial submissions and 378 repairs. Selected submissions are identified in PROJECT_INDEX.json without counting them as new versions. The two actual infrastructure-triggered Astra-6.2 repairs are retained.

## Inspecting a replicate

`projects/<run_id>/shot0/` is the generated initial project; `shot1/` and subsequent folders are its saved public-feedback repairs. Consult PROJECT_INDEX.json for selection and completeness. LOG_INDEX.json maps each evaluator or repair log to the replicate and original archive namespace. A selected private evaluation is not a repair report and was never fed to the model. Multiple archived evaluations are retained as separate records, not new replicates.

## What changed in the review copies

Unflagged files are byte-identical to the originals. Logs or non-Julia metadata containing personal filesystem paths, email addresses, private IP addresses, or credential patterns are redacted and marked individually. No generated Julia source is edited: a source file with a privacy flag is withheld. Scientific values, scores, convergence outcomes, errors, and submission selection are not corrected. No code was run for this export.

Files matching supplied legacy components or 18-token sequences from archived source, documentation, databases, or paper text are withheld in full. This conservative rule can also withhold factual parameter tables. Such projects are explicitly labelled partial review copies and may require privately obtained inputs before execution; no substitute data or stubs were generated. WITHHELD_FILES.json records the reason and original checksum for every omission. No withheld content is copied into this repository. Raw model request/response streams and events are not included because they can reproduce supplied third-party inputs.

## Provenance and limits

PROJECT_FILES.json and LOG_INDEX.json record original and exported hashes and redaction categories. Original files, scores, and logs are preserved unchanged locally. SCREENING_SUMMARY.json reports exact denominators. The screening compares against the archived supplied material, not every possible external source, and does not establish legal clearance or prove originality. These research artifacts carry no new blanket software licence and are not production-certified. The repository remains private for author/reviewer inspection; making it public is a separate author decision.
