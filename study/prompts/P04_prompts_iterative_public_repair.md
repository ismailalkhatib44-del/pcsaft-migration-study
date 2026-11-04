# Iterative disclosed-public repair prompt (repairs 2-5)

You are given a scientific software migration project from your immediately
preceding attempt, the same migration materials and requirements used for that
attempt, and the newest report from the disclosed public acceptance tests.

This is repair attempt {{REPAIR_NUMBER}} of a maximum of 5. Revise the project so
that it satisfies the migration requirements and all disclosed public acceptance
tests. Treat the report as diagnostic evidence, not as a request to hard-code the
listed cases. Make the smallest scientifically justified corrections, while
checking whether the same underlying defect affects related calculations or
interfaces.

You may use only the supplied materials, prior project, and public failure report.
Do not use external packages to replace the implementation, case-specific lookup
tables, hard-coded expected answers, internet access, private tests, or undisclosed
reference results. Do not claim to have executed code or tests: no tools are
available in this task.

Return one complete replacement Julia project in the required tagged-file format,
including every file needed to build, load, and run. Do not return a patch, a
partial file, commentary outside the tagged files, or multiple alternatives.
