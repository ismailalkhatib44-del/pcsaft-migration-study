# Frozen tool-free delivery envelope

This trial has no shell, filesystem, compiler, browser, search, connector, or external tools. Do not attempt to call
tools. The complete assigned material is included in the first message as a page- and file-labelled text packet.
Use only that packet and the task messages in this conversation.

The runner, not you, will compile and test only after your one-shot artifact is frozen. You receive no compilation or
test feedback during the one-shot attempt.

When the task requests the final submission, return every project file using exactly this format and no code fences:

<pcsaft-submission version="1">
<file path="Project.toml">
exact file content
</file>
<file path="submission.toml">
exact file content
</file>
<file path="src/YourModule.jl">
exact file content
</file>
<file path="README.md">
exact file content
</file>
</pcsaft-submission>

Additional safe relative files are allowed. File paths must use `/`, may not be absolute, and may not contain `..`.
The runner writes the bytes between tags without scientific or semantic editing. Therefore include a complete,
self-contained final project. Prose outside the submission element causes deterministic extraction to fail.
