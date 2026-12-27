# Security Policy

warpCAD is a desktop engineering application in early specification (`v0.1`).

## Reporting a Vulnerability

Report suspected security issues privately via GitHub Security Advisories:

https://github.com/989tqT/warpcad/security/advisories/new

Do not open public issues for exploitable vulnerabilities, credential exposure, or malicious project-file parsing bugs.

## Threat Boundaries (Design Invariants)

1. **Project files are untrusted data.** Project documents must use strict schema validation and versioning. Opening a project must never execute arbitrary code, shell commands, or macros.
2. **Plugin and script isolation.** Future Python scripting or custom component plugins must run sandboxed with explicit permission boundaries, timeouts, and memory limits.
3. **File and path handling.** Asset imports/exports (CAD files, CSV telemetry, project archives) must reject path traversal and symlink/reparse-point escapes, and enforce bounds on file byte size, JSON nesting depth, and component/geometry counts.
4. **Supply chain.** Third-party C++/Python/CAD dependencies are pinned to reviewed versions and tracked with their license obligations (see [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)).
