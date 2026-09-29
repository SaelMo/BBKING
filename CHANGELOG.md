# Changelog

All notable changes are documented here.

## [Unreleased]

### Added
- Strict JSON configuration validation.
- Relative custom-input path resolution.
- Temporary `o/` workspace cleanup.
- Pytest, Ruff, GitHub Actions, and Sphinx scaffolding.
- Separate RADIAL licensing notices.

### Fixed
- NSM interaction-mode validation.
- Custom-input key inconsistency.
- RADIAL mesh unit conversion and ignored mesh path.
- Output-folder handling.
- Phase-space-factor key consistency.

### Changed
- Custom input keys are now `potential`, `mesh`, and `energy`.
- `helpers.RADIAL` is now `helpers.radial`.
- Unimplemented observable modes emit a warning instead of pretending to produce output.