# Changelog

This changelog begins with the first public release; earlier development
history is not included.

## [Unreleased]

## [0.5] - 2026-07-01

### Added
- Strict JSON configuration validation.
- Relative custom-input path resolution.
- Temporary `o/` workspace cleanup.
- Pytest, Ruff, GitHub Actions, and Sphinx scaffolding.
- Separate RADIAL licensing notices.

### Changed
- Unimplemented observable modes now emit a warning instead of appearing to produce output.

### Fixed
- NSM interaction-mode validation.
- RADIAL mesh unit conversion and handling of the configured mesh path.
- Output-folder handling.
- Phase-space-factor key consistency.

### Breaking changes
- Renamed custom-input keys: `custom_pot` → `potential`, `custom_mesh` → `mesh`, and `custom_energy` → `energy`.
- Renamed `helpers.RADIAL` to `helpers.radial`.