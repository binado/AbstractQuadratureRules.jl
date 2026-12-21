# Repository guidance

- AbstractQuadratureRules.jl is a Julia 1.11+ package. Source lives under `src/`,
  tests under `test/`, and the documented contract is `docs/src/index.md`, which
  must stay in sync with the README and docstrings.
- Use Julia-style docstrings on public APIs, Fatou formatting, and
  Conventional Commits.
- Run `just fmt`, `just lint`, and `just test` before opening a pull request.
  `prek install` runs the same checks on staged files.
- Use a non-main branch and open a focused pull request when a remote is
  configured.

## Releasing

- Bump `version` in `Project.toml` and finalize `CHANGELOG.md` in a pull request.
  For `0.x`, breaking changes and new features bump the minor version; fixes bump the patch.
- After the bump merges to `main`, trigger Registrator with a commit comment on the
  merge commit: `@JuliaRegistrator register`. Pull request comments do not trigger it.
- For a breaking release, add `Release notes:` with a `## Breaking changes` section
  explaining the break and the upgrade path, and link the changelog. AutoMerge rejects
  breaking registrations without release notes. To fix a failed registration, retrigger
  Registrator on the same commit with notes; do not change the version.
- Do not tag manually. TagBot (`.github/workflows/TagBot.yml`) creates the git tag and
  GitHub release after the registry pull request merges. It needs the repo workflow
  permissions set to read and write.
