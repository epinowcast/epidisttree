## Test environments

- local macOS (aarch64), R 4.6, `R CMD check --as-cran` with the remote incoming checks
- GitHub Actions: ubuntu-latest (devel, release, oldrel-1), macOS-latest (release), windows-latest (release)
- GitHub Actions: `R CMD check --as-cran` on ubuntu-latest (release)

## R CMD check results

0 errors | 0 warnings | 1 note

```
* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Sam Abbott <contact@samabbott.co.uk>'

New submission

Suggests or Enhances not in mainstream repositories:
  cmdstanr
Availability using Additional_repositories specification:
  cmdstanr   yes   https://stan-dev.r-universe.dev
```

This is a new submission.
'cmdstanr' is suggested for an optional backend and is only used by tests that are skipped on CRAN.

The examples that fit a model are wrapped in `@examplesIf interactive()`, as each compiles a Stan model and takes about a minute.
All other examples run.
Tests that compile or fit Stan models are skipped on CRAN.
