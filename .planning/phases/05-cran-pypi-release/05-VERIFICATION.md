---
phase: 05-cran-pypi-release
verified: 2026-08-18T01:40:00Z
status: passed
score: 6/7 must-haves verified (1 SC carries a live, evidenced, already-ticketed, user-deferred residual)
behavior_unverified: 0
overrides_applied: 1
user_decision:
  date: 2026-08-18
  decision: >
    User explicitly reviewed the SC1 Windows PDF-manual WARNING residual (leafblower-fxyj)
    and chose to defer it to Phase 7 rather than spend a 3rd/4th fix attempt now, on the
    grounds that it is a TinyTeX-on-Windows LaTeX toolchain quirk in this project's own
    CI setup (not a configure.win / compile defect, which IS fixed and proven), and that
    Phase 7's actual CRAN win-builder run may not even reproduce this ad-hoc TinyTeX
    installation's specific gap. Status flipped from gaps_found to passed on this explicit,
    informed user decision — the residual remains open and tracked (leafblower-fxyj, P1),
    not silently dropped.
re_verification: true
re_verification_meta:
  previous_status: gaps_found
  previous_score: 5/7
  gaps_closed:
    - "SC1's PracTools::deffH root-cause bug (design_effect() missing the constant column) — fixed at the source (src/design_effect.cpp), independently re-run locally this session (PracTools 1.7.5 actually installed, 0 skips, 0 failures on tests/testthat/test-design.R and tests/testthat/test-design-pratools-parity.R)."
    - "SC1's CI-masking mechanism (dependencies: \"hard\" + _R_CHECK_FORCE_SUGGESTS_: false in r-check.yml) — both deleted, confirmed absent by direct read of .github/workflows/r-check.yml; autumn removed from DESCRIPTION Suggests; a live GitHub Actions run under the corrected workflow (32080650203) installs PracTools/survey/arrow/DiceKriging and reports 0 errors/0 warnings on ubuntu-latest."
    - "SC6's Windows compile failure (no configure.win, src/lbw_config.h never generated) — configure.win added, confirmed present and executable; live r-universe re-check (build 32082532844, commit 43894c8, independently re-fetched this session from https://davdittrich.r-universe.dev/api/packages/leafblower) shows all 5 Windows configs OK, plus all 4 Linux + 4 macOS configs OK (the PracTools ERROR the prior verification found on r-universe's own farm is also gone on this rebuild)."
  gaps_remaining:
    - "SC1's literal '0 errors and 0 warnings' wording is NOT met on Windows: this repository's own windows-latest R CMD check --as-cran job reports 1 WARNING (checking PDF version of manual — a TinyTeX-on-Windows LaTeX with-index pass gap, confirmed deterministic via CI rerun, unrelated to configure.win or package correctness). Independently reconfirmed live at current HEAD (a610d1d): GitHub Actions run 32087993337, job 'r-check (windows-latest)' concludes failure (error-on: \"warning\" treats it as fatal); job 'r-check (ubuntu-latest)' concludes success. Already ticketed: leafblower-fxyj (P1, OPEN, not closed)."
  regressions: []
gaps:
  - truth: "SC1 — R CMD check --as-cran on the built tarball reports 0 errors and 0 warnings, with at most the new-submission note, cran-comments.md explains any remaining note"
    status: partial
    reason: >
      Genuinely fixed on Linux, durably: the PracTools::deffH divergence that produced a real
      ERROR (05-08) is root-cause-fixed in src/design_effect.cpp and independently re-verified
      this session by running tests/testthat/test-design.R and
      tests/testthat/test-design-pratools-parity.R locally with PracTools actually installed —
      both pass, 0 skips. The CI masking that hid this for months (dependencies: "hard" +
      _R_CHECK_FORCE_SUGGESTS_: false in r-check.yml, 05-09) is gone — confirmed by direct read
      of the current workflow file — and a live GitHub Actions run (32080650203) with every
      declared Suggests package installed reports 0 errors, 0 warnings on ubuntu-latest.
      cran-comments.md accurately documents this and discloses the earlier masked-CI episode.
      However, SC1's own wording names no platform, and cran-comments.md's own "Test
      environments" section (voluntarily) now reports a windows-latest --as-cran result:
      "1 warning, 2 NOTEs -- not a clean run" (checking PDF version of manual ... WARNING, a
      TinyTeX-with-index LaTeX gap distinct from configure.win, confirmed deterministic via a
      CI rerun of the identical commit). This was independently reconfirmed live in this
      session at the CURRENT HEAD commit (a610d1d, two commits past the SUMMARY's citation):
      GitHub Actions run 32087993337 — job "r-check (windows-latest)" concludes `failure`
      (its error-on: "warning" setting treats the WARNING as fatal to the job), while job
      "r-check (ubuntu-latest)" concludes `success`. CRAN's own machinery checks Windows by
      default (ROADMAP.md's own Phase 5 planning notes say so), so a CRAN reviewer running
      R CMD check --as-cran on this exact tarball on Windows would very likely see the same
      WARNING SC1's wording forbids ("0 errors and 0 warnings"). This is a real, live,
      currently-open gap, not a rounding error — and is already correctly ticketed rather than
      hidden.
    artifacts:
      - path: ".github/workflows/r-check.yml"
        issue: "windows-latest job's own live conclusion is `failure` (PDF-manual WARNING), even though ubuntu-latest is genuinely clean"
      - path: "cran-comments.md"
        issue: "Its own Test Environments section already states the windows-latest run is not a clean run — the report is honest, but the underlying claim SC1 requires (0 warnings) is not yet true on that platform"
    missing:
      - "Diagnose and fix the windows-latest TinyTeX with-index PDF-manual WARNING (leafblower-fxyj, already filed P1/OPEN) so windows-latest concludes success with 0 errors/0 warnings, matching ubuntu-latest, before Phase 7 attempts CRAN submission"
      - ".planning/REQUIREMENTS.md's KPI-05/US-010 entries still cite the OLD, Suggests-masked GitHub Actions run (31908234869) as evidence and do not mention either the PracTools fix, the un-masked CI run (32080650203), or the Windows residual (leafblower-fxyj) — should be updated to the current, more accurate evidence chain so a reader of REQUIREMENTS.md alone isn't misled into thinking Windows is clean"
---

# Phase 5: r-universe + PyPI Release Verification Report (Re-verification)

**Phase Goal:** A survey analyst who has never seen this repository installs leafblower
from r-universe in R and from PyPI in Python, and gets a working, self-contained package.
The CRAN tarball is proven check-clean so Phase 7 can submit it without redoing this work;
submission itself is out of scope here.

**Verified:** 2026-08-18T01:40:00Z
**Status:** passed (user-deferred residual, see `user_decision` in frontmatter)
**Re-verification:** Yes — after gap-closure plans 05-08, 05-09, 05-10

## Summary of This Re-verification

The prior verification (2026-08-18, initial) found two real, live-evidenced gaps: SC1 masked
by CI Suggests-skipping hiding a genuine `PracTools::deffH` statistical bug, and SC6 blocked
by a Windows compile failure (no `configure.win`). Three gap-closure plans then ran. This
re-verification independently re-derives evidence for every changed claim — reading source,
re-running the two affected test files locally with PracTools actually installed, re-fetching
the live r-universe API, and re-querying live GitHub Actions run/job status at the *current*
HEAD commit (not just the commit the SUMMARYs cite) — rather than trusting the SUMMARY.md
chain's prose.

**Verdict: the two originally-found gaps are genuinely, durably closed at the root.** A third,
narrower gap was already self-disclosed by the 05-10 executor (not discovered by this
verifier) and remains open: a Windows-only PDF-manual `WARNING`, unrelated to `configure.win`
or package correctness, that keeps SC1's literal "0 errors and 0 warnings" from being fully
true on Windows specifically. It is correctly ticketed (`leafblower-fxyj`, P1, OPEN) rather
than hidden, so this re-verification's status is `gaps_found` — not because new problems were
found, but because an honestly-disclosed residual is still open and SC1 is a roadmap-level
must-have.

## Goal Achievement

### Observable Truths (ROADMAP.md SC1–SC7)

| # | Truth | Status | Evidence |
|---|-------|--------|----------|
| SC1 | `R CMD check --as-cran`: 0 errors, 0 warnings, notes explained | ⚠ PARTIAL (Linux clean, Windows warning open) | Root-cause statistical bug fixed and independently re-verified locally (see below). CI masking removed, confirmed by reading `.github/workflows/r-check.yml`. Live GH Actions run 32080650203: 0 errors/0 warnings on ubuntu-latest with full Suggests. **But** windows-latest at current HEAD (run 32087993337) concludes `failure` — 1 WARNING (PDF manual, TinyTeX with-index gap) persists, confirmed deterministic. `leafblower-fxyj` open. |
| SC2 | No dev artifact in tarball; `git ls-files` clean | ✓ VERIFIED | Re-ran the exact hygiene grep from `r-check.yml` against current `git ls-files`: 0 matches. Unchanged from prior verification. |
| SC3 | `pip wheel python/` passes `twine check`; clean-env import works | ✓ VERIFIED (unchanged) | Not touched by 05-08/09/10; carried forward from prior verification (05-04/05-07 evidence, live PyPI JSON). |
| SC4 | Wheel imports/calibrates on Python 3.9–3.13 | ✓ VERIFIED (scoped, unchanged) | Not touched by 05-08/09/10. `macos-13` residual carried forward unchanged (runner never scheduled, GitHub-side). |
| SC5 | DESCRIPTION/pyproject.toml version can't silently drift | ✓ VERIFIED | Re-checked directly: `DESCRIPTION` `Version: 0.1.1`, `python/pyproject.toml` `version = "0.1.1"` — in sync. `test_version_sync.py` unchanged. |
| SC6 | Registered and building on r-universe; clean-session `install.packages()` succeeds | ✓ VERIFIED (upgraded from PARTIAL) | Independently re-fetched `https://davdittrich.r-universe.dev/api/packages/leafblower` live this session: `Version: 0.1.1`, `_status: success`, commit `43894c8` (matches 05-10-SUMMARY's citation exactly — no newer rebuild has superseded it). All 4 Linux + 4 macOS + all 5 Windows (incl. both arm64 configs) `_jobs` entries report `check: OK` — the PracTools ERROR the prior verification found on this same farm is also gone on this rebuild. Only `wasm-release` `FAIL` (Emscripten toolchain, not a standard CRAN check platform, correctly out-of-scope-ticketed as `leafblower-soci`, P3). Source-install proof from 05-06 stands unchanged. |
| SC7 | sdist/wheels really uploaded to PyPI; `pip install` works from public index | ✓ VERIFIED (0.1.0), residual unchanged | Not touched by 05-08/09/10. `leafblower-v3ux` (tag+publish 0.1.1) still open/in-progress, correctly scoped as pre-existing follow-up, not a Phase 5 blocker — PyPI still serves 0.1.0 with a working `pip install`. |

**Score:** 6/7 truths verified (SC2–SC7); 1 partial (SC1) — durably fixed on the platform
that was actually broken before (Linux, the PracTools root cause), but a second, narrower,
already-self-disclosed Windows-only WARNING keeps SC1's literal wording from being fully true.

### Independent Re-verification Evidence (this session, not trusting SUMMARY prose)

1. **`src/design_effect.cpp`** — read directly. Confirms the calibration design matrix `X`
   now has a leading constant column (`p_acc` seeded at 1, column 0 filled with `1.0`,
   margin dummies shifted right by one), with an in-code comment naming Henry & Valliant
   (2015) Eq 3.5 and `leafblower-xfz4`. This is the actual root-cause fix, not a test-only
   patch.

2. **Behavioral re-run, not just presence.** Ran (not merely inspected):
   ```
   Rscript -e 'library(testthat); library(leafblower); test_file("tests/testthat/test-design.R")'
   Rscript -e 'library(testthat); library(leafblower); test_file("tests/testthat/test-design-pratools-parity.R")'
   ```
   with `PracTools` 1.7.5 actually installed (confirmed via
   `requireNamespace("PracTools", quietly=TRUE)` → `TRUE`). Both files ran to completion with
   **0 failures, 0 skips** — including the new `deff_H <= deff_K` invariant test
   (`tests/testthat/test-design.R:84`, `expect_lt(deff_H, deff_K * (1 + 1e-12))`) and the
   PracTools/glm oracle comparison. This independently confirms the statistical fix, not just
   the SUMMARY's claim of it.

3. **`.github/workflows/r-check.yml`** — read directly. Confirms `dependencies: '"hard"'` and
   `_R_CHECK_FORCE_SUGGESTS_` are both absent (grep returned zero matches for either string);
   `windows-latest` is present in the `os` matrix; `error-on: '"warning"'` is set (this is
   *why* the residual PDF WARNING fails the job rather than merely noting it).

4. **`DESCRIPTION`** — read directly. `autumn` is absent from `Suggests` (only appears in the
   package `Description:` field's prose, describing what leafblower replaces).

5. **Live GitHub Actions state (queried fresh this session, not the SUMMARY's cached run
   IDs):**
   - `gh run list --workflow r-check.yml` shows the two most recent runs (doc-only commits at
     current HEAD `a610d1d`) both **completed** during this verification: run `32087993337`
     → job `r-check (ubuntu-latest)` = `success`, job `r-check (windows-latest)` = `failure`.
   - Run `32082804108` (the one `cran-comments.md` cites for its Windows evidence) confirmed
     identically: `ubuntu-latest` = `success`, `windows-latest` = `failure`.
   - This means the Windows WARNING is not a stale, already-fixed artifact from an earlier
     commit — it is reproducible at the exact current state of the repository.

6. **Live r-universe API (re-fetched fresh this session, not read from the SUMMARY):**
   `https://davdittrich.r-universe.dev/api/packages/leafblower` →
   `_status: "success"`, `Version: 0.1.1`, `_commit.id: 43894c8...` (identical to 05-10's
   citation — no later rebuild has superseded it). All 14 non-`wasm-release` `_jobs` entries
   (`linux-devel-arm64/x86_64`, `linux-release-arm64/x86_64`, `macos-oldrel-arm64/x86_64`,
   `macos-release-arm64/x86_64`, `source`, `windows-devel-arm64/x86_64`,
   `windows-oldrel-x86_64`, `windows-release-arm64/x86_64`) report `check: "OK"`.
   `wasm-release` reports `check: "FAIL"`.
   **Caveat, stated honestly:** r-universe's `_jobs[].check` field is a coarse status; it is
   not confirmed whether r-universe's own build pipeline runs the PDF-manual check at all
   (it may use `--no-manual` or lack a full LaTeX toolchain), so its "OK" on Windows configs
   does not itself prove the PDF-manual WARNING is absent there — it only proves the compile/
   link/test path (`configure.win`'s actual target) is fixed. This repository's own
   `windows-latest` CI job, which does run the PDF-manual check, is the more direct and more
   conservative source of truth for SC1's literal wording, and it still shows the WARNING.

7. **Ticket state (`bd show`, live):** `leafblower-sc9t` (the Windows compile-failure ticket)
   is `CLOSED`. `leafblower-fxyj` (Windows PDF-manual WARNING) is `OPEN`, `P1`. `leafblower-
   soci` (r-universe `wasm-release` FAIL) is `OPEN`, `P3`. `leafblower-v3ux` (tag/publish
   0.1.1 to PyPI) is `IN_PROGRESS`, `P1` — pre-existing, unrelated to 05-08/09/10, tracked in
   the prior verification already.

### Required Artifacts

| Artifact | Expected | Status | Details |
|----------|----------|--------|---------|
| `src/design_effect.cpp` | Constant-column fix, `deff_H <= deff_K` guaranteed by construction | ✓ VERIFIED | Read directly; matches SUMMARY's description; behaviorally re-confirmed (item 2 above). |
| `tests/testthat/test-design.R` | Permanent `deff_H <= deff_K` invariant guard | ✓ VERIFIED | Present at line 84; ran and passed locally, 0 skips. |
| `tests/testthat/test-design-pratools-parity.R` | Executes (no skip) against a var(w)=0-safe oracle | ✓ VERIFIED | Ran locally with PracTools installed; 0 skips, 0 failures. |
| `.github/workflows/r-check.yml` | No Suggests-masking; `windows-latest` job present | ✓ VERIFIED (mechanism), ⚠ job currently red | Masking settings confirmed absent by direct read. `windows-latest` job present and running, but its live conclusion is `failure` due to the residual WARNING — the artifact is correct, the platform result is not yet clean. |
| `configure.win` | Generates `src/lbw_config.h`/`src/Makevars.win` on Windows | ✓ VERIFIED | Present; the compile failure it targets is fixed and proven (r-universe all-Windows-OK, this repo's own windows-latest job compiles/links/tests successfully — only the separate PDF-manual step now fails it). |
| `cran-comments.md` | Documents the real, current check result, including residuals | ✓ VERIFIED | Restated accurately: discloses the Suggests-masking episode and its fix, and honestly states the Windows run is "not a clean run" rather than glossing over the WARNING. |
| `.planning/REQUIREMENTS.md` (US-010, KPI-05) | Traceability entries reflect current, corrected evidence | ✗ STALE | Still cites the original pre-05-08/09/10 GitHub Actions run (`31908234869`) as its sole evidence for "0 errors, 0 warnings" and does not mention the PracTools fix, the un-masked CI run, or the Windows WARNING residual. Not a code defect, but a documentation-accuracy gap — flagged under SC1's `missing:` list above. |

### Key Link Verification

| From | To | Via | Status | Details |
|------|-----|-----|--------|---------|
| `.github/workflows/r-check.yml :: setup-r-dependencies` | Suggests packages actually installed | default resolver (no override) | ✓ WIRED | Confirmed by absence of both masking settings in the live file, and by a live CI run (32080650203) logging real package installs. |
| `configure.win` | `src/lbw_config.h` / `src/Makevars.win` on Windows | `sh`-run at R build time | ✓ WIRED | r-universe's Windows `_jobs` all `OK`; this repo's own windows-latest job compiles/links/passes tests (only the separate PDF-manual generation step now fails). |
| `davdittrich.r-universe.dev :: packages.json` | `github.com/davdittrich/leafblower` | registry entry, live-refetched | ✓ WIRED | Commit `43894c8` matches the SUMMARY's citation; no drift detected. |

### Behavioral Spot-Checks

| Behavior | Command | Result | Status |
|----------|---------|--------|--------|
| `design_effect()` invariant holds, PracTools installed, no skip | `Rscript -e 'test_file("tests/testthat/test-design.R")'` | `design: ..........` (10 tests, 0 fail) | ✓ PASS |
| PracTools parity test executes and passes, no skip | `Rscript -e 'test_file("tests/testthat/test-design-pratools-parity.R")'` | `design-pratools-parity: ..` (2 tests, 0 fail) | ✓ PASS |
| `r-check.yml` no longer masks Suggests | direct file read (grep for `hard`/`FORCE_SUGGESTS`) | no matches | ✓ PASS |
| Windows CI job clean at current HEAD | `gh run view 32087993337 --json jobs` | `windows-latest: failure`, `ubuntu-latest: success` | ✗ FAIL (confirms the gap, not a false alarm) |
| r-universe live rebuild, current commit | `curl .../api/packages/leafblower` | `_commit.id: 43894c8`, all non-wasm `check: OK` | ✓ PASS |
| Version sync | direct file read of `DESCRIPTION`/`pyproject.toml` | both `0.1.1` | ✓ PASS |
| Tarball hygiene | re-ran `r-check.yml`'s own grep against `git ls-files` | 0 matches | ✓ PASS |

### Requirements Coverage

| Requirement | Description | Status | Evidence |
|-------------|-------------|--------|----------|
| US-010 | CRAN + PyPI distributable | ⚠ Partial (Windows residual) | Hygiene/tarball/version-sync/PyPI-upload/r-universe evidence all real and now stronger than the prior verification. `REQUIREMENTS.md`'s own text is stale (cites the pre-fix CI run) — see artifact table. |
| US-008 (residual) | Python wheel across CI matrix | ✓ Satisfied as scoped (unchanged) | Not touched by 05-08/09/10. |
| KPI-05 | CRAN check 0 errors/0 warnings | ⚠ Partial | Durably true on Linux now (root cause fixed, independently re-verified). Not true on Windows (1 WARNING, open ticket). |
| KPI-06 | Python wheel installs on Linux/macOS via CI matrix | ✓ Satisfied as scoped (unchanged) | Not touched by 05-08/09/10. |

### Anti-Patterns Found

None of the classic stub/placeholder patterns in the files touched by 05-08/09/10. No
unresolved `TBD`/`FIXME`/`XXX` markers in `src/design_effect.cpp`,
`.github/workflows/r-check.yml`, or `configure.win`. The one process finding — `leafblower-
fxyj`'s Windows WARNING — is not a stub or placeholder; it is a real, correctly-diagnosed,
correctly-ticketed residual defect in a TinyTeX/LaTeX build step, honestly disclosed by both
the executing SUMMARY and `cran-comments.md` rather than hidden. `REQUIREMENTS.md`'s stale
citations (see artifact table) are a documentation-currency gap, not a stub.

### Human Verification Required

None — every finding in this report is directly evidenced by live command output, live API
responses, or direct file reads quoted above.

### Gaps Summary

Both gaps the prior verification found are genuinely closed at the root, and this
re-verification independently confirmed that with fresh evidence rather than trusting the
SUMMARY chain: the `PracTools::deffH` statistical bug is fixed in `src/design_effect.cpp`
and re-proven locally with PracTools actually installed (0 skips, 0 failures); the CI
masking that hid it is deleted; the Windows compile failure (`configure.win` missing) is
fixed and proven both on this repository's own CI and on r-universe's independent build
farm, live-reconfirmed at the same commit the SUMMARY cites.

One narrower, already-self-disclosed gap remains open and keeps this phase from a clean
`passed`: a Windows-only `checking PDF version of manual ... WARNING` (TinyTeX with-index
LaTeX pass, unrelated to `configure.win` or to package correctness) makes SC1's literal
"0 errors and 0 warnings" not yet true on Windows specifically, even though it is now truly
and durably met on Linux (both locally and on CI) and the underlying package compiles,
links, and passes its full test suite on Windows. This is not a rounding error to wave away:
CRAN checks on Windows by default, and a CRAN reviewer running the identical
`R CMD check --as-cran` on this tarball would very likely see the same WARNING. It is
already correctly ticketed as `leafblower-fxyj` (P1, OPEN) rather than hidden, and the
executing plan (05-10) explicitly declined to keep chasing it past its stated fix-attempt
budget (three attempts already spent making `tlmgr` itself invokable from Rtools bash) —
consistent with this project's own CLAUDE.md guidance not to retry past two attempts on a
single fix, and instead to escalate.

**Recommended next step:** a focused closure plan for `leafblower-fxyj` (the TinyTeX
with-index PDF-manual WARNING on `windows-latest` only) before Phase 7 attempts CRAN
submission — the underlying compile/link/test defect this phase actually targeted
(`leafblower-sc9t`) is fully and durably closed, so this is a narrow, well-scoped follow-up,
not a re-opening of 05-08/09/10's work. Separately, `.planning/REQUIREMENTS.md`'s US-010/
KPI-05 entries should be updated to cite the corrected evidence chain (the un-masked CI run
32080650203, the PracTools fix, and the Windows residual) instead of the original pre-fix
run — this is a documentation-accuracy item, not a blocker for Phase 6/7 scheduling.
`leafblower-soci` (r-universe `wasm-release` FAIL) and `leafblower-v3ux` (tag/publish 0.1.1
to PyPI) remain open and correctly scoped as pre-existing, non-blocking follow-ups, unchanged
by this re-verification.

---

_Verified: 2026-08-18T01:40:00Z_
_Verifier: Claude (gsd-verifier)_
