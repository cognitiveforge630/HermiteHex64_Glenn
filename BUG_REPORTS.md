# Bug Reports, Patches, and Verification

> [!WARNING]
> This is a documentation index, **not** an assertion that all defects have been discovered or fixed. See the [bug register](bugs_report/BUG_REGISTER.md), [Round 6 fixes](bugs_report/ROUND6.md), and [verification notes](bugs_report/VERIFICATION.md). Issue status must be supported by reproducible test evidence before marking a defect verified or closed.

## Issue tracking

- [All reported issues](https://github.com/cognitiveforge630/HermiteHex64_Glenn/issues)
- [Open issues](https://github.com/cognitiveforge630/HermiteHex64_Glenn/issues?q=is%3Aissue%20is%3Aopen)
- [Closed issues (including patch history)](https://github.com/cognitiveforge630/HermiteHex64_Glenn/issues?q=is%3Aissue%20is%3Aclosed)
- [Repository commit history](https://github.com/cognitiveforge630/HermiteHex64_Glenn/commits/main/)

## Audit and patch ledger

| Defect / audit reference | Affected version or commit | Status | Patch reference | Regression evidence |
| --- | --- | --- | --- | --- |
| D1-YZ startup and clone instructions · BUG-049, BUG-052 | 818438f | **Patched** | [b66ffc6](https://github.com/cognitiveforge630/HermiteHex64_Glenn/commit/b66ffc6b77a1066ab44f55c896aab16794d2fb54) | [Startup tests](test_redwood_startup.py) and README inspection |
| D1-YZ images and location checks · BUG-050, BUG-051 | b66ffc6 | **Patched locally** | [Final audit](bugs_report/FINAL_AUDIT.md) | [Checkpoint replacement](bugs_report/BUG_REGISTER.md#bug-050-old-yz-and-xz-images-survive-checkpoint-replacement) and [row swap](bugs_report/BUG_REGISTER.md#bug-051-averaged-maps-accept-misplaced-cell-values) |
| Averaged shear · BUG-053 | b66ffc6 | **Critical, patched locally** | [Final audit](bugs_report/FINAL_AUDIT.md) | [Exact 3% change reported as 1.8261%](bugs_report/BUG_REGISTER.md#bug-053-averaging-can-report-a-3-percent-change-within-tolerance) |
| Study status handling · BUG-054, BUG-055 | b66ffc6 | **Patched locally** | [Final audit](bugs_report/FINAL_AUDIT.md) | [Missing checkpoint](bugs_report/BUG_REGISTER.md#bug-054-missing-checkpoint-leaves-an-active-pass-after-revalidation) and [incomplete common status](bugs_report/BUG_REGISTER.md#bug-055-study-helper-accepts-missing-or-unknown-common-status) |
| Local critical-bug audit history | See issue history | **Reconciled locally; release checks in final audit** | [Final audit](bugs_report/FINAL_AUDIT.md) | [Critical defect matrix](bugs_report/FINAL_AUDIT.md#critical-defect-matrix) |

## Reporting and closing defects

Record the exact code revision, affected file or routine, reproduction steps, severity, expected versus observed behavior, and supporting outputs. For a patch, link the commit or pull request and its regression test. Distinguish **reported**, **patched (unverified)**, and **verified fixed**. Retain closed reports as historical evidence. Numerical convergence and structural validity require independent validation; a passing test suite alone is not proof of engineering correctness.

[Return to README](README.md).
