# HermiteHex64_Glenn — bug audit register

Audit date: 2026-12-27. Scope: five rounds of pre-release auditing and patching, plus output routing. Exact discovery times are not established; round order is retained. This is a retrospective reconstruction from conversation records and terminal evidence, not a fresh source audit.

- [Bug register and corrective actions](BUG_REGISTER.md)
- [Verification and performance](VERIFICATION.md)
- [Round 4 terminal evidence](evidence/round4_full.txt)
- [Round 5 terminal evidence](evidence/round5_replay.txt)

## Status policy

**Patched (reported)** means the prior patch work was reported complete; source diffs have not been re-inspected for this register. **Targeted tests passed (reported)** means a prior test summary supports the round, not necessarily every individual defect. **Production replay passed** means the supplied saved-checkpoint stress comparison passed; it is not a fresh solve or proof of every bug fix. **Unverified** means evidence is missing. Do not mark a bug closed without its targeted regression and patch reference.

The Redwood 1,500 lbf study passed both density comparisons at the 2% pointwise criterion with a 3 psi eligibility floor. This is a project convergence screen, not NASA certification or structural safety certification.
