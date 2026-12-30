# Development and verification

30 December 2026 UTC. The [selected actions](actions.jsonl) use local file timestamps of drafts, checks and revisions. The record is partial.

## Scope

We compared the Physics Commons catalog and GitHub issues with literature on perfect state transfer, bounded couplings, wave packets, and speed limits in spin chains. The closest related approaches we found are listed in Section 8. The earlier [PC-090244](https://github.com/OpenRSI-Foundation/physics-commons/issues/2414) has a different control budget and asks about the leading time per bond. Here every bond can operate at unit strength independently. The question concerns convergence of the correction after subtracting the leading time. We did not find a solution or earlier statement of the same question. Literature searches cannot guarantee completeness.

## Derivation and checks

1. We integrated the exponential moments both forward and backward from the exact terminal states. A separate check of the variance estimate kept the half-site shift at each cut. We checked the time weights in (6) by reversing the order of integration. The lower estimate on $H''$ in (7) controls division by small positive $U$ near zero. The comparison requires only the segment up to the first positive zero of the polynomial.
2. Numerical constrained optimization suggested polynomial coefficients. The proof uses the rounded integers and a strict rational margin. The integer expansion checked 96 positive coefficients. All 99 modified records, including three changed comparison curves with recalculated coefficients, failed verification. An independent exact calculation by interpolation gives the same rows.
3. The strip estimate was checked with both integral and nonintegral lengths, including a lattice point at an endpoint. The sampled sine-squared amplitudes preserve the norm for integer widths starting at three. Removing the wraparound current leaves all interior currents feasible. We checked that exterior probability can be collected at each end even when the width exceeds the finite chain length. The reduction follows Haselgrove [2 in the proof].
4. We numerically integrated the finite-chain equation with the controls from the construction in Section 4, using widths 3, 8, 3, 6 and 9 on chains with 1, 3, 8, 12 and 21 bonds respectively. The largest sampled vector error was below $8\times10^{-13}$ in the recorded run. Two further runs from separate directories reproduced the output. The numerical comparison tests implementation of the construction and gives no optimality certificate.
5. For the deformation we separated interior cells from cuts approaching an endpoint, checking all three regimes for the ratio of the distance to cell size. The pure fourth-power model gives a strictly positive fourth-order term. We independently checked the polynomial identity, the dispersive equation, shifts of both zeros, curvature cancellation, flux identity and strip minimization. We also checked smooth division near each moving endpoint and the order of the limits in the stopping equation.
6. The improvement over the strip class is strict for a sufficiently small fixed deformation parameter. The argument gives neither a numerical improvement threshold nor a matching lower bound. Whether the normalized delay has a limit remains open.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivation, verification, programming and writing.
