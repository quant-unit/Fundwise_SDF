# Cash-Flow Pricing of Non-Traded Assets

How much can we learn about market risk and abnormal returns from cash flows alone? The four documents in this folder answer different parts of that question.

We wanted to document the full study while keeping the main paper short and readable. For the *Journal of Business & Economic Statistics* submission, we kept the **online supplement** focused on the proofs and evidence readers need to assess the **main paper**. Two optional companions give us room to explore further applications and the economic foundations of the method. Readers can follow the argument and check it using the first two documents alone.

Start with the [main paper](cash_flow_pricing_paper.pdf), or open the [complete edition](cash_flow_pricing_complete.pdf) to search across all four documents.

## What each document covers

| Document | What to read it for |
| --- | --- |
| **[Main paper](cash_flow_pricing_paper.pdf)** · [TeX](cash_flow_pricing_paper.tex) | Why discounting noisy payments can bias estimates in small pools, what pairing funds within a vintage removes, and how matching the valuation horizon to cash-flow duration helps with shared shocks. The paper traces the trade-off between market loading and abnormal return, evaluates the estimators in simulations, and applies them to Preqin buyout and venture capital funds. |
| **[Online Supplementary Material](online_supplement.pdf)** · [TeX](online_supplement.tex) | How to verify the paper's claims. Appendix A collects notation, B gives the pricing and identification proofs, C develops inference and reports further simulations, and D documents the Preqin sample, diagnostics, and robustness checks. |
| **[Additional Results](additional_results.pdf)** · [TeX](additional_results.tex) | How the methods perform in other settings. Sections S.1–S.5 start with a single investment and examine pooling, simulation designs, and inference. S.6–S.7 revisit the empirical choices and factor models. S.8–S.9 use public data on insurance claims and the Washington State Investment Board's private equity portfolio. |
| **[Additional Remarks](additional_remarks.pdf)** · [TeX](additional_remarks.tex) | What the fitted benchmark means economically. Sections R.1–R.3 examine the choice of deflator and what the estimators measure when leverage, options, or financing change payoffs. R.4 studies how individual investments combine into portfolios. R.5–R.7 discuss assumptions, links to the literature, and open questions. |

## Following a question across the documents

**What if the realized market path helps predict pricing errors?**

1. **Main paper, §§2.2 and 5.2.** Condition (P) concerns pricing at inception. Condition (X) requires each fund's pricing error to have mean zero given the realized public factor path and vintage design. The buyout application explains which inference relies on (X).
2. **Online supplement, §§B.9–B.10 and Tables C.5–C.6.** The proofs show why pairing removes own-fund noise and why shared shocks can remain. Design A′ shows what happens when (P) holds and (X) fails.
3. **Additional Results, Table S.9, Panels B–C.** Compare two strengths of path dependence at the deal level with a vintage-level shock that also breaks inception pricing.
4. **Additional Remarks, §R.2, Table R.6 and §R.6.4.** Follow the shift in the fitted loading under misspecification, compare it with exposure over the life of a levered investment, and see why market-dependent exit timing alone can be consistent with (X).

## Where a result belongs

When revising, ask **what would a reader conclude without this result?** If it changes how to interpret a central claim, state the implication in the main paper. Put the proof or evidence needed to assess that implication in the online supplement. Use *Additional Results* for further applications and sensitivity checks, and *Additional Remarks* for broader economic explanations and theoretical extensions.

The [complete edition source](cash_flow_pricing_complete.tex) includes the four TeX files in the order above and adds a shared bibliography. Edit the individual files to change the text. Section and table numbers carry over between editions, while page numbers differ.
