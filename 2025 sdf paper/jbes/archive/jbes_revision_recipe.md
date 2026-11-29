# A JBES editorial recipe for the pooled cash-flow paper (How to present in JBES)

Keep the public-versus-private valuation opening. Use it to explain why cash-flow pricing matters, then give the reader a plain-language account of how it works. Once the reader understands the task, organize the rest of the paper around three questions.

1. What does within-vintage pairing fix?
2. When can duration matching help?
3. What can short vintage panels tell us about market exposure and abnormal performance separately?

Use those questions in the same order in the method, Monte Carlo and application sections. The introduction poses them, the method defines what would answer them, the simulations explain how to assess the answers, and the application shows how to interpret the evidence. [Current manuscript][draft] · [Harding et al., §§1–5][harding] · [Liu, §§3–4][liu]

## Length and depth

Aim for **roughly 30–34 double-spaced pages from abstract through conclusion, including main exhibits**. These are proposed budgeting ranges for our manuscript. The reference build places the start of the model at page 7 and the start of Monte Carlo at page 24. That makes the model and methods the first place to look for cuts. The public-versus-private opening can keep its space. [Reference manuscript build][draft-pdf] · [Revision plan, §0A][plan]

| Section | Working length | Depth in the main text |
| --- | --- | --- |
| Abstract | One paragraph, about 120–150 words | The problem, contribution and scope of the evidence in plain language. |
| Introduction | 4–5 pages | Public-versus-private motivation, a short cash-flow pricing bridge, three questions and the contribution in relation to the closest literature. |
| Model and methodology | 12–14 pages combined | About 3–4 pages for the model and motivating example, then 9–10 for the method, identification and inference. Keep the essential equations and formal statements. |
| Monte Carlo | 5–6 pages including exhibits | A concise common design and one primary exhibit for each question, with a short explanation of what to read from it. |
| Empirical application | 6–7 pages including exhibits | One data setup, then the three answers in order. Give the interpretation at least as much attention as the description of the tables. |
| Conclusion | Half a page to one page | Two short paragraphs on the contribution, its scope and the remaining economic question. |

### How to narrow the current draft

- **Keep the narrative moving forward.** State the pricing setup once, use the two-fund example once in full, and give the reader a short callback wherever that example helps interpret an exhibit. Merge the extended estimator and inference inventories into one account of how the main analysis is done. [Draft, §§1–4][draft] · [Harding et al., §§1–3 and 5][harding]
- **Present fixed 12.5 years and a plug-in horizon within the same duration-matching subsection.** Explain the purpose of duration matching in the introduction, define the implementations together in the methods, use one comparison to explain their roles, and give the application one primary specification. Put any full horizon profiles or implementation grids that duplicate the main comparison in the supplement. This allocation works whichever implementation the paper ultimately emphasizes. [Draft, §§3–5][draft] · [Massacci, §§3–5][massacci]
- **Give every exhibit a job.** Use shared exhibits for comparisons the reader needs to make side by side. Keep the assumptions readers need to interpret the main claims, along with any limitation that changes the reading of those claims, beside the relevant text. Use the supplement for proofs, longer derivations, full design grids and secondary diagnostics. If two paragraphs or exhibits do the same job, keep the one that is easier to read. [Harding et al., §§4–6][harding] · [Zhang et al., §§4–6 and Supplementary Materials][zhang]

## Abstract

Use a single paragraph with five moves. Establish the measurement problem, explain the obstacle, state the methodological contribution, name the forms of validation, and close with a scoped empirical takeaway once the manuscript’s evidence is final. Give each sentence one job. Use the words the reader will meet again in the introduction. Massacci makes the object of study clear before describing the tests, and Zhang et al. use the last part of the abstract to connect the method to an application. [Massacci, abstract][massacci] · [Zhang et al., abstract][zhang]

## Introduction

1. **Start with the valuation story.** Keep the listed-company example. A share price gives a market valuation for a bundle of projects. Many private holdings have observable cash flows and few reliable intermediate prices. A paragraph is enough to establish why the problem extends beyond private equity. [Draft, §1][draft]
2. **Explain the object before posing the econometric problem.** Use a short bridge in plain language. “For many private assets, investors observe when they contribute capital and when they receive distributions. Cash-flow pricing uses a public-market benchmark to discount those payments to inception. A benchmark that prices the cash flows equates the two present values in expectation. This gives us a way to learn about market exposure and abnormal performance.” Follow with the distinction between pooling inside a fund and grouping funds into vintages. [Draft, §§1–2][draft]
3. **Pose the three questions and answer each in a sentence at the level of the contribution.** Preview the two-fund example in words. Place related work near the question it helps define. Close the introduction with the roles of the simulations and application and, if helpful, one short roadmap. Harding et al. introduce a motivating example and return to it in the application. Wei uses a dedicated toy example to build intuition before formal development. [Harding et al., §1, Figure 1, and §5.3][harding] · [Wei, §2][wei]

## Model and methodology

Start with what is observed, what is estimated and the pricing restriction that connects them. Then use the two-fund example to make the problem concrete. Follow it with the general method in the same three-part order as the introduction, with inference as a compact final subsection. Let each part move from intuition to the minimum formal statement needed to support the contribution, then to one sentence on practical interpretation. [Draft, §§2–3][draft] · [Harding et al., §§2–3][harding] · [Virolainen, §§2–4][virolainen]

Keep equations that define the target, main procedure or conditions for interpretation. Explain assumptions where they first do work. Give the reader enough implementation detail to follow the analysis in the next two sections. Move proofs, extended case distinctions and complete derivations to the supplement. Use a transition at the end to name the questions that the finite-sample evidence needs to address. [Massacci, §§2–4][massacci] · [Zhang et al., §§2–4 and Supplementary Materials][zhang]

## Monte Carlo

Open with the common design in a short setup. Use question-based headings drawn from the introduction. In each subsection, state what the comparison is meant to establish, explain the design difference that makes it informative, and point the reader to the relevant part of the exhibit. Close with a short synthesis that explains how this evidence informs the empirical implementation. Put full parameter grids, extra comparators and secondary checks in the supplement. [Harding et al., §4][harding] · [Massacci, §§4.1–4.3][massacci] · [Liu, §§3.1–3.2][liu]

Borrow the organizational choices. Massacci names the question behind each experiment and gives the experiments a closing discussion that connects to the application. Liu gives point estimation and testing separate subsections. For our paper, that suggests a compact story organized by what the reader needs to learn from each exhibit. [Massacci, §§4–5][massacci] · [Liu, §§3–4][liu]

## Empirical application

Set up Buyout and Venture Capital together. Give readers a compact account of the data, which observations are comparable across methods and how to read the estimates. Then use the same three questions as the introduction and Monte Carlo. Introduce each exhibit with the comparison the reader should make, and follow it with the economic interpretation and its scope. Keep detailed sample construction and extra specifications in the supplement. [Draft, §5][draft] · [Harding et al., §5][harding] · [Liu, §§4.1–4.3][liu]

Liu states the questions up front and returns to them in the empirical summary. Zhang et al. distinguish the jobs of the main comparison and the diagnostic in the text surrounding their exhibits. For our application, make each table or figure advance one question and give the final empirical paragraph the job of bringing the three together. [Liu, §§4 and 4.3][liu] · [Zhang et al., §5.2, Table 4 and Figure 3][zhang]

## Conclusion

Use two short paragraphs. The first returns to the opening valuation problem and explains what the approach adds in the same order as the three questions. The second states the scope of the application and ends on the most natural next economic question. Keep the conclusion at the level of interpretation and use the main sections for individual estimates, implementation details and caveats that require explanation. Harding et al. close by revisiting the dependence assumption that matters for their contribution. Massacci closes by turning a methodological contribution into a question for future economic work. [Harding et al., §6][harding] · [Massacci, §6][massacci]

## What to borrow from the comparison papers

The four closest examples have different emphases. The table gives **printed section starting pages** from the local publisher copies. Sections can share a page. The page numbers show how the papers allocate space within their own layouts. Use the double-spaced budget above for our draft.

| Closest paper | Intro | Methods | Monte Carlo | Application | Conclusion | Editorial choice to borrow |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| [Harding, Lamarche and Muris, *Combining Instrumental Variable Estimators for a Panel Data Model with Factors*][harding] | 684 | 685 | 690 | 692 | 694 | Introduce one motivating example early and make it do work again in the application. |
| [Massacci, *Instability of Factor Strength in Asset Returns*][massacci] | 910 | 911 | 918 | 920 | 924 | Build the setup before the formal method. Use the simulation discussion to hand off to the application. |
| [Zhang, Pu, Lan and Feng, *Testing Alphas in Linear Factor Models*][zhang] | 1 | 3 | 7 | 12 | 14 | Give the introduction a clear progression from problem to method to contribution. Present the empirical comparison and diagnostic with distinct purposes. |
| [Liu, *Estimation and Inference for a Semiparametric Time–Varying Panel Data Model*][liu] | 956 | 957 | 962 | 963 | 966 | Use a compact simulation and a question-led fund application whose summary returns to the opening questions. |

The remaining papers offer narrower models for particular editorial choices.

| Paper | Editorial choice to borrow |
| --- | --- |
| [Wei, *Estimating Latent-Variable Panel Data Models Using Parameter-Expanded SEM Methods*][wei] | Place a worked example before the general method and keep it small enough to explain in one sitting. See §2. |
| [Virolainen, *A Statistically Identified Structural Vector Autoregression*][virolainen] | Give the scope of identification clear subheadings and keep extended sensitivity analysis accessible in the supplement. See §§3 and 5.3. |
| [Hafner, Herwartz and Wang, *Statistical Identification of Independent Shocks*][hafner] | Use one established application to carry the practical interpretation. Divide the supporting analysis into focused subsections. See §4. |
| [Mehrabani and Parsaeian, *Shrinkage Estimation and Identification of Latent Group Structures*][mehrabani] | Give a central implementation choice a defined place in the methods and use the supplement for extended support. See §§3.3–3.4 and 7. |
| [He, Luo, Liu, Mao and Zhou, *Identification of Latent Subgroups for Time-Varying Panel Data Models*][he] | Take the reader from the model to implementation, tuning and formal theory before asking them to interpret validation. See §§2–5. |
| [Wang, Weiergraeber and Xiao, *Identification of Dynamic Discrete Choice Models with Hyperbolic Discounting Using a Terminating Action*][wang] | Organize the theory around what the researcher observes and put step-by-step detail in an appendix. See §3 and Appendix C.1. |
| [Aguiar and Kashaev, *Identification and Estimation of Discrete Choice Models with Unobserved Choice Sets*][aguiar] | Give the applied comparison a clear economic question and explain the scope of comparisons with earlier work near the data discussion. See §5. |

[draft]: <../../tex/sdf_paper.tex>
[draft-pdf]: <../../tex/sdf_paper.pdf>
[plan]: <../revision_plan.md>
[harding]: <../similar_papers/Combining Instrumental Variable Estimators for a Panel Data Model with Factors.pdf>
[massacci]: <../similar_papers/Instability of Factor Strength in Asset Returns.pdf>
[zhang]: <../similar_papers/Testing Alphas in Linear Factor Models  A Portfolio Approach.pdf>
[liu]: <../similar_papers/Estimation-and-Inference-for-a-Semiparametric-Time-Varying-Panel-Data-Model.pdf>
[hafner]: <../similar_papers/ISBA_RP_2026-05.pdf>
[virolainen]: <../similar_papers/A Statistically Identified Structural Vector Autoregression with Endogenously Switching Volatility Regime.pdf>
[mehrabani]: <../similar_papers/202516.pdf>
[he]: <../similar_papers/IdentificationofLatentSubgroupsforTime-VaryingPanelDataModels1.pdf>
[wang]: <../similar_papers/ssrn_id4126360_code678999.pdf>
[aguiar]: <../similar_papers/ConsiderationSetsProject_july_upload.pdf>
[wei]: <../similar_papers/Estimating Latent-Variable Panel Data Models Using Parameter-Expanded SEM Methods.pdf>
