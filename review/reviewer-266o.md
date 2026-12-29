# Review of Paper33 by Reviewer 266o

- **Venue**: Computo (OpenReview), submission no. 33
- **Paper**: *Causal inference of post-transcriptional regulation timelines from long-read sequencing in Arabidopsis thaliana* (Martos, Ambroise, Rigaill)
- **Date**: 11 Jun 2026, 12:25 (modified: 18 Nov 2026, 09:57)
- **Version reviewed**: initial submission (28 Mar 2026)
- **Action Editor**: Mathieu Carrière
- Text copied from OpenReview on 21 Dec 2026. The numbering 1–3 of the conceptual points was lost when the page was copied; it has been restored from the PDF (`../computo-chloroDAG/rapport.pdf`).

---

## Summary Of Contributions

The work proposes a new methodology for inferring the chronology of genetic regulation events in sequencing data. It builds on causal discovery to find an initial partial causal order, then retains the strongest causal links to derive a tree encoding the chronology. This method is contrasted with Guilcher (2021). An implementation of the method is evaluated empirically on a dataset of Arabidopsis thaliana using four different classical causal discovery algorithm.

## Strengths And Weaknesses

The central idea of finding a temporal order using causal discovery is convincing and presents an innovative use of causal discovery. The use-case is clearly presented and of practical interest. The empirical evaluation contains helpful robustness and sensitivity checks. The following weaknesses should thus be read under the premise that the idea presented in the work is fundamentally a good one, though it requires fixing in important aspects.

There are several conceptual issues. In general terms, the work uses a natural yet specific temporal interpretation of Causal DAGs that deserves a more thorough introduction (see 1. below). Moreover, the definition of a causal effect does not match the Pearlian framework used (see 2. below), and it remains unclear what motivates Step 2 in their three-step method. The paper appears to use causal inference for a sort of correction of the causal discovery results (see 3. below); this is highly nonstandard and should be presented as a heuristic. In addition, the experiment descriptions in Section 4 are hard to follow in their current form.

1. Edges in causal DAGs encode causal effects by definition, not a temporal order (see Pearl 2009 Causality, Section 2.8). The author's temporal interpretation is natural, but goes beyond the typical nontemporal reading of causal DAGs (cf. Reisach 2026 The Case for Time in Causal DAGs).
2. As stated, Definition 3.1 is incompatible with Pearlian causality. In Pearl's framework, population-level causation is a difference in the probability distribution of one variable under intervention on another. The value of P(B=1) does not have to increase.
3. There seems to be a misconception around the idea of an "actual cause". The result from Step 1 of the algorithm should already be causal edges that should need no further processing by causal inference or effect strength thresholding. Any further processing should thus be motivated and justified.

## Requested Changes

### General changes (broader in scope)

- Definition 3.1 should be changed to reflect a Pearlian definition of causation if possible. I imagine that this change may require changing the algorithm accordingly and re-evaluating. If the authors really want to stick to the current definition they should highlight the discrepancy (for reference, their current version is closer to "prima facie" causes in Suppes (1970) than to Pearl).
- State clearly that each variable refers to a single time point, and acyclicity is therefore a result of a complete time order, which is assumed to exist and to be consistent across samples (cf. "time-acyclicity" in Reisach 2026). Line 204 does something in that direction, but this should be a prominent early point.
- Motivate and justify step 2 (causal inference) in your framework. Why do we not simply take the partial order of the DAG learnt in step 1? Why only keep the strongest effects and why do we want a tree? I strongly recommend performing an ablation study of the method without step 2.
- Section 4.2 is very hard to follow, and needs additional clarification. I'd recommend substantial adaptations in this section.
- The PC algorithm returns a CPDAG, not a DAG. How do you address this? NOTEARS doesn't return a DAG either (typically the adjacency matrix is thresholded in some way to get a DAG). How do you address this this?

### Specific changes

- State clearly and early that DAGs impose partial orders
- The general assumptions for causal discovery (causal Markov and Faithfulness) should be stated prominently and early.
- The specific assumptions of the algorithms should be stated. For example, most PC implementations use linear independence test, the MSE loss in NOTEARS assumes equal error variances, etc.
- Line 28: In my view, the work a new framework for chronological ordering, not a new causal inference framework.
- Line 68-72: Specify if these other classical methods use causal discovery for chronology learning similarly to this work.
- Line 132-135: Contrast this explicitly with a causal DAG, where edges denote causal effects, then say that you take this effect ordering to be a temporal ordering (this is not self-evident).
- Line 153: Causal DAGs do not give a complete order either. Is the "simultaneous" interpretation something you add, or is it taken from Guilcher (2021)?
- 4.2.1 "Actual cause": the concept of actual causation is something else in the literature. Either rename, or make clear that this is not what you mean.
- Line 322: if it is unclear whether these edges reflect true causal relationships, then what exactly did step 1 do? Justify why this post-processing of step 1 is needed or beneficial.
- Remark 4.3: Why would we want a tree? A DAG already gives a partial ordering.
- Figures 12 and 13: I recommend using box or violin plots (or at least to show error bars)
- 4.2.4.2: Many details are missing. MEC and LMC are not introduced in the paper. What is the y-axis in Figure 13? What is "no perm in MEC"? What do the True/False values refer to?
- Line 496: I do not view the contribution as being primarily computational. To me it consists in applying causal discovery in an innovative way and to a nonstandard purpose (chronology).
- Line 497/498: Claiming that the estimates are analogous to an RCT is too much. This is an idealization if all assumptions are met.
- 5.2: The results look very inconsistent, may be worth acknowledging with a pointer to 4.2.4

## Broader Impact Concerns

None.

- **Claims And Evidence**: Yes
- **Audience**: Yes
