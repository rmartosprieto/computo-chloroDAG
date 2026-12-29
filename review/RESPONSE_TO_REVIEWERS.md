# Response to the reviewers

**Paper 33** — *Causal inference of post-transcriptional regulation timelines from long-read sequencing in Arabidopsis thaliana*
Rubén Martos, Christophe Ambroise, Guillem Rigaill

We thank both reviewers for their careful reports, and the Action Editor for
handling the submission. This document answers the two reports.

Reviewer 266o reviewed the original submission; the revision of 1 October 2026
was written in response to that report, and Part A below recalls what it
changed, together with the further changes made since. Reviewer HRqB reviewed
that revision; Part B answers it point by point. Part C lists changes we made on
our own initiative. Part D states plainly what we have not done.

Section numbers refer to the present version of the manuscript. All quantitative
claims below are reproducible with the scripts in `comparisons/ablation/`
(Python standard library only); see `README_reprod.txt`.

---

## Part A — Reviewer 266o

### Conceptual points

**A.1 Temporal interpretation of causal DAGs (point 1).** We agree that edges in
a causal DAG encode causal effects and not, by themselves, a temporal order. The
manuscript now states early (Section 3) that each variable refers to a single
time point, that a complete temporal order is assumed to exist and to be
consistent across reads, and that acyclicity follows from it — the
*time-acyclicity* of Reisach et al., which we now cite. The step from effect
ordering to temporal ordering is made explicit rather than left implicit.

**A.2 Definition of the causal effect (point 2).** The reviewer is right that
Definition 3.1 does not coincide with Pearl's population-level causation, and in
particular that `P(B=1)` need not increase. We chose the second option offered by
the reviewer: the definition is kept, because the positivity requirement is what
orients the chronology, but the discrepancy is now stated explicitly in
Remark 3.2, which also positions the criterion relative to Suppes' *prima facie*
causation, as the reviewer suggested. It is presented as a modelling choice, not
as a claim about causation in general.

**A.3 "Actual cause" (point 3), and the status of Step 2.** The term has been
removed from the manuscript. More importantly, we accept the substance of the
objection: the output of Step 1 is already causal, and Step 2 is not a correction
of it. Step 2 is now introduced, in Section 4.2.2 and in the discussion, as a
**heuristic for interpretability**: it selects and ranks relations already
identified in Step 1 and adds no causal information.

### General requested changes

**A.4 Ablation without Step 2.** We ran the ablation study the reviewer strongly
recommended; it is reported in Section 5.2 with a table computed at render time,
and the code is in `comparisons/ablation/`. For each gene and method we compare
the unpruned Step-1 graph with the pruned chronology on the number of edges, the
coverage (share of event pairs ordered through transitive reachability), the
agreement with the reference chronology, and the Bayesian scores.

The result does not uniformly favour Step 2, and we report it as it is: pruning
preserves or improves the agreement with the reference chronology in 11 of 12
cases, but it reduces coverage (0.65 → 0.45 on average) and it does **not**
improve the BIC (Step 1 is better in 8 of 12 cases). This is precisely why Step 2
is now presented as a parsimony and readability heuristic rather than as a
fit-improving procedure.

**A.5 Section 4.2.** The section has been reorganised. We added a Model Selection
subsection and a Results Summary subsection, a step-by-step description of the
chronology construction, and, since the first revision, a pseudo-code algorithm
for the imputation and a detailed account of the effect estimation (see B.5
below, which was also requested by the second reviewer).

**A.6 PC returns a CPDAG; NOTEARS is thresholded.** Both points are now
addressed in Section 4.2.1. We state that PC learns a Markov equivalence class
and that we use one fully directed member of it, with a footnote making clear
that orientations not determined by the conditional independence information are
not interpreted as unique causal directions. For NOTEARS, the continuous
adjacency matrix is thresholded through the two-level stability selection
described in Section 5.1.

### Specific requested changes

- **Partial orders, causal Markov condition and faithfulness** are now stated
  early and prominently (Section 3).
- **Algorithm-specific assumptions** are stated in Section 4.2.1: the discrete
  BIC score for HC; the chi-squared conditional independence test for PC;
  linearity, non-Gaussianity and causal sufficiency for ICA-LiNGAM; a logistic
  loss for NOTEARS, which is why the equal-error-variance concern attached to the
  MSE loss does not apply here.
- **Line 28 — nature of the contribution.** Reworded: we now claim a new
  framework for chronological ordering, not a new causal inference framework.
- **Lines 68–72.** We now specify whether the classical methods cited use causal
  discovery for chronology learning, and state that they do not.
- **Lines 132–135 and 153.** The contrast with a causal DAG is made explicit, and
  we no longer suggest that a causal DAG yields a complete order. The reading of
  simultaneity is attributed to its source.
- **Line 322.** The role of Step 1 is no longer ambiguous; see A.3.
- **Remark 4.3.** The remark now explains that the tree is a *consequence* of
  keeping one incoming edge per outcome, not a structure imposed a priori, and
  acknowledges that the DAG of Step 1 already provides a partial ordering.
- **Line 496 — "computational" contribution.** Reworded as the reviewer
  suggested: the contribution lies in applying causal discovery in an innovative
  way to a nonstandard purpose.
- **Lines 497/498 — RCT analogy.** Softened. The estimates are now said to be
  "conceptually related" to intervention effects, conditional on the
  identification assumptions holding, with an explicit statement that this does
  not imply equivalence with experimental estimates.
- **Section 4.2.4.2 — MEC, LMC, Figure 13.** MEC and LMC are now introduced, the
  y-axis is described, and the meaning of "No. perm. in MEC" and of the Boolean
  outcomes is explained in the figure caption and in the accompanying remark.
- **Section 5.2 — inconsistent results.** We now acknowledge the variability
  across methods and explain that the four models are alternative
  causal-chronology models obtained under different structural assumptions, not
  four independent estimates of a single model.

**A.7 Figures 12 and 13 — box or violin plots, or error bars.** This was the one
request of the first report that the October revision did not implement. It is
now done for the score comparison: Figure 12 reports **bootstrap distributions as
violin plots** instead of single-value bars. The reads are resampled with
replacement (500 resamples), the structures and the imputed dataset being held
fixed, and every model is re-scored on each resample.

We display the *paired* difference between each model and the reference on the
same resample. This is a deliberate choice, and we think it matters: the
distributions of the raw scores are roughly 2.5 times wider than the
distributions of their differences and overlap heavily, so showing them
separately would have suggested that the models are indistinguishable, which the
paired comparison shows they are not. Both conclusions are stable across all 500
resamples — every causal model scores above the reference for *ndhD*, and below
it for *ndhB*. Remark 4.6 states the scope of this resampling: it quantifies
sampling variability only, and does not propagate the uncertainty of discovery or
imputation.

For Figure 13 we did not add error bars, because the quantity plotted is the
outcome of a permutation test rather than an estimate; a dispersion interval
around it would not have a defined meaning. We would of course follow the
reviewer's preference if a different display is wanted; see D.3 for a caveat
about this test that we prefer to raise ourselves.

### Corrections we found while preparing the revision

**A.8 Scoring on a common variable set.** While building the ablation we found
that the Bayesian scores had been computed with `DiscreteBayesianNetwork(edges)`,
which silently drops isolated events. Models were therefore scored on different
variable sets, which mechanically favours the model with fewer variables. All
scores are now computed on the full set of events of the gene, as stated in
Remark 4.5, and `Tables_Scoring/*` has been recomputed.

This changes a conclusion of the submitted paper, and we think it important to
flag it rather than let it pass. For *ndhD* the conclusion is unchanged: all four
causal models outperform the reference on both BIC and log-likelihood. For
*ndhB*, **the reference chronology is now the best model**; the previously
reported advantage of NOTEARS on *ndhB* was an artefact of the variable-set
mismatch. The abstract, the introduction and the discussion have been corrected
accordingly, and no longer claim that the causal models consistently outperform
the reference.

**A.9 NOTEARS / *ndhD*.** We found an inconsistency between the stored
chronology and the model actually scored. The stored graph has been replaced by
the correct one, which is the top-1 effect selection of the NOTEARS relations and
reproduces the reported score.

---

## Part B — Reviewer HRqB

We thank the reviewer for a report that is, in our view, aimed at exactly the
weakest parts of the pipeline.

**B.1 Sensitivity to the imputation; can a few poorly imputed values perturb the
inference?** This is a fair concern and we have only a partial answer.

What we can report is the following. The imputation converges quickly: the
network stabilises by the second iteration. The choice of the *initial* imputer
has little influence on the final structure — a simple mode imputation yields the
same network (Remark 4.1). And the scores of the resulting models are precisely
determined by the available reads: Figure 12 shows that the comparison with the
reference is unchanged across all 500 bootstrap resamples.

What this does not do is propagate the uncertainty of the imputation into the
learned structure, because the resampling holds the completed dataset fixed. A
full answer requires rerunning imputation and discovery on each resample and
measuring how often each edge survives. We agree this is the right experiment; we
state in Remark 4.6 that it has not been done and what it would require. See D.1.

**B.2 A tolerance on the ACEs instead of positivity alone.** We agree that
positivity alone is permissive, and we have followed the reviewer's suggestion,
including the suggestion of calibrating the tolerance on the noise of the
procedure. The new Section 5.3 replaces the selection rule by

> keep the strongest incoming relation among those with estimated effect above τ

and reports the result over a grid of τ. For the data-driven value the reviewer
asked for, we use the **largest absolute placebo effect** observed in the
refutation analyses of Section 4.4.2.1: under the placebo refuter the treatment
is replaced by an independent variable, so the effects it produces measure, on
these data, what an estimate indistinguishable from noise looks like. This gives
τ = 0.0048 for *ndhB* and τ = 0.0020 for *ndhD*.

The outcome is reassuring but not vacuous. At that tolerance, 10 of the 12
chronologies are unchanged. The only modification is the removal of a single
relation, `ndhB_97016 → ndhB_96439`, from the NOTEARS chronology of *ndhB*, in
both variants of that gene; its estimated effect is 0.0012, below the largest
placebo effect measured on the same gene. So the reviewer's intuition identified
a real, if isolated, weak point. We also report, as we think we should, that the
margin is not always comfortable: the smallest surviving relation exceeds the
tolerance by a factor of less than two, and 8 of the 75 retained relations lie
below 0.05, even though the median retained effect is 0.24, some sixty times the
tolerance. Section 5.3 therefore recommends applying such a tolerance and reading
the few near-threshold relations with corresponding caution.

As a by-product, this implementation reproduces the twelve published chronologies
exactly at τ = 0, which independently validates our reimplementation of Step 2.

On the first half of the question — confidence models for the imputed values that
transfer to the ACEs — we have not done this; see D.1.

**B.3 A sensitivity analysis of the pipeline, with more detail in Section
4.4.2.1.** Section 4.4.2.1 has been substantially expanded. It now describes the
three refutation procedures used (data-subset, random-common-cause,
placebo-treatment), defines the symmetric relative discrepancy used to compare
the original and refuted estimates, and reports a summary table (Table 3)
computed at render time from the per-relation results, with an interpretation for
each gene. Section 5.3 (B.2) and Figure 12 (A.7) add two further sensitivity
analyses, to the selection rule and to the sampling of reads.

We should also answer a question the reviewer did not ask but which the table
invites, namely why the analysis covers 65 of 96 relations for *ndhB* and 18 of
34 for *ndhD*. Checking the stored results, the pattern is exact over all 239
relations of the study: **refutation results are present for every relation that
has a mediator, and absent for every relation that has none.** The untested
relations are therefore not an arbitrary subset but precisely the unmediated
ones. We will state this in the manuscript.

**B.4 Biological validation.** We agree with the reviewer that this is the
missing piece, and we want to be straightforward about it: the validation
reported in the paper is statistical throughout. Agreement with the reference
chronology is a comparison between two models of the same observational data, and
it establishes the biological validity of neither. We have added a sentence
making that explicit at the end of Section 4.4.1, so that the comparison is not
read for more than it is.

We have not been able to provide experimental validation within this revision.
What we have added instead, at the end of Section 5, is a concrete account of the
two experiments that would provide it, so that the claim is at least falsifiable
in practice. First, the models predict interventional quantities and the
corresponding interventions are feasible: editing of a given plastid site depends
on site-specific nucleus-encoded factors, so a loss-of-function mutant of the
factor responsible for event A approximately implements do(A = 0), and long-read
sequencing of *ndhB* and *ndhD* in such mutants would let the observed frequency
of each event B be compared with the predicted `P(B=1 | do(A=0))`. Priority would
go to relations with large estimated effects and to those on which the four
algorithms disagree, since the latter would discriminate between competing
models. Second, time-resolved data — metabolic labelling of newly synthesised RNA
followed by a chase, or a developmental series — would reveal the order in which
events are actually acquired, and so test the temporal reading of the DAG
directly, independently of any reference model.

We would rather present this as future work than overstate what the present
comparison shows.

**B.5 Clarification of the EM algorithm and of the ACE estimation; pseudo-code;
do-calculus.** Done, and we thank the reviewer for pressing on this, since both
passages were indeed too vague.

Section 4.1 now gives the initial imputation precisely (`IterativeImputer` with
logistic regression, at most 10 iterations), describes the iterative step
explicitly — the CPDs are estimated with a Bayesian estimator under the K2 prior,
each originally missing entry is updated from the CPD of its variable marginalised
over its parents, ties are broken at random, variables absent from the learned
network are left unchanged — and states the stopping rule (the proportion of
discrepancies between successive edge lists falling below 1%, or a maximum number
of iterations). This is followed by the **pseudo-code** the reviewer asked for.
We have also corrected the description of the procedure: it is iterative and
inspired by EM, but it is not an EM algorithm in the strict sense, since it
propagates point estimates rather than posterior distributions; Remark 4.2
explains this and why belief propagation, which would be the principled
alternative, did not change the resulting structure in our experiments.

Section 4.2.2 now describes the estimation in four explicit steps: the ordered
pairs considered, the identification of the total, natural direct and natural
indirect effects, the estimators actually used
(`backdoor.linear_regression` for the total effect and
`mediation.two_stage_regression` for the direct and indirect ones), and the
filtering rule. A footnote explains the **backdoor criterion** and states that the
adjustment sets are obtained from the learned DAG. A further footnote documents a
safeguard that we prefer to make visible rather than leave in the code: because
the effects are estimated by linear regression on binary variables, an estimate
can fall outside the admissible interval [−1, 1], in which case we replace it by
one obtained through Bayesian network inference using the same adjustment set.

We have not added material on the **frontdoor** criterion, as it is not used in
our analysis; see D.2.

---

## Part C — Other changes

- The **abstract** has been corrected to match the recomputed scores (A.8). The
  version currently displayed on OpenReview still carries the earlier claim.
- Two tables that were written as prose have been replaced by tables computed at
  render time from the committed CSVs, so that text and numbers cannot drift
  apart: the ablation table (Section 5.2) and the refutation summary (Table 3).
- Emphasis has been normalised: bold is now used only to open a paragraph or a
  list item, and italics for defined terms, pipeline steps and gene names.
- The repository ships the scripts for the ablation, the scoring, the bootstrap
  and the tolerance analysis; all use the Python standard library only and none
  of them reruns causal discovery, so the whole study reproduces inside the
  Computo environment.

---

## Part D — What we have not done

We prefer to list these explicitly rather than leave them to be discovered.

**D.1 Propagating the uncertainty of imputation and discovery (HRqB, B.1 and the
first half of B.2).** The bootstrap of Figure 12 holds the structures and the
completed dataset fixed. We have not rerun imputation and causal discovery on
each resample.

**D.2 The frontdoor criterion (HRqB, B.5).** Our estimands are identified by
backdoor adjustment, and no frontdoor adjustment is used anywhere in the
analysis. We documented the backdoor criterion, which is the one we used, and
preferred not to add a paragraph on a criterion the paper does not use. 

**D.3 No simulation study.** The method is evaluated on two genes without ground
truth. A simulation with a known chronology and controlled missingness would
address B.1, B.2 and the validation question at once. We did not undertake it
within this revision.

---

We hope these changes answer the reviewers' concerns, and we are grateful for
reports that led us to find and correct two errors in our own analysis.

Rubén Martos, Christophe Ambroise, Guillem Rigaill
