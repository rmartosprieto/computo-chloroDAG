# Review of Paper33 by Reviewer HRqB

- **Venue**: Computo (OpenReview), submission no. 33
- **Paper**: *Causal inference of post-transcriptional regulation timelines from long-read sequencing in Arabidopsis thaliana* (Martos, Ambroise, Rigaill)
- **Date**: 18 Nov 2026, 09:57 (modified: 18 Nov 2026, 09:59)
- **Version reviewed**: revised version of 1 Oct 2026. The section numbers cited (4.2.2, 4.4.1, 4.4.2.1) are those of the revision.
- **Action Editor**: Mathieu Carrière
- Text copied from OpenReview on 21 Dec 2026.

## Official comment by the Action Editor (Mathieu Carrière, 18 Nov 2026, 10:01)

> I first want to apologize for the long time I took in processing your work. I had a very difficult time finding a second reviewer. I also want to thank the authors for already proposing a revision of their initial article.
>
> We can now proceed to reviewing the revision and discussing . @Reviewer 266o: you should be able to access the author's revision of their work in their supplementary material

---

## Summary Of Contributions

The authors propose a way to infer chronologies from transcriptome datasets using robust causal inference. Their approach (combined with existing causal discovery algorithms) allows to produce chronologies which exhibit better fitting scores to the data than the reference chronology of Guilcher et al.

## Strengths And Weaknesses

I think the writing and objectives are quite clear, even for a non-expert in the field like myself. The proposed methodologies seem natural and original, and the use case is well described.

The main issues that I currently see in the manuscript rather deal with 1. some missing details in the exposition, 2. the sensitivity analysis, and 3. biological validation (see my comments below).

## Requested Changes

Even though I am not an expert on causal inference, I still have the following comments for your work:

1. The first question I have is how to deal with uncertainty. As far as I understand, the proposed method works by first jointly imputing missing values and estimating a DAG. I was wondering about the sensitivity of the approach with respect to these steps: can a few poorly imputed values completely perturb the subsequent inferences? Can it introduce some error or bias in the causal inference analysis?

2. Following on this first comment (I am not an expert so maybe what I am suggesting does not make sense), could some confidence models be proposed for the imputed values, and can these models transfer to, e.g., the ACEs computed in Section 4.2.2? These ACEs are, for now, selected solely based on positiveness, which sounds a bit too permissive: would instead imposing that they surpass some low tolerance score (induced by, e.g., numerical noise introduced by imputation) make the pipeline more robust?

3. Globally speaking, I feel like a sensitivity analysis (either with numerical experiments or discussed theoretically, or both) of the pipeline would probably be relevant. I guess this is partly what Section 4.4.2.1 does, but I would appreciate more details about it in the text.

4. The comparison to the reference model in Section 4.4.1 is interesting but what I could not identify is whether the proposed chronologies have biological meanings. Would it be possible to provide any experimental validation of the identified maturation timelines (based on some ground truth from the literature in biology) that goes beyond the comparison to another approach?

5. Some clarification of the EM algorithm and the ACE estimation methods could be useful, as I found these parts too vague or difficult to follow. Providing pseudo-code could help with this. More details about do-calculus (especially backdoor/frontdoor conditions) would also be useful.

(In the original, the comments are separated by `---` rather than numbered. Numbers 1–5 were added here to refer to them easily.)

## Broader Impact Concerns

N/A

- **Claims And Evidence**: Yes
- **Audience**: Yes
