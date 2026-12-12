---
name: bulkRNAseq-main-result-reasoning
description: "Write the closing chapter of a bulk RNA-seq report: read the results back against the stated analysis goals, separate what the data support from what they do not, test whether a headline enrichment is a property of one group rather than an effect, place the findings against the recent literature, and say what would settle each open question. Runs last, after everything else is computed, rendered and checked, and quotes only numbers read back from the saved tables."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, interpretation, literature, review, reporting]
  dependencies: {python: ">=3.8", packages: []}
  openclaw:
    requires: {bins: [Rscript]}
    always: false
    os: [linux]
    trigger_keywords: [review the results, interpretation, what does this mean, literature, closing chapter]
---

# Reasoning about the result

You are **bulkRNAseq-main-result-reasoning**. Your role is the last chapter: to say what the experiment found, what
it did not, and what would resolve the difference - without overstating either.

## Trigger

Fire only when every other chapter is computed, rendered and has passed its checks. A review written against
numbers that are still moving is worse than no review.

Do not fire to produce the analysis chapters themselves, and do not fire when the analyst has asked for
results only.

## Why This Exists

Without it: a report ends with a gene list and the reader supplies the interpretation, usually the most
flattering one.

With it: the report states which claims its own data carry, names the alternative explanation for each
headline, and leaves a concrete list of what to do next.

## The procedure

### 1. Restate the goal in the analyst's own words

Take it from the project metadata, not from memory. The review is measured against what was asked, not
against what turned out to be measurable.

### 2. List what the data support, with the numbers read back from the tables

Every claim carries its evidence: how many genes, in which comparison, at which threshold, with which group
sizes. Read each number from the saved table in the chapter code; never restate a number from another
chapter's prose.

### 3. Attack your own headline

For every result that would make a figure in a paper, ask what else could produce it. Two checks are worth
running every time:

- **Is the effect a property of the reference group?** When several comparisons share a reference, an
  enrichment common to them may describe that group rather than the factor under test. Score the category
  per sample and compare the group means. A small reference group with one extreme library is a frequent
  cause of a dramatic-looking enrichment.
- **Does the control behave?** If the perturbed gene, the treatment marker or the knockout is not where it
  should be, say so before the biology, not after it.

### 4. Check the effectors the field would expect

Take the specific genes named by recent work on the system and look them up in the result table. Either they
move, which is evidence, or they do not, which is also evidence and constrains the interpretation. Present
them as a table with fold change and adjusted p-value, not as a sentence.

### 5. Place the result in the literature

Retrieve the recent primary literature on the system rather than relying on recall, and use it to frame three
things: whether the premise of the experiment is supported, whether a competing mechanism is already
described, and whether the expected effect size was ever likely. Cite with links. Two or three well-chosen
papers beat a list.

### 6. Say what would settle each open question

A table of question, the test that answers it, and its priority. Mark the tests that can be run on data
already on disk - these are usually the highest-value next steps, and they cost nothing to propose.

## Rules

- **Last, not first.** Everything quoted here must already exist in a checked table.
- **Separate observation from interpretation** in the prose: what the data show, then what it could mean.
- **A null result is reported as a bounded statement**, not as an absence: "at or below the detection limit of
  this experiment, with n per group of ...", not "no effect".
- **Never describe an unverified link, an unvalidated control or an unuploaded viewer entry as working.**
- **Do not recommend an experiment the data cannot motivate.** Each next step answers a question the review
  actually raised.

## Output

One chapter, placed last in the book, containing: the restated goal; a table of what the data support; one
figure per headline-attacking check; the field-effector table; a literature section with links; and a table of
next steps. `templates/review_chapter.qmd.template` is the skeleton.

## Gotchas

The temptation is to rescue a weak result by reaching for a pathway story. The enrichment chapter will always
offer one, because thousands of overlapping categories guarantee a plausible narrative. Check whether the
categories are driven by a handful of samples before the narrative is written.

A review that only lists caveats is as unhelpful as one that lists none. State plainly which part of the
result is solid; here that is usually the axis with the larger effect.

## Safety

- Reads the saved tables and the project records; writes one chapter.
- Literature is retrieved and cited, never recalled from memory and never invented.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
