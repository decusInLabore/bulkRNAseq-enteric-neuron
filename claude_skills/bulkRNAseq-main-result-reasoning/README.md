# bulkRNAseq-main-result-reasoning

The closing chapter of a bulk RNA-seq report: what the experiment found, what it did not, and what would
settle the difference. Rules: `SKILL.md`.

Runs **last**, after every other chapter is computed, rendered and checked, and quotes only numbers read back
from the saved tables.

The procedure: restate the goal in the analyst's words; list what the data support with the numbers and group
sizes; attack your own headline (is the effect a property of the reference group? does the control behave?);
look up the effectors the recent literature names; place the result against two or three retrieved papers;
and tabulate what would answer each open question, marking those answerable from data already on disk.

| file | purpose |
|---|---|
| `SKILL.md` | the rules and the six-step procedure |
| `templates/review_chapter.qmd.template` | the chapter skeleton |
