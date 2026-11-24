# Rules for coding agents in this repository

Copied from NBP_project_plan.md, section "How to work with this project plan". The plan is the source; if the two differ, the plan wins.

**Editing this plan**

- Agents never change this plan on their own: they propose a change, and it is made once you and your supervisor agree.
- Each agreed change makes a new version: re-export the plan into the repository, commit it with a message that says what changed and why, and tag the commit (`plan-v1`, `plan-v2`, …), so any two versions can be compared.

**Implementing features**

- Keep the code clean, structured and as simple as possible, as long as simplicity does not cost quality: correctness, statistical soundness or reproducibility.
- Avoid redundancy: reuse what exists before writing new code, and after each feature remove any duplicated code, constants or files.
- Use established, well-tested tools where they fit, such as scanpy for preprocessing, PyDESeq2 for differential expression and scvi-tools for embeddings. Write your own code only where none fits, such as the NBP templates and their simulators.
- Every feature comes with a test, and all tests pass before a commit.
- Keep the authoring agent blind: examples in the templates and the prompts use `<<EXAMPLE_*>>` placeholders instead of real genes, and nothing derived from data (gene lists, DE results) enters its inputs. Otherwise the runs measure the template, not the agent's knowledge.

**Issues in the project plan**

- If part of the plan seems flawed or fails in practice, the agent does not work around it. It states the problem and the evidence, compares the alternatives (pros, cons, and the effect on the aims and the validation), and recommends one.
- A change to the plan must be scientifically sound: it rests on evidence from results or the literature, and it never weakens the validation, for example by changing a threshold or a metric after seeing results. An agreed change becomes a new plan version.

**Reporting results (a suggestion, not a rule)**

- HTML files work well as compact result reports for documentation and for discussion in meetings: one self-contained file per report, with text and (interactive) plots (for example Plotly figures, or a notebook exported to HTML), tagged with its date, milestone, git commit and plan version.
