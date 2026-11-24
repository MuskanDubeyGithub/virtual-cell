# Niche-Effect-Simulator Blueprint: Project Plan

Oct 30, 2026 · @Niklas

## ToDos until the next meeting

**Next meeting:** Friday, 13 November 2026, 9:00.

**Work package**

By the next meeting, we aim to have a running simulation pipeline, from the scenario file to simulated cells. It covers milestones M1 to M4 (see below):

- [ ] [M1](#m1--scenario-file-prompt-templates-and-nbp-templates): scenario file, prompt templates and NBP templates
- [ ] [M2](#m2--gene-modules-for-each-state): gene modules for each state
- [ ] [M3](#m3--effect-sizes-then-distribution-parameters): effects and distribution parameters
- [ ] [M4](#m4--simulation-helpers-and-cli): simulator CLI
- [ ] Runs for a given scenario

**Notes**

- For M3, you can start by implementing only one of the two models (choose the one you think best suits the task; later on we can compare both).

## Goal and scope

A coding agent uses only its pre-training knowledge and the literature to author a **niche blueprint**** ****(****N****B****P****)**: a short Python script that says, for one cell type, which genes separate its niche states and how each gene's counts are distributed in each state. A CLI call then turns that NBP into simulated cells.

- **Niche state:** one environment the cell type can be in. Every scenario includes exactly one **baseline** state, and all other states are described relative to it. Two examples:
  - CD8 T cells in blood (baseline), in the gut lining, where most are resident memory cells, and in a tumour, where many are exhausted.
  - Macrophages in the lung, liver and brain (alveolar macrophages, Kupffer cells and microglia), which share a core program while each tissue adds its own. Any one tissue can serve as the baseline. A question could also be how do macrophages that were taken from the blood behave in the brain?
- **T****he a****gent wr****ites****:** state-specific gene modules plus a negative-control set, then effects against the baseline (log2 fold changes or, in the detection model, log odds ratios), then per-gene, per-state distribution parameters.
- **C****LI**** call ****f****or da****ta simu****lation****:** an AnnData with a chosen number of cells per state can be generated from the agent authored NBP.
- **Visualizations and summary statistics:** can be generated from the agent authored NBP (not yet designed). They can highlight the states and their changes in gene expression visually and quantitatively (high-quality, well-structured plots without too much of text documentation).&#32;

Different application scenarios:

1. **Tissue environments:** one cell type in different tissues (an interesting starting point).
2. **Perturbations:** a way to study how cells change their behaviour under different conditions. Besides scRNA-seq datasets that compare conditions, there are large-scale perturbation screens such as Perturb-seq, in which many different genetic perturbations are applied to cells of one cell type, mostly a cultured cell line, to study their effects. Such datasets form the basis for training models that predict perturbation effects, from neural networks to simple linear baselines.
3. **Spatial niches**** ****(****l****a****t****er on**** ...****)****:** Requires high-res spatial transcriptomics data. States are defined by the cell's neighbourhood in spatial transcriptomics data. This step comes last: gene panels and signal spilling between neighbouring cells add new sources of error.

**Note:** Maria, another PhD student in our lab who is leaving in December, is currently working on blueprints for perturbations. For now, we therefore focus mainly on niches: different tissues and spatial niches.

## Research aims (might be adjusted later)

| Aim | Question | The agent may use | Scored against | Milestones |
| --- | --- | --- | --- | --- |
| 1 · Literature only | How close does an NBP come to real data for a specific scenario, including which programs the states share, and how is the run-to-run variation of agentic authoring? | The literature, never data | A floor of random gene panels and a ceiling set by two independent datasets of the same scenario; agreement between repeat runs (run-to-run variation of the agent authored NBP) | M1–M5 |
| 2 · Literature plus scarce data | Can NBPs support in scenarios, where data is available, but the data is small and noisy? | The NBP and available data | Held-out donors, comparing data alone with data combined with the NBP as a prior | M6 |
| 3 · Zero-shot | How well does an NBP predict a new scenario: a new tissue, or a known perturbation in a tissue where it was never measured? | The literature, available data from another or a related context, never data from that context | Copying the measured response of the most similar profiled context, and the average response | M8 |

Aim 1 runs on published data and is partly circular: those data and their papers may be in the model's training data (ok for now). Aim 3 removes that circularity with data the model has never seen but this requires access to unpublished data (possible long-term goal).

## How to work with this project plan

Two kinds of agents appear in this project. The **authoring agent** writes the NBPs: it is what the project studies, and it only ever runs through the driver (see [Setup](#setup) and [M2](#m2--gene-modules-for-each-state)). The **coding agent** is the Claude Code session you use to build and analyse everything else. The rules below are for the coding agent. Export this plan as Markdown into your repository and copy the rules into a `CLAUDE.md` at its root, so that every session reads them. Authoring runs happen outside the repository in isolated mode, so they never see that file.

**Editing this plan**

- Agents never change this plan on their own: they propose a change, and it is made once you and your supervisor agree.
- Each agreed change makes a new version: re-export the plan into the repository, commit it with a message that says what changed and why, and tag the commit (`plan-v1`, `plan-v2`, …), so any two versions can be compared.

**Implementing features**

- Keep the code clean, structured and as simple as possible, as long as simplicity does not cost quality: correctness, statistical soundness or reproducibility.
- Avoid redundancy: reuse what exists before writing new code, and after each feature remove any duplicated code, constants or files.
- Use established, well-tested tools where they fit, such as scanpy for preprocessing, PyDESeq2 for differential expression and scvi-tools for embeddings. Write your own code only where none fits, such as the NBP templates and their simulators.
- Every feature comes with a test, and all tests pass before a commit.
- Keep the authoring agent blind: examples in the templates and the prompts use `<<EXAMPLE_*>>` placeholders instead of real genes, and nothing derived from data (gene lists, DE results) enters its inputs. Otherwise the runs measure the template, not the agent's knowledge.

**I****ssue****s in the**** pro****j****e****c****t**** ****p****lan**

- If part of the plan seems flawed or fails in practice, the agent does not work around it. It states the problem and the evidence, compares the alternatives (pros, cons, and the effect on the aims and the validation), and recommends one.
- A change to the plan must be scientifically sound: it rests on evidence from results or the literature, and it never weakens the validation, for example by changing a threshold or a metric after seeing results. An agreed change becomes a new plan version.

**Reporting results (a suggestion, not a rule)**

- HTML files work well as compact result reports for documentation and for discussion in meetings: one self-contained file per report, with text and (interactive) plots (for example Plotly figures, or a notebook exported to HTML), tagged with its date, milestone, git commit and plan version.

## Setup

The [blueprint-embedding-paper](https://github.com/NiklasBrunn/blueprint-embedding-paper) repository, the code for the blueprint-embedding preprint ([Brunn et al. 2026](https://www.biorxiv.org/content/10.64898/2026.07.07.737048v1)), already has a working pipeline in which a coding agent edits a fixed Python template, guided by a scenario file and a prompt template. Much of it can be recycled for the NBP. We work with Claude Code, so if reused, the Claude driver is the one to adapt first.

The code is on GitHub: <https://github.com/NiklasBrunn/blueprint-embedding-paper>. Clone it before you start; the table below gives the path of each part that can be recycled.

**What can be recycled**

| Available | Where in the paper repository | Recycle for the NBP |
| --- | --- | --- |
| Template, noref variant | `scripts/agentic_embedding/embedder_blueprint_noref.py` | The skeleton of both NBP templates, `niche_blueprint_nb.py` and `niche_blueprint_detection.py`: one marked edit point (`build_blueprint()` becomes `build_niche_blueprint()`), an API documented in per-method docstrings, frozen dataclasses for the specs, a check for leftover `<<EXAMPLE_*>>` placeholders, and `--describe`. The simulator replaces the embedding code. |
| Scenario config | `configs/scenario_config_*.jsonc` | The JSONC format with a comment per field, and `null` meaning unspecified, never filled with a default. Keep `species`, `age`, `sex` and `notes`; replace `tissue`, `celltype` and `condition` with `cell_type`, `baseline_state` and `states`. |
| Prompt template, noref variant | `prompt_templates/agent_prompt_blueprint_edit_noref.md` | The layout (task, scenario fields and rules, method, constraints, self-check with `--describe`, deliverable) and most constraints: edit only one function, write arguments as inline literals so the file can be parsed statically, leave no placeholder. Rewrite the task and method for the NBP. |
| Claude Code driver\* | `analysis/agent_edit_blueprint_claude.sh` with `--noref` | The run handling: a work directory per run with the session transcripts in `logs/`, parallel runs, a pinned model and reasoning effort, and isolated mode, which switches off auto-memory, `CLAUDE.md`, skills, plugins and MCP servers so nothing local leaks into a run. Replace the embed step with the simulate step. |
| Run summary and cost (if required) | `scripts/agentic_embedding/extract_run.py`, `extract_cost.py` | A `summary.json` per run of what the agent wrote, read by importing the edited file, plus tokens and wall-clock time from the transcripts. Adapt the fields to the NBP. |
| Run-to-run variability (if required) | `scripts/blueprint_variability_metrics/metrics.py` | How often genes and modules recur across runs, and pairwise Jaccard with bootstrap intervals, for the reproducibility part of Aim 1. Adapt it to modules per state. |
| Template tests (if required) | `tests/test_embedder_blueprint.py` | Tests of the specs, the API checks, `--help` and `--describe`. They were written for the cited template, so drop the ones about sources. |
| Data pipeline (if required) | `analysis/run_data_pipeline.sh` with `scripts/IO/load_*.py`, `scripts/data_qc/qc.py`, `scripts/data_preprocessing/preprocess.py` | Loading, QC and preprocessing into `.h5ad`, with the raw counts kept in `layers["counts"]`, which is what PyDESeq2 needs. Add a loader per scoring dataset. |
| Environment (if required) | `environment.yml` | Python 3.11 or 3.12 with scanpy, anndata and scvi-tools 1.x. Add `pydeseq2==0.5.4`. |

\* If you find a smoother way to run the agent you may replace the bash script.

**Starting point**

- **noref:** the agent draws on what it knows and on web search, but it does not have to back every gene with a reference, and the templates have no citation mechanism. The cited variant (`embedder_blueprint.py` with `add_resource`, the prompts without `_noref`, and a DOI check against Crossref) stays unused.
- **No refinement loop:** each NBP comes from one authoring run. The paper's Stage B loop, in which a discriminator agent rates the blueprint and a generator agent revises it under a regression guard (`--with-refine`, `agent_refine_blueprint_claude.sh`, `regression_guard.py` and the `discriminate` and `generate` prompts), stays unused. It is separate from the data-based refinement in M6.

Both can be added later if needed, but neither is required. Empirically, requiring references made authoring more costly and slower, and so did the refinement loop. So far, refinement has not measurably improved any metric, although the agents judged the refined blueprints to be qualitatively better.

## Missing components for the NBP

[Setup](#setup) lists what the paper repository provides. The four components below do not exist yet. Each item links to the milestone where it is built.

1. **Scenario.** Adapt the scenario config to niche and perturbation effects in one cell type: a `cell_type`, one `baseline_state` and further `states`, each with its own `tissue` and a one-line description ([M1](#m1--scenario-file-prompt-templates-and-nbp-templates)). A `perturbation` field per state follows in [M7](#m7--niche-and-perturbation-effects-together), and neighbourhood types from spatial data in [M9](#m9--spatial-niches).
2. **Prompt templates.** Adapt the noref prompt to the NBP task, with one prompt per model: in one session, the agent first writes the gene modules and controls, then the effects and distribution parameters. Each prompt names only its own model's API calls and has the agent run the template's checks after each step ([M1](#m1--scenario-file-prompt-templates-and-nbp-templates)).
3. **NBP templates.** One per model, independent of each other: neither names the other model, and the parts that name no model (modules, controls, gene checks, sampling and AnnData output) live in one common module that both import. Each must cover:
   - state-specific gene modules for the scenario, plus a control panel of genes expected not to change in any state, whose effect is fixed at zero ([M2](#m2--gene-modules-for-each-state));
   - signed effects of every module gene in every non-baseline state, relative to the baseline: log2 fold changes, or, in the detection variant, changes in the probability that a gene is detected, as log odds ratios ([M3](#m3--effect-sizes-then-distribution-parameters)). This assumes that the literature reports expression changes in relative terms, in the text as well as in figures and tables. Two models fit this: (i) the DESeq2 model, in which each gene's counts follow a negative binomial distribution and log2 fold changes between states are reported with p-values (commonly used in DEG analyses by biologists analyzing their data), and (ii) a simpler model in which each gene has a probability of being detected in each state, which also allows relative comparisons;
   - distribution parameters per gene and state, for simulating cells from the authored state distributions: (i) for the negative binomial model, a baseline mean and a dispersion per gene, from which the other states' means follow through the log2 fold changes; (ii) for the simpler detection model, only a baseline detection probability per gene, from which the other states' probabilities follow through the log odds ratios. They are given by the agent; values estimated from real data serve only as a comparison in M5 ([M3](#m3--effect-sizes-then-distribution-parameters));
   - controlled sampling: a chosen number of cells per state, split into pseudo-samples and drawn with a fixed seed into an AnnData that records how it was made ([M4](#m4--simulation-helpers-and-cli)). For (i) the negative binomial model, raw counts are stored; for (ii) the detection model, a binary detection matrix (1 = detected, 0 = not).
4. **Assessment metric**** ****c****an****di****dates**** ****(****s****t****i****l****l need****s to be ****discuss****ed****;**** ****b****e****l****o****w**** are s****uggesti****ons****)****.**
   - Run-to-run variation: how well repeat authoring runs on one scenario agree in genes, modules, signs and fold changes ([M2](#m2--gene-modules-for-each-state), [M5](#m5--validation)).
   - NBP versus data: where and by how much the NBP departs from a real dataset, at two levels. PyDESeq2 on pseudobulk counts shows which genes change, in which direction and by how much. Summary statistics per gene and state (mean, dispersion, zero fraction) compare the simulated and real distributions at each real cell's sequencing depth (M5). List the disagreements per gene and state (missed genes, extra genes, wrong signs, fold-change errors), summarise them with the metrics in [M5](#m5--validation). Simulated and real cells can also be embedded together, for example with scVI, correcting for a batch variable that marks each cell as real or simulated. If the real data already has batches, keep them and add all simulated cells as one further batch. scIB metrics then score how well simulated and real cells mix within each state and whether the states stay apart, and a UMAP coloured by state and by source shows the result. Use the intersection of the NBP genes and the genes from the real data. For the detection model, the simulated matrix is binary, which scVI's count likelihoods do not fit. Binarize the real data too (count above 0) and you can use PeakVI, the scvi-tools model for binary data built for scATAC-seq, with the same batch variable.
   - Data versus data: for two datasets of the same scenario, run the same analysis on both and measure how far they agree; if data is available, this can be the ceiling in [M5](#m5--validation) (if not we skip this step for now). Then score the NBP against each dataset, and check whether it matches the genes both datasets find better than those only one finds.

## Milestones

&#91;embedded content: milestone roadmap · 9 milestones in 3 phases\]

Each milestone ends with a check. Start the next milestone only when that check passes.

## M1 · Scenario file, prompt templates and NBP templates

Build the three inputs the agent works from, and test them with an NBP you write by hand before any agent runs.

**Tasks**

- [ ] Define the scenario schema in JSONC, as in the paper repository's scenario files: `species`, `cell_type`, `baseline_state`, `states`, optional `age` and `sex`, and free-text `notes`. Each state has its own `tissue` and a one-line `description`, so one cell type can be compared across tissues, for example blood and brain. `null` means unspecified and is never filled with a default.
- [ ] Write the two NBP templates, `niche_blueprint_nb.py` and `niche_blueprint_detection.py`. Neither names the other model; the parts that name no model go into one common module that both import, so nothing is written twice. The agent edits only `build_niche_blueprint()`; the API, validation, `--describe`, the checks and the simulator stay fixed.
- [ ] Write one prompt template per model (NB or detection), in the noref form (see Setup). In each, the agent first writes the modules and controls and runs the checks, then adds the numbers and runs the parameter checks. Never name both models in one prompt, and add a test that each prompt names only its own model's API calls.
- [ ] Write scenario files for two or three different real phase-1 scenarios for which we have access to single-cell data covering all their states.
- [ ] Write a toy NBP by hand, plus a unit test for every validation rule.

An illustrative scenario:

```json
{
  "species": "mouse",
  "cell_type": "CD8 T cell",
  "baseline_state": "blood",
  "states": {
    "blood":      {"tissue": "blood",      "description": "circulating cells"},
    "lymph_node": {"tissue": "lymph node", "description": "cells in a lymph node"},
    "brain":      {"tissue": "brain",      "description": "tissue-resident memory cells in the brain parenchyma"}
  },
  "age": null,
  "sex": null,
  "notes": null
}
```

**Done when:** the hand-written toy NBP passes `--describe` and the checks of each template, and the tests cover every validation rule.

## M2 · Gene modules for each state

The agent uses the literature to pick the genes that tell the states apart, grouped into named gene programs, plus genes it expects not to change.

- A **module** is a named gene program tied to one or more non-baseline states, for example an exhaustion program for the tumour state. It can mix genes that go up and genes that go down: direction is set per gene and state in M3, not per module.
- A gene may belong to more than one module.
- The **negative-control set** holds genes assumed not to change in any state, such as housekeeping genes and stable identity genes of the cell type.

**Gene coverage.** The agent may write only a limited number of genes, mostly the best-known markers of each state, while two tissues can differ in hundreds of genes. Recall in M5 is then at most the number of genes the agent wrote for a state divided by the number the data call for it. Once M5 runs, explore ways to push the agent to include more of the genes that change between states (if that becomes an issue), for example:

- **A minimum per state:** the prompt asks for at least a set number of genes per state, and a check enforces it. Watch for filler genes added only to reach the number.
- **Confidence tiers:** a core tier of genes the agent is sure of, plus an extended tier of genes it finds plausible. Score the tiers separately in M5.
- **A walk through gene classes:** the prompt goes through classes such as transcription factors, surface receptors, chemokines and cytokines, metabolic enzymes and antigen-presentation genes, and asks for each which of its genes change between the states.
- **An expansion stage:** a further prompt adds genes to the finished modules without changing those already there: other members of a pathway, targets of a state's key transcription factors, or genes from other studies' published signatures. The scoring datasets' own papers stay excluded, as in M5.
- **Pooled runs:** the union of the genes from the repeat runs, with the number of runs that named a gene as its confidence.

Each of these trades some precision for recall, so compare them on one scenario with the M5 realism metrics. The random-panel floor there has as many genes as the agent wrote, so a longer list does not win by its length alone. **In the beginning do not add such a rule.**

**Tasks**

- [ ] Add `add_module(name, states, genes)` and `add_negative_control(gene)` to the common module that both templates import. These names are a proposal.
- [ ] Add checks: gene symbols are valid for the species, no gene is both in a module and a control, every non-baseline state has at least one module, and the control set has at least 10 genes (a starting value to tune).
- [ ] Make `--describe` print the modules per state and the control set, so a person can check the biology at a glance.
- [ ] Run each authoring session in a fresh directory outside the repository, so the agent cannot read data, results or earlier runs.
- [ ] Run the agent up to five times (3-5) per scenario with a fixed model and reasoning effort. Record the number of genes per state, the gene overlap between runs (Jaccard), and the module overlap after mapping module names across runs to shared names with a small mapping table. Until M3 adds the numbers, these runs stop after the genes; from M3 on, the full sessions are the runs that count.

**Done when:** all runs give valid NBPs, and the gene overlap across the five runs is reported for each scenario.

## M3 · Effect sizes, then distribution parameters

M3 builds both models (but you can also start by choosing only one at first): (i) the negative binomial (NB) model and (ii) the detection model. Each model has its own template, prompt and authoring session, and neither names the other model. The session continues after the genes from M2: the agent first commits to effects against the baseline, then gives distribution parameters that reproduce exactly those effects. Separate sessions keep either set of numbers from being derived from the other; M5 and M6 then compare the two models. Each session picks its own genes, so the models are compared on the genes both picked; a numbers-only session for a fixed gene set stays an option if M5 needs a cleaner comparison.

**(i) NB model, step 1, log2 fold changes.** For every module gene and every non-baseline state, the agent gives a signed log2 fold change against the baseline. Negative controls are fixed at 0. This matches how papers report effects, so it is the easier judgement for the agent. The prompt asks for all fold changes jointly, so that their order and spacing across genes are plausible.

**(i) NB model, step 2, negative binomial parameters.** For each gene the agent gives the baseline mean (expected UMI count per cell at a reference library size, e.g. 10,000 UMIs) and a dispersion. The template derives the other means, so the parameters agree with the fold changes by construction:

```latex
\mu_{g,s} = \mu_{g,b} \cdot 2^{\mathrm{LFC}_{g,s}}, \qquad \operatorname{Var}(Y_{g,s}) = \mu_{g,s} + \alpha_{g}\,\mu_{g,s}^{2}
```

Here g is the gene, s the state, b the baseline and alpha the dispersion. This is the DESeq2 parameterisation, applied per cell. PyDESeq2 on pseudobulk counts estimates the same log2 fold changes in M5, but its means and dispersions describe summed counts across donors, so M5 compares the agent's means and dispersions with per-cell estimates instead. DESeq2 assumes one dispersion per gene across conditions, so start that way and allow a per-state dispersion only if M5 shows it is needed.

**Where baseline means and dispersions come from.** The agent gives them, so the simulation depends on the NBP alone. It may abstain for a gene, which then gets the median of the agent's values. `--check-params` flags values outside fixed plausibility ranges agreed in advance, so one implausible number cannot dominate. Values estimated from real data serve only as an optional comparison in M5.

**(ii) Detection model.** A one-parameter model: each gene has a probability in \[0, 1\] of being detected (count above 0) in a cell of a given state. **Step 1, log odds ratios:** for every module gene and every non-baseline state, the agent gives a signed log odds ratio of detection against the baseline; controls are fixed at 0. **Step 2, baseline detection probabilities:** given by the agent. The template derives the other states, logit p(g, s) = gamma(g) + eta(g, s), with gamma the baseline logit and eta the log odds ratio. At the reference library size the two models are linked, which M5 uses to cross-check them on the genes both sessions picked:

```latex
p_{g,s} = 1 - \left(1 + \alpha_{g}\,\mu_{g,s}\right)^{-1/\alpha_{g}}
```

**Tasks**

- [ ] Add each template's API calls: log2 fold changes, baseline means and dispersions in the NB template; log odds ratios and baseline detection probabilities in the detection template, e.g. `set_lfc(gene, state, value)`; the names are a proposal.
- [ ] Add `--check-params`: means and dispersions above 0, probabilities in \[0, 1\], controls at 0, and a flag for log2 fold changes and log odds ratios outside a range we agree on. The agent runs it itself and fixes what it reports before it finishes.
- [ ] Export a parameter table with one row per gene and state: module(s), control flag, log2 fold change, mean and dispersion (NB), log odds ratio and detection probability (detection), plus the baseline policy used.
- [ ] Run one full session per template (genes, then numbers).

**Done when:** every scenario has parameters for both models that pass the checks, with NB means that reproduce the log2 fold changes and detection probabilities that reproduce the log odds ratios.

## M4 · Simulation helpers and CLI

Each template has a fixed CLI that turns a finished NBP into simulated cells; nothing in this step is written by the agent. Possible calls:

```bash
python niche_blueprint_nb.py simulate --cells-per-state 2000 --seed 0 --out sim_nb.h5ad
python niche_blueprint_detection.py simulate --cells-per-state 2000 --seed 0 --out sim_detection.h5ad
```

- **NBP only:** the simulator draws every value from the NBP's parameters and reads no real data. Real data come in only in M5, for scoring.
- **Library sizes:** every cell is simulated at the reference library size the NB means are defined for (e.g. 10,000 UMIs), so depth does not vary between cells. If the joint embedding in M5 needs it, the NB template can get a parameter for the spread in depth.
- **Null genes:** the control genes, with zero effect in every state, are the null for the false-positive rate in M5. If they are too few for a stable rate, the template adds unnamed null genes that copy the controls' parameters, so these too come only from the NBP.
- **Pseudo-samples:** split each state's cells into a few pseudo-samples (e.g. three), so PyDESeq2 can run on pseudobulk counts in M5. Pseudo-samples drawn from one distribution lack donor-to-donor variation, so DE on simulated data is more confident than on real data; a per-sample variation parameter in the NBP can add it later, and M8 needs it.

The output AnnData records how it was made:

| Slot | Content |
| --- | --- |
| `layers["counts"]` and `X` | Simulated raw counts (NB model) or a binary detection matrix (detection model) |
| `obs` | `state`, `is_baseline`, `sample`, `library_size` |
| `var` | Gene, module(s), `is_control`, and per state the log2 fold change, mean, dispersion or detection probability |
| `uns["niche_blueprint"]` | Scenario, NBP file and its hash, agent model and effort, model variant, seed, cells per state, package versions, date |

**Tasks**

- [ ] Implement each template's sampler with NumPy's random generator: negative binomial draws in the NB template, Bernoulli draws in the detection template. NumPy's negative binomial takes n = 1/alpha and p = n / (n + mean), which gives exactly the mean and variance above.
- [ ] Implement each template's CLI with `--cells-per-state` (one number, or one per state), `--seed` and `--out`.
- [ ] Test that the same seed gives an identical file, and that per-gene means and zero fractions match the parameter table within sampling error.

**Done when:** both tests pass for every phase-1 scenario.

## M5 · Validation

First show that the simulator does what the NBP says, then measure how close the NBP is to real biology. Recovery only tests the code; realism is the scientific result.

| Check | Question | How | Metric |
| --- | --- | --- | --- |
| Recovery, NB model | Does the simulator inject the NBP's fold changes? | PyDESeq2 on pseudobulk counts, design `~state`, each state against the baseline | Correlation and sign agreement, recovered vs authored log2 fold change |
| Recovery, detection model | Does it inject the detection effects? | Binomial model per gene on detected cells out of all cells per pseudo-sample, with state as covariate | Correlation, recovered vs authored log odds ratio |
| False positives | Are the control genes left alone? | The same PyDESeq2 run | Share called differentially expressed at adjusted p below 0.05 |
| Realism | Does the agent's biology match real data? | PyDESeq2 on the preprocessed scoring dataset (pseudobulk per biological sample, all genes that survive preprocessing), each state against the baseline. A gene is up or down when adjusted p < 0.05 and \|log2 fold change\| > 1 | Precision and recall of the agent's up and down genes against these called genes, per state; sign agreement; ROC-AUC and PR-AUC |
| Shared and specific programs | Does the NBP get right which programs the states share and which belong to one state? | For every pair of states, the overlap of their up and down genes, in the NBP and in the scoring dataset | Correlation between the NBP's and the real pairwise overlaps |
| Effect sizes and parameters | Do the numbers the agent wrote match the real data? | Log2 fold changes vs PyDESeq2 estimates on the scoring dataset; baseline means and dispersions vs per-cell negative binomial estimates from the real cells of each state; optionally, the same simulation with baseline means and dispersions estimated from the scoring dataset shows how much of the realism gap comes from the agent's expression levels rather than its effects | Correlation and error per gene and state for log2 fold changes, baseline means and dispersions; zero fraction per gene, at each real cell's depth |
| NB versus detection model | Which model's authored numbers match the real data better? | Both models scored against the same called genes from the realism check; magnitudes each against their own estimate, on the genes both sessions picked: PyDESeq2 log2 fold changes, or log odds ratios from a binomial model per gene on detected cells out of all cells per biological sample. The link formula from M3 cross-checks the two models' numbers on the same genes | Per scenario, the difference between the models in precision, recall, sign agreement and effect-size correlation, with bootstrap intervals over genes |
| Joint embedding | Do simulated cells sit with real cells of the same state? | scVI on real and simulated cells over their shared genes, with the source (real 0, simulated 1) as batch variable; steps below | Accuracy of state labels transferred from real to simulated cells by nearest neighbours; mixing of the two sources within each state |
| Reproducibility | Do repeat runs agree? | Five or more authoring runs per scenario and model | Gene Jaccard; Spearman of fold changes on shared genes; module overlap after name mapping; whether genes that recur across runs are more often right |
| Data versus data | How far do two datasets of the same scenario agree, and how close is the NBP to each? | The realism analysis on both scoring datasets, with the same genes, preprocessing and thresholds | Between the datasets: overlap of called genes, sign agreement and fold-change correlation, which set the ceiling. For the NBP: the realism metrics against each dataset, computed separately for genes called in both datasets and genes called in only one |

**Joint embedding of real and simulated cells.** This tests whether the simulated cells look like real ones as a whole, not only gene by gene:

1. Intersect the NBP's genes (modules and controls) with the genes that survive preprocessing in the real data, and subset both datasets to that intersection.
2. Simulate as many cells per state as the real data has, so state proportions match.
3. Concatenate real and simulated cells and fit scVI with the source (real 0, simulated 1) as batch variable. The batch term absorbs global shifts between the sources, such as differences in baseline expression, which is acceptable here.
4. Transfer state labels from real to simulated cells with a nearest-neighbour classifier in the latent space, and measure how well the sources mix within each state.
5. Repeat with shuffled state labels on the simulated cells as a null; transfer accuracy should then drop to chance.

Batch correction can also hide real differences, so fit scVI once more without the batch variable and report both runs.

**Rules that keep the realism check honest**

- Score the agent's authored fold changes, not the recovered ones, so the simulator cannot change the realism number.
- Fix the thresholds (adjusted p and |log2 fold change|) before scoring and use the same ones for every scenario and model. Each scoring dataset needs at least two, ideally three, biological samples per state. Report agent genes that do not survive preprocessing separately; never drop them silently.
- Compare against two baselines. **Random panels:** random genes matched on expression level, as many as the agent chose. **Constant magnitude:** the agent's genes and signs, with every absolute fold change set to one value. If the second scores as well as the agent, its magnitudes carry no information beyond direction. Also measure a ceiling: how well the same contrast agrees between the two scoring datasets (data versus data), or between two donor sets of one dataset if only one exists. Report each realism score as the fraction of the way from the random-panel floor to that ceiling.
- Published datasets may be in the model's training data. Prefer data published after the model's training cutoff, unpublished data, or contrasts the original paper did not report. Keep the scoring dataset's own paper out of the agent's sources, and check the run transcripts, including the agent's web searches and fetched pages, for it.
- Compare depth-dependent quantities at the real cells' depth. The NBP's means and detection probabilities hold at the reference depth (e.g. 10,000 UMIs), while real cells vary. With s a real cell's library size over the reference size, the NBP predicts a zero count with probability (1 + alpha · mu · s)^(−1/alpha) in the NB model, and a detection with probability 1 − (1 − p)^s in the detection model (a Poisson approximation). Compare zero fractions and detection rates with these predictions; the simulator itself stays NBP-only.

**Tasks**

- [ ] Implement each check as a script that writes one CSV per scenario and run.
- [ ] Implement the joint embedding with scvi-tools 1.x (as pinned in the paper repository's `environment.yml`), including the shuffled-label null and the run without batch correction.
- [ ] Run the realism checks for both the NB and the detection model, on both scoring datasets. For each dataset, also write a table of disagreements per gene and state: missed genes, extra genes, wrong signs and fold-change errors.
- [ ] Write a one-page report per scenario, with a UMAP of the joint embedding coloured by state and by source.

**Done when:** each phase-1 scenario has a report covering all checks for both models, including their comparison.

## M6 · Literature plus scarce data (Aim 2)

The NBP should help most when only a few donors are measured. Measure that directly: combine the NBP with small subsets of real donors, and score every estimate on donors held out.

- **Dataset:** a phase-1 dataset with about ten or more donors per state.
- **Draws:** hold out a fixed set of donors for scoring. From the rest, draw 1, 2, 3 and 5 donors per state, many times each.
- **Truth:** PyDESeq2 on the held-out donors, never on donors that are in a draw.

Each draw gives four estimates of every state's fold changes:

1. **Literature only:** the NBP's fold changes, without data.
2. **Data only:** PyDESeq2 on the drawn donors.
3. **Combined:** the NBP as a prior for PyDESeq2. Either shrink each gene's estimate towards the NBP's fold change, or weight the tests by the NBP, as in IHW (see References). Weights fixed before the data are seen keep FDR control.
4. **Agent refinement:** the agent sees summaries of the drawn donors and gives a verdict per gene: confirmed, revised, refuted, newly found, or left unchanged because the data are too thin. Each gene is tagged as coming from the literature or from the data.

Plotting accuracy against donors per state shows what the literature is worth: the point where data alone overtakes the combination gives it in donors. A prior can bury genes the literature missed, so report gains on NBP genes and losses on all other genes separately. Also run the combination with a related public dataset of the same cell type as the prior; the NBP should beat it, or it only helps where no such data exist.

**Both models.** Run the curve for the NB and the detection model. For the detection model, every estimate uses a binomial model per gene on detected cells out of all cells per donor instead of PyDESeq2, on the drawn donors and, as the truth, on the held-out donors, so cells are never treated as independent replicates. The combination puts the prior on the log odds ratios. Both curves are read in the same unit, donors per state, so they show which model's literature is worth more.

**Tasks**

- [ ] Implement the donor draws and the four estimates for both models, each writing one CSV per draw.
- [ ] Implement the combination on PyDESeq2's fold changes and standard errors: a normal prior centred on the NBP's fold change, with its width estimated across genes. For the detection model, do the same on the binomial model's log odds ratios.
- [ ] Give the agent a fixed tool that returns per-gene summaries and DE tables for a draw, and log every verdict with its reason.
- [ ] Plot accuracy on held-out donors against donors per state for all four estimates and both models.

**Done when:** the curves for both models are reported for at least one dataset, including the point where data alone overtakes the combination, and we have chosen the model for phases 2 and 3, or kept both.

## M7 · Niche and perturbation effects together

Treat a perturbation as a second factor, so that one NBP describes niche effects, perturbation effects and, where needed, their interaction. On the log2 scale, the mean of gene g in niche n under perturbation p is:

```latex
\log_2 \mu_{g,n,p} = \log_2 \mu_{g,b} + \mathrm{LFC}^{\mathrm{niche}}_{g,n} + \mathrm{LFC}^{\mathrm{pert}}_{g,p} + \mathrm{LFC}^{\mathrm{int}}_{g,n,p}
```

The baseline b is the baseline niche without perturbation, where all three terms are 0.

**Tasks**

- [ ] Add a `perturbation` field per state, next to tissue (e.g. none, a knockout or a drug), and a perturbation factor to both templates. Interaction terms default to 0, and the agent sets one only where the literature reports it.
- [ ] Choose a public dataset in which the target cell type is perturbed in at least two tissues, with at least three animals or donors in every tissue-by-perturbation group, so at least 12 samples for a 2 × 2 design.
- [ ] Simulate a niche × perturbation grid and recover both main effects with a two-factor PyDESeq2 design, `~niche + perturbation`. Check whether version 0.5.4 also fits the interaction term; if not, fit one contrast per combination. Treat interaction estimates as exploratory unless the dataset has many replicates.
- [ ] Repeat the M5 realism checks for the perturbation effects. First check with finer annotation that the perturbation has not just changed which cells carry the label, for example by recruiting new cells.

**Done when:** both effects are recovered from simulated data, and realism is reported on at least one real perturbation dataset.

## M8 · Zero-shot prediction (Aim 3)

Test the NBP where it is meant to be used: in contexts nobody has profiled, scored on data the agent never sees and the model cannot know.

- **Test contexts**, best first: unpublished data from collaborators; data published after the model's training cutoff, with web search off; tissue × perturbation combinations held out from M7.
- **Not yet profiled:** before each run, search the literature for the context and record that it has not been profiled. A context that has been profiled belongs to Aim 1.
- **Comparisons:** the measured response of the most similar profiled context, copied over; the average response across profiled contexts; and an NBP refined on related contexts with the M6 tools. If the NBP cannot beat the copied response, it adds little.
- **Several contexts:** a single context is an anecdote.

**Tasks**

- [ ] Secure the test data early, and record when each dataset was generated or published.
- [ ] Run the literature check, then five agent runs per context with the settings from M2 and M3.
- [ ] Before opening the data, add the per-sample variation parameter to the NBP (M4), then use the simulator to predict which programs will be detectable with the planned number of donors, and write the prediction down. Without donor-to-donor variation, the prediction would be far too optimistic.
- [ ] Score with the M5 checks against the three comparisons, and test whether genes that recur across runs are more often right.

**Done when:** at least three unprofiled contexts are scored against all three comparisons.

## M9 · Spatial niches

Move from tissues to spatial niches: a state becomes a kind of neighbourhood found in spatial transcriptomics data, while the NBP templates and their simulators stay the same.

**Tasks**

- [ ] Choose a spatial dataset at near single-cell resolution (e.g. Xenium) with enough cells of the target type. Spot-based data such as Visium mix several cells per spot, which makes per-cell niches hard to define.
- [ ] Define niches from the data, for example by clustering each cell's neighbour composition, and pick one niche as the baseline.
- [ ] Add a `niche` field per state, next to `tissue`, and describe each niche by its composition (e.g. "next to tumour cells and fibroblasts"), never by its expression. The agent gets only these descriptions, never the data.
- [ ] Targeted panels measure a limited set of genes. Decide whether the agent picks only panel genes or whether only the overlap is scored.
- [ ] Repeat the M5 checks, with differential expression per niche on the spatial data.

**Done when:** one spatial dataset is validated end to end.

## Open questions

| Date | Milestone | Gap or problem, with evidence | Options | Decision and plan version |
| --- | --- | --- | --- | --- |
|  |  |  |  |  |

## References

- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
- Muzellec B, Teleńczuk M, Cabeli V, Andreux M (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi:10.1093/bioinformatics/btad547](https://doi.org/10.1093/bioinformatics/btad547)
- PyDESeq2 version 0.5.4, released 23 January 2026, needs Python 3.11 or later: [PyPI](https://pypi.org/project/pydeseq2/0.5.4/), [source](https://github.com/owkin/PyDESeq2), [documentation](https://pydeseq2.readthedocs.io/en/stable/). Pin it as `pydeseq2==0.5.4`.
- Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nature Methods* 13:577–580. [doi:10.1038/nmeth.3885](https://doi.org/10.1038/nmeth.3885)
- Lopez R, Regier J, Cole MB, Jordan MI, Yosef N (2018). Deep generative modeling for single-cell transcriptomics. *Nature Methods* 15:1053–1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)
- Gayoso A, Lopez R, Xing G, et al. (2022). A Python library for probabilistic analysis of single-cell omics data. *Nature Biotechnology* 40:163–166. [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w)
- Brunn N, Krißmer SM, Frosch M, Frick M, Prinz M, Binder H (2026). Coding agents author interpretable single-cell embedding models from the literature. *bioRxiv*. [doi:10.64898/2026.07.07.737048](https://www.biorxiv.org/content/10.64898/2026.07.07.737048v1)
- Code for the preprint: [blueprint-embedding-paper](https://github.com/NiklasBrunn/blueprint-embedding-paper)
