# Task

Write a niche blueprint for the cell type in `scenario.jsonc`: which
genes separate each of its states from the baseline state, by how much,
and how each gene's counts are distributed in the baseline state.
Record it by editing ONLY the `build_niche_blueprint()` function in
`niche_blueprint_nb.py`, and explain your choices in `notes.md` (see
Notes). Do not create or modify any other file, and write nothing outside
this folder: keep backups, scratch files and anything else you need inside
it, never in /tmp or another shared place.

## Scenario

`scenario.jsonc` defines the scenario. Fields:

| Field | Type | `null` means |
| --- | --- | --- |
| `species` | str | — (required) |
| `cell_type` | str | — (required) |
| `baseline_state` | str, one of the keys of `states` | — (required) |
| `states` | object: state name → `{tissue, description}` | — (required) |
| `age` | str | unspecified |
| `sex` | str | unspecified |
| `notes` | str | unspecified |

Rules:

- Treat `null` as unspecified; do not invent defaults to fill the gap.
- Every non baseline state is described relative to the baseline state.
- Stay within the scenario: this cell type, these states, this species.

## Method

There is no citation mechanism. Draw on what you know.
Work in four steps, in this order, within the one function.

1. **Gene modules.** For each non baseline state, register one or more
   named gene programs with `add_module(name, states, genes)`. A module
   is tied to the non baseline state(s) where it differs from the
   baseline. A module can mix genes that go up and genes that go down; a
   gene may belong to more than one module.
2. **Negative controls.** Register genes you expect NOT to change in any
   state with `add_negative_control(gene)`, for example housekeeping
   genes and stable identity genes of the cell type.

   Then run the gene check (see Self verification) before going on.

3. **Fold changes.** For every module gene and every non baseline state,
   give a signed log2 fold change against the baseline with
   `set_lfc(gene, state, value)`: +1 means twice as high as in the
   baseline, -1 half as high, 0 no change. Give 0 explicitly where a
   module gene does not change in a state. Decide all fold changes
   jointly, so that their order and spacing across genes are plausible.
   Negative controls are fixed at 0 and take no value.
4. **Baseline distribution.** For every module gene and every negative
   control, give the mean and the dispersion in the baseline state with
   `set_baseline(gene, mean, dispersion)`. The mean is the expected UMI
   count per cell at a library size of 10,000 UMIs per cell. The
   dispersion is alpha in Var = mean + alpha * mean^2. The means in the
   other states follow from your fold changes, so do not give them. If
   you cannot judge a gene, use `abstain_baseline(gene)` instead; it then
   gets the median of your other values.

Use the `NBBlueprint` API as documented in the per method docstrings in
`nbp_common.py` and `nb_model.py`.

## Constraints

- EDIT ONLY `build_niche_blueprint()`. No new helpers, classes, methods
  or top level definitions; no new imports.
- Every line in the function is a call `nbp.<method>(...)`, and all
  arguments are inline numbers, strings or lists of strings, with no
  local variables, loops or arithmetic. The harness parses the file
  statically.
- Use official gene symbols for the species, spelled exactly (symbols
  are case sensitive; aliases are not resolved).
- Replace every `<<EXAMPLE_*>>` placeholder in the skeleton.
- Do not use expression data of any kind; the blueprint
  comes from knowledge of the literature only.

## Self verification

After steps 1 and 2, run:

    python3 niche_blueprint_nb.py --scenario scenario.jsonc --describe

After steps 3 and 4, run:

    python3 niche_blueprint_nb.py --scenario scenario.jsonc --check-params

Each prints the blueprint or the checks and must end with
`Checks: all passed`. If a check fails, fix every reported problem in
`build_niche_blueprint()` and run it again. Warnings do not fail the
checks.

## Notes

Keep a file `notes.md` in this folder. After each of the four steps,
before you start the next one, add a section `## Step N: <name>` with:

- **Decided:** what you chose in this step, in a few lines.
- **Why:** the reasons, and which knowledge or sources they rest on.
- **Considered and left out:** options you weighed but did not take.
- **Unsure:** what you are least confident about, and why.

Write the section when you finish the step, not all at the end. Keep
each section short (about 10 to 20 lines). `notes.md` is read by people;
the harness does not parse it.

## Deliverable

An edited `niche_blueprint_nb.py` whose `build_niche_blueprint()` holds
the gene modules for every non baseline state, the negative controls,
a fold change for every module gene in every non baseline state, and a
baseline mean and dispersion (or an abstention) for every gene, and
passes `--check-params`; plus a `notes.md` with one section per step.
