# Reviewing a law module

You decide, for each registry entry of one law module, whether it says something
true and informative about the Julia code. Lean has already checked the proofs.
It has not checked that the statements are about GeoParams, and that is what you
are looking for. You must not be the author of the entries.

A *law module* is a Lean file under `lean/GeoParamsSpec/` that models Julia code.
`<Module>` is its path with dots: `CreepLaw.Dislocation` is
`lean/GeoParamsSpec/CreepLaw/Dislocation.lean`. An *entry* registers one theorem
as a property of the Julia code (`proven`), or as the disproof of a documented
property (`refuted`).

**Edit only `lean/reviews/<Module>.tsv`.** If something else is wrong, report it;
do not fix it.

## Input

- this file;
- the module, and the `GeoParamsSpec` modules it imports;
- its rows in `lean/registry.tsv`, after running the audit with
  `(cd lean && lake env lean Audit.lean)`, which also prints the `UNREGISTERED`
  theorems;
- its pin file `lean/pins/<Module>.txt`, the Julia source it models;
- the Julia source and docstrings themselves, and for a refuted entry the
  testset `refuted: <id>` in `test/`.

Do not read the author's summary or an earlier review of the module. Judge from
the sources.

## Verdicts

- `FAITHFUL`: the entry says something true and informative about the Julia code.
- `HOLLOW`: it is true for reasons unrelated to the code. It unfolds a
  definition, assumes its conclusion, or concerns something the code does not
  compute.

Answer every question below for each entry, with the Julia source open.
`FAITHFUL` needs every answer to be yes. When unsure, `HOLLOW`.

## Rubric

1. **Model.** Does each definition mirror the pinned method: same branches,
   comparisons, and formula? Does every `def` that stands for Julia code have a
   block in the pin file?
2. **Hypotheses.** Is each one guaranteed by the constructor, stated in the
   docstring, or an ordinary physical range? Quote it. Is none a restatement of
   the conclusion? The audit does not see hypotheses inside definitions or sets
   (`StrictMonoOn`, `Set.Icc`): are those sets non-empty and premises
   satisfiable? A parameter or flag fixed at one value inside a `def` is a hidden
   hypothesis whenever the constructor accepts other values for which the claim
   fails.
3. **Content.** Would the statement fail for a plausible wrong formula? Name one.
4. **Generality.** Does it quantify over parameters and state, unless it is about
   the defaults?
5. **Total functions.** Mathlib sets `x / 0 = 0`, `log 0 = 0`, and `√x = 0` for
   `x < 0`. Does the statement avoid points where Julia returns `Inf` or `NaN`,
   or throws?
6. **Refuted entries**, instead of 3 and 4: is the negated statement the
   documented promise, is the counterexample in the documented range, and does
   the testset reproduce it? `refuted` is only a transient state for a property
   that the documentation promises and the code violates; it ends when `src/` or
   the documentation is fixed. A documented quirk is a proven entry about the
   actual behavior, judged by 3 and 4.

Once per module: is any `UNREGISTERED` theorem a claim about Julia behavior that
should be an entry? If so, name it in your report. It has no row in the TSV.

## Output

`lean/reviews/<Module>.tsv`, with single tabs between fields (shown here as
`<TAB>`):

```
key<TAB><key>
id<TAB>verdict<TAB>reason
<id><TAB>FAITHFUL<TAB><reason>
<id><TAB>HOLLOW<TAB><reason>
```

- One row for each entry of the module, and no other rows.
- The verdict is exactly `FAITHFUL` or `HOLLOW`.
- The reason is one line without tabs. For `FAITHFUL`, quote the source of the
  hypotheses and name the wrong formula that the statement excludes; for a
  refuted entry, name the documented promise and the counterexample. For
  `HOLLOW`, give the number of the question that failed and why.
- The key ties the review to the exact text reviewed: the module, the modules it
  imports, and the pin files of all of them. Copy it from the `reviews`
  testset, which prints `stale review: <Module>, current key <key>` until the
  file carries it:

  ```sh
  julia --project=. -e 'using Pkg; Pkg.test(; test_args=["test_LeanManifest"])'
  ```

  Copy a new key only after reviewing the text that produced it.

Run the same command again when the file is complete. The `reviews` testset may
then report only `HOLLOW: <id>` for this module. A `HOLLOW` verdict is a valid
result; do not change it to make the test pass.

The audit may rewrite `lean/registry.tsv`: restore it with
`git checkout lean/registry.tsv` after the last check, and commit only your TSV.
