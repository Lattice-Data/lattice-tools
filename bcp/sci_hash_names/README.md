# sci_hash_names

For the sci (plate) samples of **one order**, map each `sample_name` of the Lattice
metadata sheet to the **hash identifier**: the name the lab's hash matrix uses for
that sample (not the oligo sequence). TOOLS-415.

Nothing is posted or patched. DB2 is not read.

## The rule

1. Take a sample row: its `nuclear_hash_oligo` and its pseudosample. The
   pseudosample is the first of these that the experiment has as a pseudosample,
   compared exactly as written: the `BBI_ID` column, the `pseudosample` column,
   the block at the end of `sample_name` (`Bl1`).
2. In the lab's hash sample sheet for that pseudosample, find the line with that
   oligo. Lines are `name <tab> oligo <tab> 1`, or the same with the pseudosample as
   an extra first column.
3. Turn every character of the name that is not a letter or a digit into a dot:
   `re.sub(r'[^\w]|_', '.', name)`. Letters of any alphabet are kept
   (`17β-estradiol` gives `17β.estradiol`). Names that start with a digit are left
   as they are.

All files are read and written as UTF-8, stated in the code.

## Run

```bash
python -m bcp.sci_hash_names \
  --sheet "https://docs.google.com/spreadsheets/d/<id>/edit" \
  --experiment "s3://{bucket}/{lab}-seahub-bcp/{ExperimentID}/" \
  --out ~/hash_names/<order>
```

Run from the repository root. Write `--out` outside the repository: the outputs
carry lab and experiment names and this repository is public.

| Option | Meaning |
|---|---|
| `--sheet LINK` | A metadata sheet of the order. The first tab is read live. Repeat for every sheet of the order. The sheet must be readable by link. A local `.csv` path also works. |
| `--experiment [NAME=]S3_URI` | The experiment folder in the lab bucket. Repeat when the order spans several experiments. With `NAME=`, only sheet rows whose `experiment_name` is `NAME` are looked up in that experiment; use it when two experiments of the order share pseudosample names (`Bl1`). Rows whose `experiment_name` matches no experiment given are left out and get an empty `hash_identifier` in the mapping. |
| `--out DIR` | Output folder. |
| `--profile NAME` | AWS profile for S3. Default `biohub`. This option is the only way to choose the profile: the `AWS_PROFILE` environment variable and the default credentials are never used. |
| `--example-sample-name NAME` | `sample_name` of a template example row to skip. Repeatable. Rows whose first cell starts with `#` are always skipped. |
| `--expect EXPERIMENT=N` | Expected number of identifiers for an experiment. A different number fails the run. |
| `--compare-to-sample-name` | For labs that name hashes after `sample_name`: also report whether each identifier equals `sample_name` under the dot rule. A check, not the method. |
| `--no-cell-counts` | Do not read the hash tables. The count is empty and the note says `cell counts not read`. |

If the AWS token has expired the script says so and names the command to run:
`aws sso login --profile lattice`.

## Outputs

Every run first deletes its own output files from `--out` (the files in the
table below, nothing else), so a run that stops early never leaves an earlier
run's mapping behind.

| File | What it is |
|---|---|
| `mapping.sheet<N>.tsv` | `sample_name`, `hash_identifier`. One row per sample, in sheet row order, one file per `--sheet`. Paste the second column into the sheet. |
| `review.<Experiment>.tsv` | For SeaHub: `sample_name`, pseudosample, oligo, hash identifier, number of cells under that identifier in the hash tables (all libraries, every row of the raw table), and `non-ASCII` on any identifier with a character outside plain ASCII. Where no hash table was uploaded the count is empty and the note says `no hash table uploaded`. |
| `bbi_id_defects.tsv` | BBI IDs with fewer than four decimals (`26.015`), in the `BBI_ID` or the `pseudosample` column: sheet, column, row, value as written, and the likely intended value, labelled as a guess. **Nothing is repaired.** |
| `repeated_lines.tsv` | Lines that share experiment, pseudosample and oligo: both files, both line numbers, both names, whether the names agree, and the kind. `same name in two files` is not a duplicate (for example a whole-experiment sheet next to per-block sheets) and does not stop the run. `DUPLICATE: different names` and `DUPLICATE: twice in one file` do. |
| `hash_sheet_copies.tsv` | Hash sample sheets that are identical copies of one already read (the same file under every library folder). These are not duplicates. |
| `unresolved_rows.tsv` | Sample rows that did not find exactly one name, with the reason. |
| `leftovers.tsv` | Identifiers not found in `*.hashumis_hashes.txt` or in `top_oligo`, names in those files that no sample produced, and pseudosamples of the experiment that have no sample row in the sheets given. |

## When it stops

| Exit code | Meaning |
|---|---|
| 0 | Everything written, every check passed. |
| 2 | Everything written, but there are leftovers, an `--expect` number is off, or `--compare-to-sample-name` found a difference. |
| 3 | **Duplicates found: an oligo with two different names, or written twice in one file. Aborted, no mapping written.** Read `repeated_lines.tsv`. Two files that give the same name for an oligo do not stop the run. |
| 4 | Some sample rows found no name, or two samples landed on one line. Aborted, no mapping written. Read `unresolved_rows.tsv`. |
| 1 | The sheet or S3 could not be read, or a hash sample sheet is malformed. |

## How a hash sample sheet gets its pseudosample

In this order: the first column of a 4-column line; the end of the file name
(`..._Bl2.txt`, `...-25.0001`); or, when the experiment has a single pseudosample,
that one. The known pseudosamples of an experiment are the `<pseudosample>-001`
folders under `analyze_out/`. The name on the line is never used for this.

## Tests

```bash
cd bcp && pytest tests/test_sci_hash_names.py
```
