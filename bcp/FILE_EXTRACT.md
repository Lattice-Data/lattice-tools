## File extract

Extract S3 metadata for **FASTQ.gz**, **CRAM**, **Cell Ranger and STARsolo h5**, and **Scale h5ad** matrices, plus the STARsolo pipeline's **trimmed FASTQs**. Part of BCP tooling under `bcp/file_extract`.

Requires AWS credentials with read access to the target bucket (standard `boto3` credential chain).

---

## CLI entry point

Run from the **`bcp`** directory:

```bash
cd bcp
python -m file_extract --help
python -m file_extract fastq --help
python -m file_extract cram --help
python -m file_extract trimmed_fastq --help
python -m file_extract h5 --help
python -m file_extract scale_h5ad --help
```

### FASTQ mode

Walk an S3 order prefix and emit one row per deliverable `.fastq.gz` with CRC64NVME and companion `-metadata.json` `read_count`, shaped into the Lattice submission sheets.

```bash
python -m file_extract fastq s3://example-bucket/path/to/ORDER \
  --lab example-lab \
  --cro-order ORDER \
  --is-pilot-order false \
  --sequencing-platform "Ultima Genomics UG 100"
```

| Flag | Description |
|------|-------------|
| `--lab` | **Required.** `example-lab` or `/labs/example-lab/` |
| `--cro-order` | **Required.** Order identifier written to `CRO_order` |
| `--is-pilot-order` | **Required.** `true` or `false` (case-insensitive) |
| `--sequencing-platform` | **Required.** e.g. `"Ultima Genomics UG 100"` |
| `--alias-namespace` | Alias namespace (default: the lab name) |
| `--out-dir` | Directory for the sheet TSVs (default: alongside `--output`) |
| `-o`, `--output` | Diagnostic TSV (default: `<order>_fastq_info.tsv`) |
| `--no-require-raw` | Don't require `/raw/` in the S3 key. Cannot be combined with `--resequencing-orders` |
| `--resequencing-orders` | Re-sequencing order folders, space- and/or comma-separated. See **Re-sequencing orders** below |
| `--resequencing-contains-new` | `true` or `false` (default `false`), only with `--resequencing-orders`: whether GroupIDs new to the main order get their own outputs (`true`) or are left out (`false`). See **Re-sequencing orders** below |
| `--workers` | Process pool size (default: min(64, n_files)) |
| `--retries` | Max attempts per transient S3 error (default: 5) |
| `--strict` | Exit 1 if any per-file CRC or metadata fetch fails, or if a `--resequencing-orders` entry matches no files |
| `-v`, `--verbose` | Debug logging |
| `-q`, `--quiet` | Disable progress bars |

**Three files per run:**

| File | Purpose |
|------|---------|
| `<order>_SequenceFile.tsv` | One row per file, in submission-sheet column order |
| `<order>_SequenceFileSet.tsv` | One row per set of files sequenced together |
| `<order>_fastq_info.tsv` | Diagnostics: per-file errors and lookup helpers |

**Diagnostic columns:** `filename`, `s3_uri`, `read`, `lane`, `size_bytes`, `crc64nvme_base64`, `read_count`, `crc_error`, `metadata_error`, `sample_dir`, `set_alias`

**Guardrails:** warns when R1 and R2 file counts differ, when R2 has no R1, when a set's R1 and R2 report different `read_count` (a truncation signal), when a file carries no read designator, and when `--cro-order` does not appear in the S3 prefix. Exits 1 on an alias collision, before any per-file request is spent. Suggests `--no-require-raw` when zero files match.

**Files outside `raw/`:** without `--no-require-raw`, a `.fastq.gz` that would otherwise be a deliverable but has no `/raw/` in its key is left out of every output. The run lists each one in a warning block printed right after the listing, before any per-file request, and repeats a one-line reminder in the final summary:

```
WARNING: 2 FASTQ file(s) were SKIPPED because they are not in a raw/ folder.
These files are NOT in any output:
  s3://example-bucket/path/to/ORDER/GROUP/processed/x_R1_001.fastq.gz
  s3://example-bucket/path/to/ORDER/GROUP/processed/x_R2_001.fastq.gz
To include them, re-run with --no-require-raw.
```

`_sample` and `unmatched` files are never deliverables and are not listed. At most 50 paths are shown, then `... and N more`. It is a warning only: the exit code is unchanged, even under `--strict`.

### CRAM mode

Walk an S3 order prefix and emit one row per deliverable `.cram` under `/raw/` with CRC64NVME and companion `-metadata.json` `read_count`. CRAMs are single-file, so each one becomes its own set with `run_cardinality` `single-end`.

```bash
python -m file_extract cram s3://example-bucket/path/to/ORDER \
  --lab example-lab \
  --cro-order ORDER \
  --is-pilot-order false \
  --sequencing-platform "Ultima Genomics UG 100" \
  --cram-slot trimmed
```

Takes every flag from FASTQ mode, plus:

| Flag | Description |
|------|-------------|
| `--cram-slot` | **Required.** `trimmed` or `untrimmed` — which SequenceFileSet slot the deliverable CRAM fills. Deliberately has no default: the S3 layout does not say whether a delivered CRAM is trimmer output. |

**Diagnostic columns:** `filename`, `s3_uri`, `size_bytes`, `crc64nvme_base64`, `read_count`, `crc_error`, `metadata_error`, `sample_dir`, `set_alias`

**Guardrails:** the FASTQ guardrails that apply, including the **Files outside `raw/`** warning for `.cram` files, plus warnings when only unmatched CRAMs are found (excluded from output) and when `.ucram` files are present. Unmatched CRAMs and `.ucram` files keep their own warnings and are not repeated in the outside-`raw/` block.

### Trimmed FASTQ mode

The Biohub STARsolo pipeline trims each raw CRAM into FASTQs in `{GroupID}/trimmed/` and, when those exist, aligns them instead of the raw reads (see **STARsolo layout** under H5 mode). `trimmed_fastq` writes a SequenceFile row for each one.

```bash
python -m file_extract trimmed_fastq s3://example-bucket/path/to/ORDER --lab example-lab
```

| Flag | Description |
|------|-------------|
| `--lab` | **Required.** `example-lab` or `/labs/example-lab/` |
| `--alias-namespace` | Alias namespace (default: the lab name) |
| `--out-dir` | Directory for the SequenceFile TSV (default: alongside `--output`) |
| `-o`, `--output` | Diagnostic TSV (default: `<order>_trimmed_fastq_info.tsv`) |
| `--workers` | Process pool size (default: min(64, n_files)) |
| `--retries` | Max attempts per transient S3 error (default: 5) |
| `--strict` | Exit 1 if any per-file CRC or metadata fetch fails |
| `-v`, `--verbose` | Debug logging |
| `-q`, `--quiet` | Disable progress bars |

**Two files per run**, named apart from the `fastq` mode's so running both on one order overwrites neither:

| File | Purpose |
|------|---------|
| `<order>_trimmed_SequenceFile.tsv` | One row per trimmed FASTQ, in SequenceFile column order |
| `<order>_trimmed_fastq_info.tsv` | Diagnostics: `filename` · `s3_uri` · `read` · `size_bytes` · `crc64nvme_base64` · `read_count` · `crc_error` · `metadata_error` · `group_id` · `derived_from` |

- **What matches:** `*.fastq.gz` directly inside a GroupID's `trimmed/` folder, excluding names with `unmatched` (any case). Unlike FASTQ mode, a `_sample` in the name is kept, since it can be part of a library stem. Subfolders such as `trimmed/fastqc/`, any `trimmed/` under `processed/`, and the trimmer's `.csv`/`.json` stats are skipped.
- **Enrichment:** CRC64NVME from S3 and `read_count` from the companion `-metadata.json`, as in FASTQ mode.
- **`derived_from`:** trimmed FASTQs are a product of the raw CRAM, not a new sequencing run, so each row's `derived_from` is that CRAM's alias, `["<namespace>:<stem>.cram"]`, where `<stem>` is the FASTQ name minus `_S1_L001_R1_001.fastq.gz`. The CRAM must be in the same GroupID's `raw/`. When it is not, the cell is left blank and the run warns.
- **No SequenceFileSet sheet.** The raw CRAM's set already describes the sequencing run.
- **One order per run**; there is no `--resequencing-orders`. Trimmed FASTQs sit in the order whose CRAM they came from, so run once per order.
- **Alias collisions** are refused before any per-file request, as in FASTQ mode.

---

## Submission sheets

Both sheets carry the full column list of their Lattice tab, including the server-written `#response`, `#response_time` and `uuid` columns as empty leading cells, so a run's rows **paste into the workbook at A2** without reordering. Rows are emitted in S3-key order with R1 next to its R2, and two runs over the same order produce identical files.

Alias arrays are written unquoted (`["example-lab:file.fastq.gz"]`). An unquoted array survives both a spreadsheet import and a raw-text paste; the quoted form only survives the former.

### SequenceFile

`#response` · `#response_time` · `uuid` · `aliases` · `lab` · `file_format` · `s3_uri` · `crc64nvme_base64` · `no_file_available` · `derived_from` · `status` · `submitter_comment` · `description` · `read_count` · `file_size`

| Column | Value |
|--------|-------|
| `aliases` | `["<namespace>:<filename>"]`, extension included |
| `lab` | `/labs/<lab>/` |
| `file_format` | `fastq` or `cram` |
| `no_file_available` / `status` | `FALSE` / `current` |
| `read_count` | From the file's companion `-metadata.json` |
| `file_size` | From the S3 listing |

A failed checksum or `read_count` fetch leaves the cell empty and records the reason in the diagnostic TSV, so a partial run still pastes cleanly.

### SequenceFileSet

`#response` · `#response_time` · `uuid` · `aliases` · `lab` · `library` · `run_cardinality` · `status` · `submitter_comment` · `description` · `CRO_order` · `is_pilot_order` · `read1` · `read2` · `read3` · `index1` · `index2` · `untrimmed_cram` · `trimmed_cram` · `sequencing_platform`

| Column | Value |
|--------|-------|
| `aliases` | `["<namespace>:<stem>"]`, the basename minus `_R<n>_<chunk>.fastq.gz` (or minus `.cram`) |
| `run_cardinality` | `paired-end` when R2 is present, `single-end` otherwise. R3 and index files occupy their own slots and do not change the term. |
| `CRO_order` / `is_pilot_order` / `sequencing_platform` | From the required flags |
| `read1` … `index2` | Member file aliases, **bare** rather than JSON arrays |
| `untrimmed_cram` / `trimmed_cram` | The CRAM's alias, per `--cram-slot` |

**One row schema covers both delivery formats; a single order never uses both.** The read slots and the CRAM slots share this sheet because one `SequenceFileSet` shape has to describe either delivery, not because one set mixes them. Delivery format is a per-library choice declared on the sequencing information form — `UG - FASTQ` or `UG - CRAM` — so an order arrives as one or the other, and only the matching subcommand finds anything. Running the other one against the same prefix matches zero files and exits before writing, leaving any existing sheets untouched.

One set per (sample directory, read stem), so separate lanes become separate sets.

**Chunked reads are rejected.** A delivery holding `_R1_001` alongside `_R1_002` for one lane is refused during planning, before any per-file request: those are two pieces of one read, a SequenceFileSet holds a single file per slot, and splitting them across two sets would claim two sequencing runs happened where there was one. Neither Novogene nor Psomagen is expected to ship split FASTQs, so this means something upstream changed. The error names each affected slot and its chunks; concatenate to one file per read and re-run.

### Columns left blank on purpose

- **`library`** links to a Library object whose alias is not derivable from the S3 layout: a sample directory `…/GROUP_003_003/raw/` may correspond to library alias `…:library-GROUP-003`, a mapping only the submitter holds. Fill it by lookup — the diagnostic TSV carries `sample_dir` (the directory naming the CRO group) and `set_alias` (the key into the SequenceFileSet sheet) for exactly this.
- **`derived_from`** (except in `trimmed_fastq`, where it names the raw CRAM), **`description`**, **`submitter_comment`**, **`uuid`** are left for the submitter or the server.

### H5 mode

Point at an order or library prefix, such as `s3://example-bucket/proj/AN00000001`. Chooses a pipeline per GroupID (see **Cell Ranger or STARsolo** below), matches that pipeline's h5 by name, fetches CRC64NVME, hashes each h5 into `md5sum` (see **Matrix md5sum** below), and introspects matrix shape (cell count, feature types). The output file is named from the last prefix segment, so that URI writes `AN00000001_h5_info.tsv`.

`sample` is the directory immediately under `per_sample_outs/` in the object key, so it stays correct when the prefix is the order or library directory. For a STARsolo h5, which has no `per_sample_outs/`, it is the GroupID. `library` remains the folder immediately before `processed/`.

For a Cell Ranger h5, `derived_from` is a JSON list of `{lab}:{fastq_filename}` aliases for the selected FASTQs in the sibling `raw/` of that `processed/` parent. Every h5 under one library directory shares that list. Selected FASTQs are `*.fastq.gz` files whose names do not contain `_sample` or `unmatched`. An h5 with no `processed/` segment, or a `raw/` with no selected FASTQs, writes `[]` and a warning. With `--resequencing-orders`, an h5 in the main order's TSV lists the FASTQs from `{GroupID}/raw/` in every order that has its GroupID; see **Re-sequencing orders**. A STARsolo h5 takes the FASTQs STAR actually read instead; see **STARsolo derived_from** below.

```bash
python -m file_extract h5 s3://example-bucket/proj/AN00000001 --lab example-lab
python -m file_extract h5 s3://example-bucket/proj/AN00000001 --lab example-lab --pipeline starsolo
python -m file_extract h5 s3://example-bucket/proj/AN00000001 --lab example-lab --no-introspect
python -m file_extract h5 s3://example-bucket/proj/AN00000001 --lab example-lab --no-introspect --no-md5   # CRC and listing only
python -m file_extract h5 s3://example-bucket/proj/AN00000001/cohort1_batch1_1 --lab example-lab --genome --metrics
```

| Flag | Description |
|------|-------------|
| `--lab` | **Required.** `example-lab` or `/labs/example-lab/`. Prefixes FASTQ aliases in `derived_from` as `<lab>:<filename>` |
| `-o`, `--output` | Output TSV (default: `<last-segment>_h5_info.tsv`) |
| `--pipeline` | `cellranger` or `starsolo`: which pipeline's h5 to extract. Default: per GroupID, the only one present; a GroupID with both stops the run. See **Cell Ranger or STARsolo** |
| `--target-filename` | h5 basename to match, for either pipeline (default: `sample_filtered_feature_bc_matrix.h5` for Cell Ranger, `filtered_feature_bc_matrix.h5` for STARsolo). For example `raw_feature_bc_matrix.h5` selects STARsolo's raw matrix |
| `--no-introspect` | Skip opening the h5: no counts. The CRC and `md5sum` are still written |
| `--no-md5` | Skip `md5sum`, which reads every h5 in full. Drops the `md5sum` and `md5_error` columns |
| `--genome` | Add `gene_counts_by_genome` JSON column |
| `--metrics` | Cross-check against sibling `metrics_summary.csv`. Cell Ranger only: a STARsolo row says so in `metrics_error` |
| `--workers` | Positive thread count (default: 8; 64 with `--no-introspect --no-md5`, when each file is one small request). The S3 connection pool is sized to this count |
| `--retries` | Attempts per transient S3 error, the first included; at least 1 (default: 5) |
| `--resequencing-orders` | Re-sequencing order folders, space- and/or comma-separated. See **Re-sequencing orders** below |
| `--resequencing-contains-new` | `true` or `false` (default `false`), only with `--resequencing-orders`: whether GroupIDs new to the main order get their own outputs (`true`) or are left out (`false`). See **Re-sequencing orders** below |
| `--strict` | Exit 1 if any per-file enrichment fails, the `md5sum` read included, or, with `--resequencing-orders`, if an entry matches no files or any h5 is skipped |
| `-v`, `--verbose` | Debug logging |
| `-q`, `--quiet` | Disable progress bars |

**TSV columns:** `library` · `sample` · `s3_uri` · `size_bytes` · `crc64nvme_base64` · `md5sum` · `derived_from`, then the introspection, `--genome` and `--metrics` columns when on, then one error column per step: `crc_error` · `md5_error` · `h5_error` · `metrics_error`, then `pipeline` (`cellranger` or `starsolo`), then `source_order` with `--resequencing-orders`.

#### STARsolo layout

The Biohub pipeline writes STARsolo output beside the CRO's Cell Ranger output:

```
{order}/
  starsolo_sample_map.csv                     order level, not a GroupID
  STARSolo/Run_<date>_biohub/                 order level: run_summary.csv, run_qc_flags.csv, MultiQC
  pipeline_info/                              order level
  {GroupID}/
    raw/                                      vendor delivery (CRAM or FASTQs)
    trimmed/                                  optional: FASTQs trimmed from the raw CRAM
    processed/cellranger/...                  CRO Cell Ranger output, when delivered
    processed/starsolo/Run_<date>_biohub/
      h5/filtered_feature_bc_matrix.h5        extracted by default
      h5/raw_feature_bc_matrix.h5             --target-filename raw_feature_bc_matrix.h5
      sj/sj_filtered_bc_matrix.h5             not extracted
      cellcalled/  star/  report/             star/resolved_run.txt feeds derived_from
```

Only the h5 matrices are in scope, as for Cell Ranger. The BAM (`star/Aligned.sortedByCoord.out.bam`), `star/Solo.out/`, the splice-junction matrix and the order-level QC CSVs are not extracted.

#### Cell Ranger or STARsolo

The pipeline that wrote an h5 is the folder right below `processed/`: `processed/starsolo/` is STARsolo, and anything else under `processed/` is Cell Ranger. Folder markers (keys ending in `/`, as the S3 console writes) count as neither. A GroupID can hold both, and their default names overlap (Cell Ranger count runs also write `outs/filtered_feature_bc_matrix.h5`), so the pipeline is chosen per GroupID, never by whichever file matches a name:

- **Without `--pipeline`:** a GroupID with only one pipeline under `processed/` uses it. A GroupID with both stops the run with exit 1, before any per-file request and with no output written, listing those GroupIDs and asking for `--pipeline`. Presence is judged by every file under `processed/<pipeline>/`, not only matching h5s.
- **With `--pipeline`:** only that pipeline's h5s are written. GroupIDs that have `processed/` output but none from it are counted in one warning and get no row.
- A GroupID whose `processed/starsolo/` holds more than one `Run_*` folder gets one row per run and a warning to keep only the one to submit. With `--resequencing-orders`, only the newest run's h5 is kept instead (see **h5: one h5 per GroupID across orders**).

#### STARsolo derived_from

A STARsolo h5's `derived_from` is the FASTQs listed on the `r1_files` and `r2_files` lines of its run's `star/resolved_run.txt`, each written as `<lab>:<basename>`, sorted and without duplicates. Those are the files STAR actually read: the `trimmed/` FASTQs when the pipeline trimmed, the `raw/` FASTQs otherwise, and FASTQs it pooled from sibling orders.

- **Values** are split on commas and on whitespace, and each path is reduced to its basename.
- **An h5 directly in `processed/starsolo/`**, not in a run folder, has no `resolved_run.txt` to read, so it is treated as below. Any folder there counts as the run folder, and its `star/resolved_run.txt` is read.
- **Missing or unreadable file, or no FASTQs listed:** `derived_from` is `[]`, never a guess from `raw/`, the run warns, and the h5 is listed under failures, so `--strict` exits 1.
- **Inputs not found in any order searched:** they stay in `derived_from`, and one warning per run names them. That usually means STAR pooled reads from an order not passed with `--resequencing-orders`.

**Optional introspection dependencies** (only needed without `--no-introspect`):

```bash
pip install h5py fsspec s3fs
```

### Scale h5ad mode

Point at a ScaleRna **rundate** directory (one level past `processed/`). Pairs rundate `samples.csv` barcodes to the Google Sheet `sample template` `RT_index` column, warns about control samples that have no pairing, and writes one TSV row per non-control `{rundate}/samples/*.h5ad` whose filename contains `QSR`, plus each `{rundate}/scaleplex/{sample}.QSR-#-SCALEPLEX.filtered.matrix/matrix.mtx.gz`.

```bash
python -m file_extract scale_h5ad \
  s3://czi-cro/project/order/processed/run_date/ \
  --lab example-lab \
  --metadata-gid <google-sheet-uuid> \
  --metadata-experiment RNA3_098 \
  --raw-subdirs s3://czi-novogene/lab/order/RNA3_098,s3://czi-novogene/lab/order/CHEM13-R096
```

| Flag | Description |
|------|-------------|
| `s3_uri` | **Required.** Rundate prefix, e.g. `s3://czi-cro/project/order/processed/run_date/` |
| `--lab` | **Required.** `example-lab` or `/labs/example-lab/` (the lab name prefixes `samples`) |
| `--metadata-gid` | **Required.** Google Sheet UUID (spreadsheet id in the URL). Reads tab `sample template` |
| `--metadata-experiment` | **Required.** Keep only `sample template` rows whose `experiment_name` equals this value |
| `--raw-subdirs` | **Required.** Comma-separated directories holding the deliverable CRAMs — either a group directory whose `raw/{numeric}/` folders hold them, or the numeric run folder itself. A bare numeric name such as `426971` is the `raw/` sibling of the rundate; an `s3://` URI must name a directory, not a bucket alone. See **derived_from search** below |
| `-o`, `--output` | Output TSV (default: `<run_date>_scale_h5ad_info.tsv`) |
| `--no-md5` | Skip `md5sum`, which reads every file in full. Drops the column |
| `--workers` | Positive thread count (default: min(16, n_files)). The S3 connection pool is sized to this count |
| `--retries` | Attempts per transient S3 error, the first included; at least 1 (default: 5) |
| `--strict` | Exit 1 if any per-file CRC, `md5sum` or observation-count fetch fails, or if a `--raw-subdirs` entry matched no CRAMs |
| `-v`, `--verbose` | Debug logging |
| `-q`, `--quiet` | Disable progress bars |

**Pairing:** Only `sample template` rows whose `experiment_name` equals `--metadata-experiment` are used. `RT_index` values such as `SCALEQUANT-A11` are stripped and flipped to `11A`. `samples.csv` `barcodes` such as `1A-2C` expand in column-wise 96-well order. A `samples.csv` row with no matching sheet well is a control: it is printed as a warning and its h5ad and ScalePlex mtx files are omitted.

**TSV columns:** `filename` · `s3_uri` · `crc64nvme_base64` · `md5sum` (see **Matrix md5sum** below; also filled for each ScalePlex `matrix.mtx.gz`) · `sample` (first filename segment split on `.`) · `samples` (JSON list of correlating `sample template` `sample_name` values, each prefixed with `{lab}:`) · `file_size` (S3 object size) · `observation_count` (`n_obs` from the h5ad `obs` table, or barcode count for ScalePlex mtx) · `feature_counts` (JSON list of `{feature_type, feature_count}`: QSR h5ad is `gene` / AnnData `n_vars`; ScalePlex mtx is `hash oligo` / sibling `features.tsv(.gz)` line count, else the MTX header first dimension) · `derived_from` (JSON list of `{lab}:{cram_filename}` values from `--raw-subdirs`)

**derived_from search:** Each `--raw-subdirs` value resolves to a prefix, and then:

- **Where it looks:** the prefix's `raw/` child first, then the prefix itself. The first one that lists any CRAM wins, so the layout is observed rather than guessed from segment names. Only a prefix whose final segment is exactly `raw` counts as already being at that level; it is listed once, with no `raw/raw/` probe.
- **What counts:** a deliverable `*.cram` (not `unmatched`) sitting in — or anywhere under — a numeric run folder, which is either the searched prefix itself or a folder directly beneath it.
- **Layouts this covers:** a group directory holding `raw/{numeric}/`; a numeric run folder holding `*.cram` directly; a group directory that itself sits under a top-level `raw/`, or one merely *named* like `ORD01_raw`. A numeric name such as `426971` maps `…/processed/run_date/` → `…/raw/426971/`.
- **Rejected:** an `s3://` value naming a bucket with no directory. A whole-bucket search could match CRAMs from an unrelated delivery.

Run with `-v` to log which prefix supplied the CRAMs — useful when a delivery's layout is not the one you expected.

**derived_from matching:** Each CRAM found is parsed for `QSR-#`, the well after `QSR-#_` or `QSR-#-` (1–12 + A–H), and whether the name contains `SCALEPLEX`. The well is looked up in rundate `samples.csv` `barcodes`; that sample plus QSR# select `{sample}.QSR-#_anndata.h5ad` or `{sample}.QSR-#-SCALEPLEX.filtered.matrix/matrix.mtx.gz`. The TSV value is `{lab}:{cram_filename}` using `--lab`.

**derived_from guardrails:** A CRAM that does not attach to an output row is printed as a warning. So is a `--raw-subdirs` entry that matched no CRAMs at all, naming every prefix that was tried — the quickest way to spot a typo or a layout the resolved prefix does not describe, since otherwise `derived_from` would just come out empty. `--strict` turns that second warning into exit 1. An output row whose `derived_from` is `[]` is also warned by filename and asks whether any S3 raw CRAM directories are missing from `--raw-subdirs`.

**Optional introspection dependencies** (needed to read `observation_count` and `feature_counts`):

```bash
pip install h5py fsspec s3fs
```

### Matrix md5sum

DB2's RawMatrixFile and ProcessedMatrixFile take an `md5sum`, and raise a `missing md5sum` ERROR audit on any matrix file with an `s3_uri` but no `md5sum`. GEO asks for an MD5 beside every processed file as well, so registering it once in DB2 serves both. S3 holds no MD5 to look up, so both matrix modes stream each object in full and hash it. That makes `md5sum` the one column that reads file content: a run's time and S3 egress grow with the size of the files, not their number. Run it where S3 bandwidth is good, or pass `--no-md5` for a quick look that is not meant for registration.

- **Value:** 32 lowercase hex characters, the form DB2 accepts.
- **Failure:** after `--retries` attempts the cell is left empty, never filled with a partial or guessed digest, and the object is listed under `Failures` with an `md5:` detail line. `--strict` turns that into exit 1. The `h5` TSV also carries the error in `md5_error`; the `scale_h5ad` TSV has no error columns, so the run output is the record there.
- **Download integrity:** each object is read in 8 MiB chunks. botocore checks the byte count against `ContentLength` on the final read, and the request sets `ChecksumMode=ENABLED` so botocore also verifies the stream against S3's stored CRC64NVME, the same checksum the `crc64nvme_base64` column records. The module checks the count once more itself. A short read, a broken stream or a checksum mismatch is retried with a fresh GET, and then fails the row rather than hashing into a confident md5 of a corrupted file. The CRC64NVME verification needs `awscrt` 0.23.4 or later (in `requirements.txt`): botocore registers the algorithm only from that version and otherwise skips the check silently, so the run prints a warning when it is missing, and each download is then checked by length alone.
- **Concurrency:** each worker holds one streaming GET open for a whole file, so the S3 connection pool is sized to `--workers` in both modes.
- **Ctrl-C** cancels the files not yet started. The streams already in flight finish, since a thread cannot be interrupted.
- **Before DB2 releases the property:** the info TSV carries `md5sum` whether or not the workbook's matrix-file tab has the column yet. Leave it out of the sheet until the RawMatrixFile and ProcessedMatrixFile schemas accept it.

---

## Re-sequencing orders

An order is sometimes sequenced again under a new CRO order. `fastq`, `cram` and `h5` take those re-sequencing orders with `--resequencing-orders`, beside the main order, and route every re-sequenced file by its **GroupID**. `scale_h5ad` does not take the flag.

```bash
python -m file_extract fastq s3://czi-novogene/labalpha/ORDER_A \
  --resequencing-orders s3://czi-novogene/labalpha/ORDER_B,s3://czi-novogene/labalpha/ORDER_C \
  --resequencing-contains-new true \
  --lab example-lab --cro-order ORDER_A --is-pilot-order false \
  --sequencing-platform "Ultima Genomics UG 100"
```

### Routing

A file's GroupID is the first folder below its order: `ORDER_B/GRP_001/raw/…` has GroupID `GRP_001`. The main order's GroupIDs come from the files it matched.

- **GroupID the main order also has:** the file is **added** to the main order's outputs, next to the main order's own files. Nothing from the main order is replaced or removed.
- **GroupID new to the main order:** depends on `--resequencing-contains-new`:
  - **`true`:** the file goes into a separate set of outputs named after the re-sequencing order it came from.
  - **`false`** (the default): the new GroupIDs are re-sequencing for a separate order, so their files are left out of every output and never fetched. The run counts them per order under `New GroupIDs, NOT written` and prints how many files were left out.

So with `ORDER_A` holding `GRP_001` and `GRP_002`, `ORDER_B` holding `GRP_001` and `GRP_003`, and `ORDER_C` holding only `GRP_002`:

| Output set | Contains |
|---|---|
| `ORDER_A_fastq_info.tsv`, `ORDER_A_SequenceFile.tsv`, `ORDER_A_SequenceFileSet.tsv` | All of `ORDER_A`, plus `ORDER_B`'s `GRP_001` files and `ORDER_C`'s `GRP_002` files |
| `ORDER_B_fastq_info.tsv`, `ORDER_B_SequenceFile.tsv`, `ORDER_B_SequenceFileSet.tsv` | `ORDER_B`'s `GRP_003` files only |

`ORDER_C` gets no output set of its own because it brought no new GroupIDs. The table is for `--resequencing-contains-new true`, as in the example command. With the default `false`, the `ORDER_B` row goes too: its `GRP_003` files are left out, and only the `ORDER_A` outputs are written. `h5` works the same way, with one `<order>_h5_info.tsv` per output set.

### h5: one h5 per GroupID across orders

For `h5`, an order's GroupIDs are the folders directly below it that hold a `raw/` or `processed/` folder. Any other top-level folder, such as a `STARSolo/` folder of run reports, is not a GroupID. An order *has an h5* for a GroupID only if its `{GroupID}/processed/` holds a file matching `--target-filename`; a `processed/` folder without one never wins. A GroupID's h5s all come from one order, never a mix of orders; within that order, each sample (`per_sample_outs/{sample}` for `cellranger multi`) gets one h5. These rules run in this order, before any per-file request:

1. **A main order with no main GroupIDs stops the run.** If the main order has h5s but no `{GroupID}/raw/` folder, and no re-sequencing order has `raw/` for any of those GroupIDs either (see rule 2), every one of its h5s would be skipped, so the run stops with exit 1 and no output. To extract them, run without `--resequencing-orders`. If a re-sequencing order does have `raw/` for them, the run goes on and those GroupIDs count as the main order's.
2. **The main order's GroupIDs are its folders with `raw/`.** A main GroupID with only `raw/` is still the main order's, so the h5 a re-sequencing order made for it goes into the main order's `<order>_h5_info.tsv`. A GroupID whose h5 is in the main order but whose `raw/` is only in a re-sequencing order also counts as the main order's, with a warning:

   ```
   WARNING: GroupID GRP_001 has an h5 but no GRP_001/raw/ in the main order ORDER_A; ORDER_B has GRP_001/raw/, so it counts as a main-order GroupID
   ```

3. **Within one order, the newest h5 is kept.** Several h5s for one GroupID and sample in one order (for example `processed/cellranger/Run_1/…` and `Run_2/…`): the one with the newest `LastModified` is kept and the rest are skipped. If the newest date is shared, or a date is missing, all are kept, one row each, with a warning to check which to submit. This check is not run on the main order's h5s for a GroupID a re-sequencing order also has an h5 for: rule 4 skips them all, in one ERROR line.

   ```
   ERROR: GroupID GRP_001, sample S1: 2 h5 files in ORDER_A; keeping the newest (last modified 2025-04-01 12:00 UTC) and skipping 1 older one(s) (last modified 2025-03-01 12:00 UTC), not in any output
   ```

4. **Across orders, the re-sequencing order wins.**

| Case | Result |
|---|---|
| Only the main order has an h5 | Kept |
| The main order and one re-sequencing order have an h5 | ERROR; all the re-sequencing order's h5s for the GroupID are kept and all the main order's skipped. If the main order has a sample the re-sequencing order lacks, a WARNING names it: it is skipped too, not taken from the main order |
| A main-order h5 whose GroupID has no `raw/` in any order | ERROR; skipped |
| An order has `{GroupID}/processed/` but no matching h5, while another order also has `processed/` for it | ERROR naming that folder, the `--target-filename` looked for and the `.h5` files that are there (often a sign that `--target-filename` is wrong); nothing is skipped, the other order's h5 is kept |
| Two or more re-sequencing orders have an h5 | The run stops with exit 1 and no output, naming each `processed/` folder, even if they hold different samples |
| A GroupID new to the main order, in two or more re-sequencing orders | With `--resequencing-contains-new true`, the same rules as above. With `false` it is left out, so it is not checked |

```
ERROR: GroupID GRP_001: both the main order ORDER_A and re-sequencing order ORDER_B have an h5 for GRP_001; keeping ORDER_B's (the re-sequencing order wins) and skipping the main order's (2 h5 file(s), not in any output)
WARNING: GroupID GRP_001: 1 sample(s) have an h5 in the main order ORDER_A but not in re-sequencing order ORDER_B: S2. h5s come from one order per GroupID, so these samples are skipped and in no output; check that the re-sequencing order is complete
ERROR: GroupID GRP_002: the main order ORDER_A has 1 h5 file(s) under GRP_002/processed/ but no GRP_002/raw/ folder in any order, so it is not a main-order GroupID; skipped, not in any output
ERROR: GroupID GRP_004: re-sequencing order ORDER_B has GRP_004/processed/ but no sample_filtered_feature_bc_matrix.h5 in it (h5 files there: filtered_feature_bc_matrix.h5; check --target-filename), so it is not used; keeping ORDER_A's h5
```

The run goes on after ERROR lines and writes its outputs. The run summary adds `Skipped N h5 file(s); see the ERROR lines above`. **Any skipped h5 makes `--strict` exit 1**, so automation notices even if no one reads the log. An ERROR line that skips nothing (a `processed/` folder with no matching h5) does not change the exit code. To find folders, `h5` lists every key in each order, not only the h5s.

**The pipeline is chosen per GroupID across orders.** A GroupID's pipelines are pooled over every order that holds it, so the common Biohub case, STARsolo output written into the main order and the CRO's Cell Ranger re-run in the re-sequencing order, has two pipelines and needs `--pipeline`. Without it the run stops before any per-file request, naming each such GroupID and which order holds which pipeline:

```
error: 1 GroupID(s) have both Cell Ranger and STARsolo output under processed/, so which matrix to extract cannot be chosen; pass --pipeline cellranger or --pipeline starsolo:
  GroupID GRP_001 (ORDER_A: STARsolo; ORDER_B: Cell Ranger)
```

With `--resequencing-contains-new false` (the default), GroupIDs new to the main order are left out unread, so they never need a choice. A re-sequencing order left with no h5 only because `--pipeline` chose the other pipeline is warned about but is not an empty order, so `--strict` does not fail on it. `--pipeline starsolo` then writes the main order's STARsolo h5, and `--pipeline cellranger` routes the re-sequencing order's Cell Ranger h5 into the main order's TSV, as for any shared GroupID.

The one-h5-per-GroupID rules above then run on the chosen pipeline's h5s only. An order whose `{GroupID}/processed/` holds only the other pipeline's output does not count as having `processed/` for that GroupID, so it gets no "no matching h5" ERROR line.

**`derived_from` spans every order.** A re-processed matrix for a shared GroupID is built from both runs' reads. So for each h5 in the main order's TSV, `derived_from` lists the selected FASTQs from `{GroupID}/raw/` in every order that has that GroupID folder, as one sorted list without duplicates, the same sort a single-order run uses. That holds whichever order the h5 sits in. With `ORDER_A/GRP_001/raw/RUN1_*` and `ORDER_B/GRP_001/{raw/RUN2_*, processed/…}`, the `GRP_001` row lists both the `RUN1` and `RUN2` FASTQs. h5s in a re-sequencing order's own TSV (new GroupIDs) still use only their own `raw/`. If none of the `raw/` folders has a selected FASTQ, the row gets `[]` and one warning naming them. A STARsolo h5 ignores all of this and takes the FASTQs its `star/resolved_run.txt` names, which already include those pooled from sibling orders (see **STARsolo derived_from**). Every order's FASTQ listing is searched for them.

**An h5 older than the FASTQs it lists gets a warning.** If an h5 in the main order's TSV was written to S3 before the newest FASTQ in another order's `{GroupID}/raw/`, it can't have been built from those FASTQs, yet `derived_from` lists them. The run prints one warning per GroupID and order, naming the GroupID and both dates:

```
WARNING: GroupID GRP_001: the h5 from ORDER_A (last modified 2025-03-01 12:00 UTC) is older than the FASTQs in ORDER_B's GRP_001/raw/ (newest last modified 2025-04-01 12:00 UTC). derived_from lists those FASTQs, but this h5 may not have been built from them; check before submitting
```

The dates are the listing's `LastModified`, the time each object was written to S3, not when the data was produced, so a re-upload can trip it. It is a warning only: nothing is dropped, `derived_from` is unchanged, and the exit code is unchanged, even under `--strict`. It needs no extra S3 requests.

### Rows and columns

- **Sets stay per sequencing run.** A `SequenceFileSet` is still one folder plus one name stem, so a re-sequenced run gets its own set rows; it never fills slots on the original run's rows.
- **`CRO_order`** on each set row is the order the files were actually sequenced in: a `RUN2` set from `ORDER_B` says `ORDER_B`, even in `ORDER_A`'s sheet. `is_pilot_order` and `sequencing_platform` come from the flags for every set.
- **`source_order`** is added as the last column of every info TSV, naming the order each file came from. It appears only with `--resequencing-orders`, so single-order outputs are unchanged.
- **Order IDs** are the last folder of each re-sequencing path, used for `CRO_order` and for the output file names. The main order's ID is `--cro-order` (`fastq`, `cram`) or its last folder (`h5`).
- **Where files go:** `-o/--output` names only the main order's info TSV. The other sets' files go in `--out-dir` (`fastq`, `cram`) or beside `--output` (`h5`).
- **One pass:** for `fastq` and `cram`, every output set is checked for alias collisions together and every file is fetched in one pass, so a filename repeated across orders is caught before any per-file request.

### Requirements, checked before any per-file request

- **10x layout only.** Every file in every order must be `{order}/{GroupID}/raw/{file}` (`fastq`, `cram`) or `{order}/{GroupID}/processed/…` (`h5`). Scale and sci deliveries (`{order}/{experiment_id}/raw/{RunID}/{file}`) put an experiment id in that first folder and are refused, as is a file directly in an order folder or a GroupID of `raw`, `processed` or `per_sample_outs` (which means the path given was not the order folder). Exit 1, naming the first paths.
- **Same bucket** as the main order, and a folder rather than a whole bucket.
- **No overlap:** a re-sequencing order cannot equal, sit inside, or contain the main order or another re-sequencing order, and no two orders may share an order ID.
- **Not with `--no-require-raw`**, since routing needs every file under `raw/`.
- **`--resequencing-contains-new`** takes `true` or `false`, defaults to `false`, and is refused without `--resequencing-orders`.

Problems with the paths themselves exit 2 before any S3 call.

### What the run prints

For each order, the run prints how many files it matched and where they went, as counts only (`1 GroupID(s), 2 file(s)`). GroupID names are not listed. The main order shows its file and GroupID counts. Each re-sequencing order shows its file count, then how many GroupIDs and files were added to the main order, and how many were written to its own outputs or left out. In `h5`, a reads-only top-up shows how many shared GroupIDs it adds FASTQs to instead.

### Warnings

- A re-sequencing order that matched no files (exit 1 under `--strict`). In `h5`, a reads-only top-up is not empty: an order with no h5 that has selected FASTQs in `{GroupID}/raw/` for main GroupIDs that have a row in the main order's TSV is used through `derived_from`. Shared GroupIDs with no h5 in any order don't count, since no row lists their FASTQs. It gets no warning, does not fail `--strict`, and prints `Reads only: adds FASTQs to derived_from for N GroupID(s) shared with <main order>`.
- A re-sequencing order whose GroupIDs are all new, which often means the wrong order was passed.
- `h5`: an h5 in the main order's TSV that is older than another order's FASTQs for its GroupID. See **`derived_from` spans every order** above.
- `h5`: a sample with an h5 in the main order but not in the re-sequencing order that won its GroupID (the sample is skipped).
- `h5`: several h5s for one GroupID and sample in one order with a shared newest `LastModified`, or a missing one (all are kept), and a GroupID that counts as the main order's through another order's `raw/`. See **h5: one h5 per GroupID across orders** above.
- A new GroupID that differs from a main one only by `-`/`_` or case. It is still treated as new, so with `--resequencing-contains-new false` it is left out.
- The **Files outside `raw/`** block, grouped by order, without the `--no-require-raw` suggestion.

---

## Testing

```bash
cd bcp
pytest tests/test_file_extract_*.py -v
pytest --cov=file_extract tests/test_file_extract_*.py
```

All tests use mocked S3; no AWS credentials required for the default suite.

---

## Migration from prototypes

The standalone prototypes in `bcp/docs/file_extractor.py` and `bcp/docs/extract_h5.py` are superseded by this package. Use `python -m file_extract fastq`, `python -m file_extract cram`, `python -m file_extract h5`, and `python -m file_extract scale_h5ad` instead.
