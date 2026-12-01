# CRISPR Guide Processing Pipeline

A Python pipeline for processing CRISPR guide sequences using guidescan2 to find genomic matches and calculate coordinates.

## Overview

This pipeline takes CRISPR guide sequences as input, uses guidescan2 to find genomic matches, retains all exact matches for each guide, and outputs formatted genomic coordinates.

**Key Features:**
- Validates PAM uniformity across all guides
- Supports variable PAM lengths (NGG, NNGG, etc.)
- Finds exact genomic matches using guidescan2
- **Retains ALL exact matches** - if a guide has multiple exact genomic matches, all are retained
- Only exact matches (distance=0) are reported; non-exact matches result in NA
- Calculates genomic coordinates for both + and - strands
- Handles guides with no genomic matches
- Comprehensive error handling and logging

## Requirements

### Software Dependencies

1. **Python 3.8+** with conda environment
2. **guidescan2** - Must be installed and available in PATH
   - Installation: See [guidescan2 documentation](https://github.com/pritykinlab/guidescan-cli)
3. **Python packages**:
   - pandas
   - pathlib (standard library)

### Installation

```bash
# Activate your conda environment
conda activate lattice  # or your environment name

# Verify guidescan is installed
guidescan --help

# Navigate to the bcp directory
cd bcp/
```

## Input Format

The pipeline expects a CSV file with the following columns:

```csv
id,sequence,pam,chromosome,position,sense
guide1,TGCCTCGCGCAGCTCGCGG,NGG,,,
guide2,GAGTTCGCTGCGCGCTGTT,NGG,,,
guide3,GCCCGCTCCCCGCGATCCC,NGG,,,
```

**Column descriptions:**
- `id`: Unique identifier for each guide
- `sequence`: Protospacer sequence (without PAM)
- `pam`: PAM sequence (e.g., NGG, NNGG)
- `chromosome`, `position`, `sense`: Initially empty, filled by pipeline

**Important:** All guides in the file must have identical PAM sequences.

## Usage

### Basic Usage

```bash
python guidescan_pipeline.py \
  -i /path/to/genome.fa.index \
  -g /path/to/guides.txt \
  -o /path/to/output_dir/
```

### Advanced Options

```bash
# Keep intermediate files for inspection
python guidescan_pipeline.py \
  -i genome.fa.index \
  -g guides.txt \
  -o results/ \
  --keep-intermediate

# Enable verbose logging
python guidescan_pipeline.py \
  -i genome.fa.index \
  -g guides.txt \
  -o results/ \
  --verbose

# View help
python guidescan_pipeline.py --help
```

### Command-Line Arguments

**Required:**
- `-i, --genome-index`: Path to genome index file (`.fa.index`)
- `-g, --guides`: Path to input guides file (CSV format)
- `-o, --output-dir`: Directory for output files

**Optional:**
- `--keep-intermediate`: Keep intermediate files (default: delete after completion)
- `-v, --verbose`: Enable verbose output for debugging
- `--version`: Show version information

## Output Files

### Final Output: `exact_matches_formatted.csv`

Contains genomic coordinates for exact matches. **If a guide has multiple exact matches, multiple rows are output:**

```csv
id,sequence,pam,chromosome,start,end,sense
guide1,TGCCTCGCGCAGCTCGCGG,NGG,1,1000,1018,+
guide1,TGCCTCGCGCAGCTCGCGG,NGG,5,2340,2358,+
guide2,GAGTTCGCTGCGCGCTGTT,NGG,3,1982,2000,-
guide3,GCCCGCTCCCCGCGATCCC,NGG,NA,NA,NA,NA
```

**Column descriptions:**
- `id`: Guide identifier (can appear multiple times if multiple exact matches exist)
- `sequence`: Protospacer sequence
- `pam`: PAM sequence
- `chromosome`: Chromosome where exact match found (NA if no exact match)
- `start`, `end`: Genomic coordinates (1-based, inclusive)
- `sense`: Strand orientation (+ or -, NA if no exact match)

**Note:** Only exact matches (distance=0) are included. Guides with no exact matches will have a single row with NA values.

### Intermediate Files (if `--keep-intermediate` is used)

1. **`all_matches.csv`**: All genomic matches from guidescan (includes exact and non-exact matches)
2. **`best_matches.csv`**: All exact matches (distance=0) for each guide; non-exact matches result in NA

## Example Workflow

### 1. Prepare Input File

Create `guides.txt`:
```csv
id,sequence,pam,chromosome,position,sense
BRCA1-guide1,GCACTGATCTAGCTAGCTAG,NGG,,,
BRCA1-guide2,ATCGATCGATCGATCGATCG,NGG,,,
TP53-guide1,GGCCAATTCCGGAATTCCGG,NGG,,,
```

### 2. Run Pipeline

```bash
python guidescan_pipeline.py \
  -i /data/genomes/hg38.fa.index \
  -g guides.txt \
  -o results/ \
  --verbose
```

### 3. Check Output

```bash
# View results
cat results/exact_matches_formatted.csv

# Count exact matches
grep -v "NA" results/exact_matches_formatted.csv | wc -l
```

### 4. Example Output

```
2025-01-15 10:30:00 - INFO - Starting CRISPR guide processing pipeline...
2025-01-15 10:30:00 - INFO - Validating PAM sequences from input guides...
2025-01-15 10:30:00 - INFO - PAM sequence validated: NGG (length: 3)
2025-01-15 10:30:00 - INFO - Running guidescan enumerate...
2025-01-15 10:30:15 - INFO - guidescan completed. Results saved to results/all_matches.csv
2025-01-15 10:30:15 - INFO - Selecting matches for each guide (retaining all exact matches only)...
2025-01-15 10:30:15 - INFO - Matches saved to results/best_matches.csv
2025-01-15 10:30:15 - INFO - Processed 3 guides: 5 exact matches, 0 no matches
2025-01-15 10:30:15 - INFO - Formatting exact matches...
2025-01-15 10:30:15 - INFO - Processing complete. Output saved to: results/exact_matches_formatted.csv
2025-01-15 10:30:15 - INFO - Pipeline completed successfully!
2025-01-15 10:30:15 - INFO - Summary: 3 guides processed, 5 exact matches found
```

## Using as a Python Module

```python
from guidescan_pipeline import GuidescanPipeline

# Initialize pipeline
pipeline = GuidescanPipeline(
    genome_index="genome.fa.index",
    guides_file="guides.txt",
    output_dir="results/",
    keep_intermediate=True,
    verbose=True,
)

# Run complete pipeline
results_df = pipeline.run()

# Access results
print(f"Total output rows: {len(results_df)}")
print(f"Rows with exact matches: {len(results_df[results_df['chromosome'] != 'NA'])}")
print(f"Unique guides processed: {results_df['id'].nunique()}")

# Results are also saved to results/exact_matches_formatted.csv
```

The pipeline does not configure logging when imported; only its command-line `main()`
does. To see its INFO progress output when using it as a module (including with
`verbose=True`), configure logging yourself first, e.g.
`logging.basicConfig(level=logging.INFO)`.

## Testing

The pipeline includes comprehensive tests covering:
- PAM validation and length calculation
- Best match selection logic
- Coordinate calculation for both strands
- Integration tests with mocked guidescan
- **End-to-end tests with real guidescan** (opt-in)

### Running Tests

```bash
# Run regular tests (default, fast)
cd bcp/
conda activate lattice
pytest

# Run with verbose output
pytest -v

# Run specific test file
pytest tests/test_pam_length.py -v

# Run E2E tests with real guidescan (opt-in)
pytest -m e2e -v

# Run ALL tests (regular + E2E)
pytest -m "" -v

# Run with coverage (if pytest-cov installed)
pytest --cov=. --cov-report=html
```

### Test Data Sanitization

Test fixtures and inline test literals in `bcp/tests` must use anonymized identifiers only.

- Use synthetic bucket/provider names such as `vendor-novogene` and `vendor-psomagen`.
- Use synthetic project/lab slugs such as `project-*` or `lab-*`; avoid real surnames or institution names.
- Use format-preserving sanitized order IDs:
  - `NVUS0000000000-<suffix>`
  - `AN0000000<digit>`
- Use sanitized local paths like `/local/user_001/...`; do not use real usernames or internal mount roots.
- Keep path structure and file naming shape intact so parser/validator behavior remains realistic.

An anti-regression test (`bcp/tests/test_sanitized_identifiers.py`) enforces these rules and fails when blocked patterns are reintroduced.

**Test Statistics**: 59 total tests (51 regular + 8 E2E)

### Test Organization

```
bcp/tests/
├── conftest.py                 # Shared fixtures
├── fixtures/                   # Test data files
│   ├── test_guides.txt        # Sample guides (5 guides)
│   ├── toy.fa.index.*         # Toy genome index for E2E tests
│   ├── genes.gtf              # Gene annotations for testing
│   ├── all_matches_sample.csv
│   ├── best_matches_sample.csv
│   └── expected_all_matches.csv
├── test_pam_length.py         # PAM validation tests (7 tests)
├── test_best_match.py         # Match selection tests (8 tests)
├── test_formatting.py         # Coordinate calculation tests (10 tests)
├── test_integration.py        # Integration tests (11 tests)
├── test_guide_to_gene.py      # Gene annotation tests (15 tests)
└── test_e2e_real_guidescan.py # E2E tests with real guidescan (8 tests)
```

For detailed testing documentation, see:
- **[TESTING.md](TESTING.md)** - Complete testing guide
- **[E2E_TESTS.md](E2E_TESTS.md)** - End-to-end testing documentation

## Troubleshooting

### Common Errors

**Error: "guidescan not found in PATH"**
```
Solution: Install guidescan2 and ensure it's in your PATH
```

**Error: "All PAM sequences must be identical"**
```
Solution: Check your input file - all guides must use the same PAM (e.g., all NGG)
```

**Error: "No PAM sequences found in input file"**
```
Solution: Ensure your CSV has a 'pam' column and it's not empty
```

**Error: "Genome index not found"**
```
Solution: Check the path to your genome index file exists
```

### Getting Help

```bash
# View command-line help
python guidescan_pipeline.py --help

# Check guidescan version
guidescan --version

# Run tests to verify installation
pytest bcp/tests/
```

## Pipeline Logic

### Workflow Steps

1. **Validation**
   - Check input files exist
   - Validate all guides have identical PAM
   - Calculate PAM length

2. **Guidescan Execution**
   - Run guidescan enumerate with parameters:
     - Max mismatches: 1
     - Max off-targets: 1
     - Mode: complete

3. **Match Selection**
   - Group matches by guide ID
   - **Keep ALL exact matches** (distance = 0) for each guide
   - Non-exact matches (distance > 0) result in NA values
   - Treats guides without exact matches the same as guides with no genomic matches

4. **Coordinate Formatting**
   - Process all exact matches from selection step
   - Split sequence into protospacer + PAM
   - Calculate genomic coordinates:
     - **+ strand**: start = position, end = position + length - 1
     - **- strand**: end = position, start = position - length + 1
   - Output multiple rows if guide has multiple exact matches

5. **Output Generation**
   - Save formatted results to CSV
   - Optionally clean up intermediate files

### Coordinate Calculation

For a 19bp protospacer at position 1000:

**+ strand:**
```
Position: 1000
Start:    1000
End:      1018  (1000 + 19 - 1)
```

**- strand:**
```
Position: 1000
End:      1000
Start:    982   (1000 - 19 + 1)
```

## Gene Annotation with guide_to_gene.py

After running the main pipeline, you can annotate guides with gene identifiers using the `guide_to_gene.py` script. This tool maps guide coordinates to genes using a GTF annotation file.

### Usage

```bash
python guide_to_gene.py \
  results/exact_matches_formatted.csv \
  /path/to/genes.gtf \
  results/guides_with_genes.csv
```

### Input Requirements

1. **Guide file**: Output from guidescan_pipeline.py (`exact_matches_formatted.csv`)
2. **GTF file**: Gene annotation file (e.g., GENCODE, Ensembl)
3. **Output file**: Path for annotated results

### Output Format

The script creates **one row per guide-gene overlap**. If a guide overlaps multiple genes, multiple rows are created:

```csv
id,sequence,pam,chromosome,start,end,sense,gene_id,gene_name
guide1,TGCCTCGCGCAGCTCGCGG,NGG,1,1000,1018,+,ENSG00000123456,BRCA1
guide1,TGCCTCGCGCAGCTCGCGG,NGG,5,2340,2358,+,ENSG00000234567,TP53
guide2,GAGTTCGCTGCGCGCTGTT,NGG,3,1982,2000,-,ENSG00000345678,EGFR
guide3,GCCCGCTCCCCGCGATCCC,NGG,10,5000,5018,+,intergenic,intergenic
guide4,ATCGATCGATCGATCGATC,NGG,NA,NA,NA,NA,NA,NA
```

### Annotation Categories

- **Gene overlap**: Includes `gene_id` (Ensembl ID) and `gene_name` (symbol)
- **Intergenic**: Guides between genes get `intergenic` for both fields
- **Unmapped**: Guides with NA coordinates (no genomic match) get `NA` for both fields
- **Invalid coordinates**: Malformed coordinates get `INVALID_COORDS`

### Complete Workflow Example

```bash
# Step 1: Find genomic matches for guides
python guidescan_pipeline.py \
  -i /data/genomes/hg38.fa.index \
  -g my_guides.csv \
  -o results/ \
  --verbose

# Step 2: Annotate with gene information
python guide_to_gene.py \
  results/exact_matches_formatted.csv \
  /data/annotations/gencode.v44.annotation.gtf \
  results/guides_annotated.csv

# Step 3: View results
head results/guides_annotated.csv
```

### Statistics Output

The script provides summary statistics:

```
Parsing GTF file: gencode.v44.annotation.gtf
Found genes on 25 chromosomes

Annotating guides from: results/exact_matches_formatted.csv

Annotation complete!
  Total guides processed: 100
  Guides with gene overlaps: 85
  Guides in intergenic regions: 10
  Guides with unmapped/invalid coordinates: 5
  Total gene overlaps found: 92
  Average overlaps per guide (for guides with overlaps): 1.08

Output written to: results/guides_annotated.csv
```

### Features

- **Chromosome normalization**: Automatically handles chromosome naming (e.g., "1" vs "chr1")
- **Multiple overlaps**: If a guide overlaps 3 genes, creates 3 output rows
- **Edge case handling**: Properly handles NA coordinates, invalid values, and intergenic regions
- **GTF compatibility**: Works with GENCODE, Ensembl, and RefSeq GTF files

### Command-Line Help

```bash
python guide_to_gene.py --help
```

## Gene Annotation with Bioframe (Alternative Implementation)

An alternative implementation using the `bioframe` library is available in `guide_to_gene_bioframe.py`. This provides the same functionality but uses bioframe's optimized overlap detection algorithms.

### Overview

The bioframe implementation leverages the `bioframe` library for genomic interval operations, providing:
- Standardized genomic data structures (bedframes)
- Optimized interval tree-based overlap detection
- Built-in GTF/BED file parsing
- Extensibility for additional genomic operations

**Status**: ✅ Production-ready with full test coverage (25/25 tests passing)

### Installation

```bash
# Install bioframe using conda (recommended)
conda install -c bioconda bioframe

# Or using pip
pip install bioframe>=0.4.0

# Install all dependencies including bioframe
cd bcp/
pip install -r requirements.txt
```

### Usage

**Basic command-line usage:**

```bash
python guide_to_gene_bioframe.py \
  results/exact_matches_formatted.csv \
  /path/to/genes.gtf \
  results/guides_with_genes.csv
```

**Python module usage:**

```python
from guide_to_gene_bioframe import annotate_guides_bioframe

annotate_guides_bioframe(
    guide_file="results/exact_matches_formatted.csv",
    gtf_file="/path/to/genes.gtf",
    output_file="results/guides_annotated.csv",
)
```

### Key Features

- ✅ **Same output format**: Produces identical output to `guide_to_gene.py`
- ✅ **Same statistics**: Provides identical statistics and error handling
- ✅ **Optimized performance**: Uses bioframe's interval tree algorithms
- ✅ **Chromosome normalization**: Automatically handles "1" vs "chr1" formats
- ✅ **Edge case handling**: NA coordinates, invalid values, intergenic regions
- ✅ **Multiple overlaps**: Creates one row per guide-gene overlap
- ✅ **Fully compatible**: Drop-in replacement for `guide_to_gene.py`

### Implementation Details

**Core functions:**
- `csv_to_bed_dataframe()`: Converts guide CSV to BED format with chromosome normalization
- `load_genes_gtf()`: Loads GTF and extracts gene_id/gene_name from attributes
- `find_overlaps_bioframe()`: Uses `bioframe.overlap()` for efficient overlap detection
- `format_output()`: Formats results to match current implementation
- `annotate_guides_bioframe()`: Main function with same interface as `guide_to_gene.py`

**Coordinate handling:**
- Converts 1-based inclusive coordinates to 0-based start, 1-based end (BED format)
- Ensures int64 data types for bioframe compatibility
- Maintains accuracy across coordinate systems

**GTF attribute parsing:**
- Extracts `gene_id` and `gene_name` using regex from attributes column
- Handles missing attributes gracefully (defaults to 'NA')
- Compatible with GENCODE, Ensembl, and RefSeq GTF formats

### Testing

The bioframe implementation includes comprehensive test coverage:

**Test suite: 25 tests across 2 test files**

```bash
# Run bioframe implementation tests (17 tests)
pytest tests/test_guide_to_gene_bioframe.py -v

# Run compatibility tests comparing implementations (8 tests)
pytest tests/test_compatibility_bioframe_vs_current.py -v

# Run all bioframe tests
pytest tests/test_guide_to_gene_bioframe.py tests/test_compatibility_bioframe_vs_current.py -v
```

**Test coverage:**
- CSV to BED format conversion (3 tests)
- GTF loading and parsing (1 test)
- Bioframe overlap detection (3 tests)
- Output formatting (2 tests)
- End-to-end annotation (4 tests)
- Edge cases: NA coordinates, invalid values (2 tests)
- Compatibility with current implementation (8 tests)
- Multiple overlaps handling (2 tests)

### Compatibility Verification

The bioframe implementation has been verified to produce **identical results** to `guide_to_gene.py`:

| Aspect | Verified |
|--------|----------|
| Output column names and order | ✅ |
| Number of output rows | ✅ |
| Guide coverage | ✅ |
| Gene annotations (gene_id, gene_name) | ✅ |
| Statistics output format | ✅ |
| Edge case handling (NA, invalid, intergenic) | ✅ |
| Multiple overlap behavior | ✅ |

### When to Use

**Use `guide_to_gene.py` (current implementation) if:**
- You prefer minimal dependencies
- You want a simple, straightforward implementation
- You don't need additional genomic operations

**Use `guide_to_gene_bioframe.py` (bioframe implementation) if:**
- You already use bioframe in your workflow
- You prefer standardized genomic interval libraries
- You want optimized overlap algorithms for large datasets
- You plan to extend with additional bioframe operations

Both implementations produce identical results and handle edge cases identically.

### Example Output

Both implementations produce the same output format:

```csv
id,sequence,pam,chromosome,start,end,sense,gene_id,gene_name
FBXW2-1,GGCTGCGGACCGGGAGCAG,NGG,9,120793348,120793366,-,ENSG00000119402,FBXW2
FBXW2-1,GGCTGCGGACCGGGAGCAG,NGG,9,120793348,120793366,-,ENSG00000214654,B3GALT9
ARMC5-1,TGCCTCGCGCAGCTCGCGG,NGG,16,31459567,31459585,+,ENSG00000260267,ENSG00000260267
ARMC5-1,TGCCTCGCGCAGCTCGCGG,NGG,16,31459567,31459585,+,ENSG00000140691,ARMC5
```

### Future Enhancements

Potential improvements using bioframe:
1. **Strand-specific overlaps**: Filter overlaps by strand orientation
2. **Partial overlap metrics**: Calculate overlap percentages
3. **Distance to nearest gene**: For intergenic guides
4. **Multiple GTF sources**: Merge annotations from multiple files
5. **Additional bedtools-style operations**: Leverage bioframe's full feature set

## Protospacer set signature (`guidesig`)

`guidesig` computes a deterministic string for the **set** of protospacer sequences in a
guide-template TSV or CSV. Two files with the same protospacer set (ignoring row order and
all non-protospacer columns) produce the same signature; otherwise they differ.

### What it guarantees

- Same set of protospacer strings → identical `gsig1:set:n=…:…` signature
- Different set → different signature
- For structurally valid rows, layout, column order, case, padding, duplicate rows, and
  empty protospacer cells do not affect the result
- The input format does not affect the result: the same sequences stored as TSV and as CSV
  produce the same signature

Non-protospacer columns never change the signature *value*, but some of them are now
validated (see [Input validation](#input-validation)) and can reject a file before any
signature is produced.

### Input format is mandatory

`--format tsv` or `--format csv` is **required**, and the library equivalent
`file_format=` is a required keyword argument. The format is never inferred from the file
extension and never sniffed from the contents, because content sniffing misclassifies the
sparse single-column rows these templates contain. Naming the wrong format fails loudly
(the protospacer column will be reported as absent from the header) rather than
misparsing.

`--compare` applies one `--format` to both files, so a mixed CSV/TSV pair is rejected,
naming the offending file and the format it looks like. Signatures themselves are
format-independent, so comparing across formats means signaturing each file under its own
`--format` and reading the two lines.

### Input validation

Input must be a UTF-8 (optionally BOM-prefixed) TSV or CSV with a header containing
`guide_protospacer`, or the name supplied through `--column`. In CSV input, quoted cells
containing commas are parsed correctly and do not shift the protospacer column. The tool:

- ignores fully blank rows and rows whose first cell starts with `#` after leading
  whitespace is removed; the comment marker is always read from the first column,
  independent of `--column`, so a `#` in any other cell is data
- strips and uppercases protospacers, skipping empty values
- rejects non-empty rows shorter than the header, including rows where trailing tabs were
  dropped during export
- rejects rows carrying values in fields beyond the header, which indicate a truncated
  header or a shifted export; a surplus field that is empty or whitespace-only is
  tolerated, because a trailing delimiter is a routine export artifact
- rejects a missing signature column, non-ACGT protospacer values, invalid UTF-8, and
  files with no usable protospacers
- requires `guide_role` and `guide_target_gene_id` in the header on **every** run,
  including plain signature runs and `--compare`
- on a `control` row (role compared case-insensitively), requires `guide_target_gene_id`
  (and `guide_target_gene_name`, when that column is present) to be one of `NA`, `na`,
  `N/A`, `n/a` (after stripping); other roles, including `Targeting a Region`, may carry
  any value
- warns, without failing, when `guide_target_gene_name` is absent from the header
- rejects a set in which **every** protospacer ends with `G` ("Probable trailing G
  issue") or **every** one starts with `C` ("Probable leading C issue"); the two are
  checked separately, only for sets of at least 10 unique protospacers (a smaller set can
  share an end by chance), and one guide doing so is normal

> **Migrating older sheets:** a sheet without `guide_role` or `guide_target_gene_id` now
> fails with `required column 'guide_role' absent from header` (or `'guide_target_gene_id'`),
> even for a plain signature run. Add the columns before signaturing.

Warnings and notes go to stderr; they never change the exit code or the signature on
stdout.

Row numbers in rejection messages are **physical file line numbers**, counted the way a
text editor counts them. A quoted cell containing an embedded newline spans several lines,
and such a record is reported at the line it starts on, so the number always points at
what the user sees when they open the file.

### h5 guide_id check (`--h5-uri`)

`--h5-uri s3://bucket/proj/order` additionally checks that every `guide_id` in the sheet
appears among the `CRISPR Guide Capture` feature IDs (`matrix/features/id`) of the Cell
Ranger h5 files under that prefix. It takes exactly one FILE and is not allowed with
`--compare`; the sheet must have a `guide_id` column.

`--h5-scope` decides which h5 files those are. One S3 listing serves every scope, and
only the features table of each h5 is read, never the count matrix.

#### `--h5-scope multi` (default)

Reads the run-level `raw_feature_bc_matrix.h5`, **one per library**. Within a single
`cellranger multi` run the feature reference is per-run, not per-sample, so every
per-sample h5 carries an identical features table; reading the run-level file once per
library is the whole guide_id check.

Both Cell Ranger layouts are accepted, matched on path segments rather than a string
suffix, so `per_sample_outs` never counts as `outs`:

| version | run-level location |
|---|---|
| `cellranger-9.0.1` | `outs/multi/count/raw_feature_bc_matrix.h5` |
| `cellranger-10.0.0`, `10.1.0` | `outs/raw_feature_bc_matrix.h5` (flat, no `multi/count/` subtree) |

A single order may mix the two across libraries. Two run-level h5s under *one* library,
whether from reprocessing or from a version change, is the ambiguity failure below.

- **Failures:** a sheet `guide_id` missing from a library's h5; an h5 that cannot be read
  or has no CRISPR features; a library folder (the folder before `processed/`) with no
  run-level h5 in either location; a library holding **more than one**, which makes the
  delivery undecidable, so none of them are read; no run-level h5 anywhere under the
  prefix
- h5 files are labelled `library <library> (run <run folder>)`, since one library may hold
  several run folders

#### `--h5-scope per-sample`

Sweeps every `per_sample_outs/<sample>/count/sample_filtered_feature_bc_matrix.h5`.
Because those all carry the same features table, this is a **file integrity check** over
an order's per-sample outputs, not a guide check: it catches missing, truncated and
unreadable per-sample files.

- **Failures:** the same h5 read and guide_id failures as above, plus a
  `per_sample_outs/<sample>/` folder with no target h5, a library folder with no
  `per_sample_outs/` at all (as a failed or half-uploaded run leaves), and no target h5
  at all
- `--h5-samples-file PATH` limits the sweep to the names in PATH. See
  [Narrowing to some libraries](#narrowing-to-some-libraries-h5-samples-file), which
  applies to whichever scope is running

There is no combined scope: one run checks one scope. To cover both, run the command twice.

#### Narrowing to some libraries (`--h5-samples-file`)

A sheet often describes only part of an order. Where libraries were built from different
guide sets, checking the sheet against all of them fails on the ones it was never meant to
cover, because those guides genuinely are absent. `--h5-samples-file PATH` scopes the check
to the libraries the sheet describes.

This is about correctness, not cost: where an order holds two groups of libraries built
from different guide sets, say `panelA_*` and `panelB_*`, a `panelA` sheet cannot be
checked against that order at all without narrowing to the libraries it describes.

- One exact, case-sensitive name per line, no header. Blank lines and `#` lines are
  skipped, repeats ignored, and a line holding a tab is an error. Matching is exact, so
  `keep_a1` never matches `Xkeep_a1`
- **Under `multi`, names are matched against the library folder only**: the folder before
  `processed/`, as in `<order>/panelA_s1/processed/cellranger/<run>/outs/...`. A sample
  name is never matched under this scope, even one that happens to equal a library name,
  so a per-sample names file selects nothing here rather than selecting the wrong thing
- Under `per-sample`, names match either `per_sample_outs/<sample>/` or the library folder,
  so a listed library selects every sample under it. A list of library names therefore
  works under both scopes. A list of sample names works only under `per-sample` in orders
  where the two differ (library `Treg_L01` holding sample `TregPilot`)
- Unlisted libraries are excluded entirely, including from the missing-h5 and
  missing-folder reports, so an excluded library cannot fail for lacking a file either
- A listed name with no h5 **is** a failure, so a typo is reported rather than quietly
  narrowing the check to nothing
- A note reports how many of the order's h5 files were checked

Because the check only fails on guides the sheet declares and the h5 lacks, surplus guides
in the h5 come back as a note. A sheet covering part of a library's guides passes.

#### Shared behaviour

- **Notes:** guides present in an h5 but absent from the sheet; and, when every file read
  held every sheet guide, a confirmation line: `all 1200 guide_ids present in each of 12
  run-level raw_feature_bc_matrix.h5 file(s)`. It is always printed, so a passing run can
  never be mistaken for one that matched no files. It is suppressed when any file in that
  batch failed, or when none were read, so it never contradicts an error
- Every h5 is read before anything is reported, so one run lists every failing file; the
  signature is printed only if all pass
- `--h5-filename NAME` overrides the active scope's default basename
- `--workers N` sets parallel h5 reads and the S3 connection pool they share (default 8,
  for every scope)
- `--retries N` (default 5) sets attempts per transient S3 error. `--workers`, `--retries`,
  `--h5-scope`, `--h5-filename` and `--h5-samples-file` require `--h5-uri`
- Each h5 is opened with a 1 MiB S3 block size (`h5check.FEATURES_BLOCK_SIZE`), not s3fs's
  50 MiB default. Reading the features table takes only ~8 seeks, so large blocks fetched
  ~226 MiB per file to return a few MB; 1 MiB fetches ~7 MiB and is ~14x faster. Not a
  flag, and no reason to go lower: 256 KiB fetches less but is slower
- S3 listing, retries and sample/library naming are reused from `file_extract`

### Guidescan exact-match rate (`--guidescan --species`)

`--guidescan --species {mouse,human}` runs `guidescan_pipeline.py`'s `GuidescanPipeline`
on the sheet's targeting guides (every role except `control`) and reports how many have
an exact genome match. It takes exactly one FILE, is not allowed with `--compare`, and
runs after the h5 check when both are given; a failed h5 check stops the run first.

The threshold verdict is always stated, either way: `exact match rate of targeting guides
99.9% is at or above the 90% threshold`, or a warning below it. It reads "at or above" because the test is
`percent <`, so exactly 90.0% passes. The rate is truncated rather than rounded, so only a
genuine sweep reads `100.0%`: 9999 of 10000 reads `99.9%`. A nonzero rate below a tenth
of a percent reads `<0.1%`, distinguishable from no matches at all without claiming a
figure it has not reached.

- **Species cross-check (error):** the sheet's `guide_target_gene_id` values must not
  contradict `--species` (`ENSMUSG<digits>` is mouse, `ENSG<digits>` human, optionally
  versioned). A mix of both fails; with no recognizable IDs the cross-check is skipped with
  a note
- **PAM (`guide_PAM`, required):** the pipeline needs one 3' PAM for all guides. Values
  fitting `NGG` (the pattern, or the actual bases at each site such as `AGG`/`TGG`) are
  sent as `NGG`, so the 20-nt protospacer must match exactly but the sheet's first PAM base
  is not checked. Any other single pattern is passed through unchanged; a mix of patterns,
  or a 5' PAM, is an error
- **Pipeline settings are used unchanged** (`-m 1`, `--max-off-targets 1`); guidesig only
  reads whether each guide has an exact match
- **Report (stderr):** `guidescan: X of Y targeting guides (Z%) have an exact match`, up
  to 10 unmatched IDs, any `warning: guidescan pipeline: <message>` lines (WARNINGs the
  pipeline logged, such as a guidescan row it could not parse and so counted as no match,
  with guide IDs mapped back to the sheet's `guide_id`s), and a `warning:` below 90%.
  None of these fail the run; the pipeline's own ERROR lines are not printed, since
  guidesig reports a pipeline failure once as `error:`
- **References** are downloaded on first use from
  `s3://submissions-lattice/BCP/references/guidescan_references/` into
  `bcp/.guidescan_cache/<species>/` (git-ignored; several GB per species), and
  re-downloaded only when missing or a different size. Downloads land under a `.partial`
  name and are renamed when complete

### What it deliberately does **not** guarantee

This is a **string-identity** check on one column, not a biological equivalence check.

- Sequence length is not normalized
- A leading/trailing `G` is not stripped
- Reverse-complement is not applied
- Strand / orientation is not canonicalized
- Sequences are not mapped to genomic coordinates

Two files that differ only by a trimmed base or a strand flip **must** produce different
signatures. A false match is the failure mode this tool exists to prevent.

### Version prefix

Signatures are prefixed with `gsig1` so a future change to the rules cannot silently make
old and new signatures comparable. The `n=` field reports unique sequence count for
mismatch diagnosis without re-parsing the files.

### Digest width

The digest is SHA-256 truncated to 32 hex characters, or 128 bits.

The risk being managed is **accidental** divergence between two curated libraries, not an
adversarial collision. This is not a tamper-evidence mechanism: anyone who can edit a
library can recompute its signature, so a matching signature attests that two files hold
the same protospacer set, not that either is authentic. Under that threat model 128 bits
is far more than enough — the birthday bound sits at roughly 2^64 libraries, so the
probability of two distinct guide sets colliding stays negligible at any library count
this project will ever hold.

Truncation buys legibility, which matters because these signatures get pasted into
tickets, spreadsheet cells, and commit messages: 32 hex characters stay one token a person
can compare by eye, where 64 invite a truncated copy-paste that silently drops the half
that differs. If the threat model ever changes — signatures crossing a trust boundary, say
— the `gsig1` prefix is the escape hatch, and `gsig2` can carry the full digest without
either version being mistaken for the other.

### Usage

Dependencies depend on the mode. Run from the `bcp/` directory:

| Mode | Needs |
|------|-------|
| Plain signature runs and `--compare` | Stdlib only (`csv`, `hashlib`, `argparse`, `pathlib`) |
| `--h5-uri` | `boto3`, `h5py`, `fsspec`, `s3fs`, the `file_extract` package, AWS read access to the order bucket |
| `--guidescan` | `boto3`, `pandas`, the `guidescan` (guidescan2) binary on `PATH`, `guidescan_pipeline.py`, AWS read access to the reference bucket |

The S3/h5 and guidescan modules are imported only when their flag is used, so a plain run
needs none of these.

```bash
# One signature line per file: <signature>\t<path>
python -m guidesig --format tsv path/to/lib.tsv

# CSV input
python -m guidesig --format csv path/to/lib.csv

# Compare two libraries (both must be in the given format)
python -m guidesig --format tsv --compare lib_a.tsv lib_b.tsv

# Alternate column
python -m guidesig --format tsv lib.tsv --column guide_rc_sequence

# Check guide_ids against each library's run-level h5 in an order
python -m guidesig --format tsv --h5-uri s3://bucket/proj/order lib.tsv

# File integrity sweep over the per-sample h5s instead
python -m guidesig --format tsv --h5-uri s3://bucket/proj/order \
  --h5-scope per-sample lib.tsv

# Check only the libraries this sheet describes (names are library folders)
python -m guidesig --format tsv --h5-uri s3://bucket/proj/order \
  --h5-samples-file panelA_libraries.csv lib.tsv

# ...and report the guidescan exact-match rate
python -m guidesig --format tsv --h5-uri s3://bucket/proj/order \
  --guidescan --species mouse lib.tsv
```

Output is always `<signature>\t<path>` on stdout, tab-separated regardless of the input
format. Notes, warnings, the guidescan report and errors go to stderr.

Library API:

```python
from guidesig import (
    header_warnings,
    protospacer_set,
    protospacers_and_guide_ids,
    signature,
    signature_of,
)

sig = signature("lib.tsv", file_format="tsv")
seqs = protospacer_set("lib.csv", file_format="csv")
seqs, guide_ids = protospacers_and_guide_ids("lib.tsv", file_format="tsv")
sig = signature_of(seqs)  # same value as signature(), without re-reading the file
warnings = header_warnings("lib.tsv", file_format="tsv")
```

Regression fixtures and golden digests live in `tests/fixtures/lib_*.tsv` and
`tests/fixtures/lib_two_layout_a.csv`, and are covered by `tests/test_guidesig.py` and
`tests/test_guidesig_csv.py`. The CSV fixture is a conversion of the layout A TSV and is
pinned to the same digest, which is what proves the two readers agree. The content checks
are covered by `tests/test_guidesig_checks.py`, the h5 check by `tests/test_guidesig_h5.py`
and the guidescan check by `tests/test_guidesig_guidescan.py`; the last two stub out S3 and
guidescan, so they need neither credentials nor the binary.

## Contributing

When modifying the pipeline:

1. Write tests for new functionality
2. Run the test suite: `pytest`
3. Update this README if adding features
4. Follow existing code style (use Ruff for linting)

### QA validation note (S3 gather)

For `bcp/qa.ipynb` and `qa_gather` raw-file validation, 10x group comparisons now normalize group IDs before checking equality:

- `-` and `_` are treated as equivalent (for example, `CUIMC-001` equals `CUIMC_001`)
- comparison is case-insensitive
- true mismatches still produce `WRONG GROUP` errors

This avoids false-positive group errors when providers use different separators between folder names and file names.

### Illumina deliveries (`sequencing_type='Illumina'`)

`bcp/qa.ipynb` assumes **Ultima** (UG100) by default: wafers, the Ultima trimmer
(`_trimmer-stats.csv`, `_trimmer-failure_codes.csv`), RSQ reads, and fastqs the trimmer emits under
the single literal name `_S1_L001_R1_001.fastq.gz`.

Set the cell-1 parameter `sequencing_type = "Illumina"` to QA an Illumina delivery instead. It is
supported for **`raw_assay='10x'` only** — every other assay is a CRAM/trimmer pipeline with no
flowcell concept, and `resolve_qa_run_context` raises on the combination rather than quietly
checking the wrong thing.

Expected layout, flat in one directory (`{proj}/{Order#}/{GroupID}/raw/`):

- Eight per-flowcell run files, `{FC}` being the Flowcell ID — `{FC}_CopyComplete.txt`,
  `{FC}_Manifest.tsv`, `{FC}_RTAComplete.txt`, `{FC}_RTAExited.txt`,
  `{FC}_RunCompletionStatus.xml`, `{FC}_RunInfo.xml`, `{FC}_RunParameters.xml` and
  `{FC}_Logs.zip`.
- Fastqs `{FC}_{GroupID}_{Assay}_S{n}_L00#_{READ}_001.fastq.gz` (e.g.
  `B23YTVYLT4_BCP_1_U3_GEX_S3_L002_R1_001.fastq.gz`), each with its
  `*.fastq.gz-metadata.json` sidecar. A group may span several flowcells; each is checked
  independently.
  `{Assay}` is one of GEX, CRI, ATAC, viral_ORF, ADT, HTO, ADT_HTO, BCR or TCR — Illumina's own
  list, separate from the Ultima assay list, and case-sensitive. A fastq shaped like this but with
  any other `{Assay}` (`VDJ`, a lowercase `gex`) is a `WRONG ASSAY: unrecognized Illumina modality`
  error; it is also listed in `raw_extra.txt`, and is left out of every other check.

**Which reads are required is read from `{FC}_RunParameters.xml`**, not assumed: its `<PlannedReads>`
block maps `Read1→R1`, `Read2→R2`, `Index1→I1`, `Index2→I2`, so a run with no index reads requires
two fastqs per lane and a dual-indexed run requires four. If that file is missing or unparseable, QA
warns and expects all four read types (R1, R2, I1, I2).

**Lanes are reported, never enforced.** A library may arrive on any number of lanes. The cell that
shows the wafer table under Ultima shows a table with one row per GroupID instead (a GroupID on
several flowcells lists them and sums its counts) — planned
reads, the longest read in each fastq's `metadata.json` `read_lengths`
(`observed_read_length`), the read types found (`observed_read_types`), any planned read type missing from a
library-lane set (`missing_read_type`, or `none`), lanes, library count, modalities, and total R1 `read_count` summed from the fastq `metadata.json` sidecars. A second table totals the R1
`read_count` per flowcell across all its GroupIDs.

Checks that do not run under Illumina, each printing why rather than passing silently:

| Check | Reason |
| --- | --- |
| Sublibrary Q30 | `PCT_PF_Q30_bases` lives in the Ultima trimmer's aggregate stats CSV, which is not delivered |
| Trimmer / RSQ fail-rate plots | no `trimmer-failure_codes.csv` in an Illumina delivery |
| Wafer-level summary | no wafers; replaced by the flowcell table |

**Index reads are excluded from group read totals**, a no-op for Ultima. `I1`/`I2` sidecars carry a
`read_count` equal to the library's, so summing them inflated raw reads about threefold and broke the
raw-vs-CellRanger comparison. No Ultima assay ships index sidecars. ATAC's `R3` is still counted.

**GroupID by modality summary** (both platforms). One row per GroupID, one 0/1 column per modality:
a library is unique to its GroupID and modality, however many wafers, flowcells or lanes it spans.
After the table, a `MODALITY WARNING` names each modality that some GroupIDs lack; each warning is
printed and appended to `{order}_errors.txt`. This replaces the
old fastq-count comparison (`MISMATCH FQ COUNTS`), which no longer runs for either platform.

### STARsolo deliveries (`processed/starsolo/`)

`bcp/qa.ipynb` validates the Biohub STARsolo pipeline's output alongside Cell
Ranger's. Point the notebook at the order prefix as usual; each group is routed
to whichever pipeline it has. The code is in `qa_starsolo.py` (parsers and
checks) and `qa_gather.py` (listing and reading).

Layout:

```
{proj}/{order}/
    STARSolo/Run_{date}[_tag]/run_summary.csv, run_qc_flags.csv, reports/, ...
    starsolo_sample_map.csv
    {group}/
        raw/                  vendor delivery: a CRAM, or FASTQs
        trimmed/              optional: FASTQs trimmed from the raw CRAM
        fastqc/               optional: older runs put FastQC here
        processed/starsolo/Run_{date}[_tag]/
            cellcalled/  h5/  report/  sj/  star/  [fastqc/]
```

`STARSolo/` and `pipeline_info/` are order-level folders, not sample groups.

Parameters (Cell 1):

| parameter | default | meaning |
| --- | --- | --- |
| `processed_pipeline` | `None` | `None` validates whichever of `cellranger/` or `starsolo/` a group has. A group with both stops the run until this is `'cellranger'` or `'starsolo'`. |
| `read_count_source` | `None` | Where STAR's input FASTQs are looked up: `None` is `trimmed/` when it holds the file, otherwise `raw/`; or force `'trimmed'` / `'raw'`. |
| `starsolo_input_search_roots` | `[]` | `s3://` prefixes searched for FASTQs STAR pooled from another order. A project prefix (`s3://czi-novogene/{proj}`) searches every order in it; an order prefix searches that order. |
| `min_trimmed_pct` | `70` | Warn when fewer than this percentage of raw reads survive trimming. |
| `starsolo_deep_checks` | `False` | Also read every per-cell metadata CSV to count its rows. |

What is checked, per group routed to STARsolo:

- **Files.** 38 required outputs, one optional (`star/Solo.out/SJ/raw/features.tsv`),
  and a FastQC report pair per input FASTQ, in the run folder or in the group's
  `fastqc/`. Anything else is listed as extra. No zero-byte objects, and size
  floors on the outputs a truncated upload hits. The EM matrix is required only
  when multi-mapper counting is on. **No BAM index is required**: the pipeline
  does not write one and nothing here reads the BAM by region.
- **Run options.** STAR 2.7.11a; `--soloFeatures GeneFull_Ex50pAS SJ`,
  `--soloMultiMappers EM`, `--outSAMtype BAM SortedByCoordinate`,
  `--soloType CB_UMI_Simple`; EmptyDrops cell calling; barcode and UMI lengths
  and whitelist size for the assay; `sample` equals the group folder. Every
  option `resolved_run.txt` declares must equal what `Log.out` shows STAR ran.
- **Read counts.** STAR's input read count equals the summed `read_count` of the
  sidecars of the FASTQs it recorded, and equals `Log.final.out`. A FASTQ whose
  sidecar cannot be found is reported as `STARSOLO INPUT NOT LOCATED`, not as a
  mismatch; set `starsolo_input_search_roots` when reads were pooled across orders.
- **Read accounting.** `Barcodes.stats`, `Features.stats` and `Log.final.out`
  must add up exactly, and the fractions in `Summary.csv` must follow from them.
- **Cell counts.** `cellcall_stats.json`, `sj_filter_stats.json` and
  `{group}_summary.csv` agree (plus the per-cell CSV with the deep checks on).
- **Summary pass-through.** `{group}_summary.csv` repeats `Summary.csv` and
  `Log.final.out` exactly. Sequencing saturation is excluded: the report
  recomputes it, so both values are shown instead.
- **Pipeline QC flags.** The `warn`/`fail` checks and triggered notices in
  `{group}_qc_flags.json` are written to `{order}_starsolo_alerts.csv` as
  reported. They are not QA errors.

Per order: `STARSolo/{run}/run_summary.csv` and `run_qc_flags.csv` exist, the
summary has one row per STARsolo group and each row equals that group's summary,
and `starsolo_sample_map.csv` separates groups that were never submitted
(`NOT SUBMITTED TO STARSOLO`, a note) from groups whose output is missing (an
error). The index FASTA and GTF paths are printed per species; they carry no
accession or release, so reference identity cannot be asserted
(`REFERENCE PROVENANCE` warning).

Per group with a `trimmed/` folder, whichever pipeline processed it: the 15
expected files; R1 and R2 read counts equal; trimmed plus unmatched reads equal
the raw CRAM's; the trimmer's input equals the raw CRAM's; the trimming rate
against `min_trimmed_pct`; and the Q30 gate on the trimmed R1/R2 stats, as a
warning.

Outputs in `qa_outs/`: `{order}_starsolo_summary.csv`, `{order}_starsolo_alerts.csv`,
`{order}_starsolo_missing.csv`, `{order}_trimmed_summary.csv`,
`{order}_trimmed_missing.csv`; errors, warnings and notes go to
`{order}_errors.txt`, extra files to `{order}_process_extra.txt`.

Limits:

- Manifest mode keeps only `raw/` and `processed/` keys, so it validates STARsolo
  files without sizes (no size checks), does not see `trimmed/`, cannot judge
  FastQC that sits in the group's `fastqc/` folder, and skips the order-level
  checks (`ORDER-LEVEL STARSOLO CHECKS SKIPPED` note). Use s3 mode for those.
- The Cell Ranger read-count check is unchanged and still compares against `raw/`.
- The expected-file list records what the pipeline writes today (323 groups in
  seven orders); a file it should write but never has will not be flagged.

Planned, not built:

- Matrix integrity: MTX header against barcode and feature line counts, `.h5`
  shape against the MTX, `cellcalled/barcodes.tsv.gz` line count against cells
  called. These belong behind `starsolo_deep_checks`.
- Cohort outliers on the per-sample minimum-UMI threshold.
- Recomputing the pipeline's QC flags from primary outputs.
- Checksum verification of processed outputs.
- Asserting a reference manifest, once the pipeline emits one.

### SeaHub lab raw QA (`raw_assay='seahub_sci'`)

Collaborator lab trimmed uploads (`czi-{lab}`, `{lab}-seahub-bcp`) are QA'd in
`bcp/qa.ipynb` with `raw_assay='seahub_sci'`; processed validation is off for this mode. The SOP, the
checks, the output files and how to re-derive a report without S3 access are documented in
**[SEAHUB_QA.md](SEAHUB_QA.md)**.

### Ultima direct deliveries (`czi-ultima`)

Ultima delivers 10x runs straight into `s3://czi-ultima/` in the sequencer's own layout
(`{order}/{run}-{stamp}/{run}-{GroupID}-{UG}-{barcode}/`, no `raw/`, no sublibrary-type token
in the filenames, plus run-wide `TT-TT`, `UNKN` and per-index `UGAv3` bins). That layout does
not follow the SOP and `qa.ipynb` does not read it. Instead, copy the order's sample libraries
into the SOP layout inside the same bucket (server-side `aws s3 cp`, no deletes) and run QA on
the copy with `raw_assay='10x'`:

```
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{GroupID}/raw/{run}-{GroupID}_{assay}-{UG}-{barcode}_*
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_merged_trimmer-failure_codes.csv
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_merged_trimmer-stats.csv
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_LibraryInfo.xml
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_SequencingInfo.json
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_UploadCompleted.json
s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/{run}_run_*.txt
```

- Rename every per-library file by inserting `_{assay}` after the GroupID, where `{assay}` is that
  library's sublibrary type from the SIF: `GEX` for the usual gene-expression library, `CRI` or
  `ATAC` where the order has them (the types `qa_constants.valid_assays` accepts for 10x; the
  CITE-seq `ADT`/`HTO` tokens exist only in mapping validation, so a library renamed with one of
  those would be reported as `WRONG ASSAY`). Ultima's own names carry no type token, so this is the
  one place it is set, and QA takes the type from it.
- Prefix every run-level file (`merged_trimmer-*.csv`, `LibraryInfo.xml`, `SequencingInfo.json`,
  `UploadCompleted.json`, `run_*.txt`) with `{run}_` and keep it in the run folder, beside the
  `{GroupID}/` folders, so the merged trimmer files are picked up as that wafer's.
- Do not copy the `-metadata.json` sidecars: Biohub generates them for every object that lands in
  the bucket, so the copies get their own. The R1/R2 read-count check reads those.
- From `{run}-TT-TT/` (Ultima's control library) copy only its three stats files, to the run folder
  with the same `{run}_` prefix (`{run}_TT-TT.csv`, `{run}_TT-TT_trimmer-failure_codes.csv`,
  `{run}_TT-TT_trimmer-stats.csv`); QA ignores them there, they are kept for the record. Leave its
  CRAM, index, coverage tracks and metrics where they are. Do not copy `{run}-UNKN/` (unassigned
  reads) or the `{run}-UGAv3-*/` per-index bins; they are run-wide outputs, not sample data. The
  per-library `{UG}-CBC_pattern_*.csv` QC file is optional; nothing in QA reads it.
- `processed/ MISSING` is expected until processed data is uploaded.

`s3_path` is then `s3://czi-ultima/{lastname}-{projectname}/{run}-{stamp}/` (or
`provider='ultima'`, `proj`, `order` = the run folder), and the ordinary SOP checks apply.

## Version

Current version: 1.0.0

## License

See LICENSE file in the repository root.

