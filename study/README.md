# Reproducing the analyses

Start in the study directory of a fresh clone or a fresh extraction of Additional_file_3.zip. The working directory for the first two sections is the folder containing `replay.py`, `requirements.txt`, `freeze.json` and the `revision` folder. Keep a separate copy of the published result tables for comparison. Several scripts replace their own output tables.

## 1. Prepare the environment

The original run used 64-bit CPython 3.13.18 on Windows 11. The commands below use PowerShell in one session. Use a writable local volume supporting hard links, such as NTFS. Allow several gigabytes for public downloads and additional space for intermediate files. The original PDF stage expects Georgia (regular, bold, italic) and Arial (regular, bold) in the Windows Fonts directory. The assay manifest contains Windows paths. These instructions target Windows.

Extract files without changing text encodings or line endings. Leave Python assertions enabled. Check that the extraction has no `audit`, `runs`, `replicate`, `offline_failure` or `final` directory left by a previous run.

```powershell
$ErrorActionPreference = 'Stop'
py -3.13 -m venv .venv
if ($LASTEXITCODE -ne 0) { throw 'Virtual environment creation failed' }
$studyPython = (Resolve-Path -LiteralPath '.\.venv\Scripts\python.exe').Path
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:NUMEXPR_NUM_THREADS = '1'

function Invoke-StudyPython {
    & $studyPython -B @args
    if ($LASTEXITCODE -ne 0) { throw "Python failed with exit code $LASTEXITCODE" }
}

Invoke-StudyPython -m pip install -r requirements.txt
Invoke-StudyPython -m pip check
Invoke-StudyPython -c "assert __debug__, 'Python assertions are disabled'"
```

The absolute interpreter path stays valid after changing directories. In a new shell, repeat the variable assignments and function definition. The environment and packages need to be created only once.

## 2. Run the original study

From the archive root run

```powershell
Invoke-StudyPython replay.py
```

This is the original pipeline entry point. It checks the original engine and validation scripts, downloads and verifies 22 core inputs, runs the 50 kb analysis, validates the outputs and compares a cached replay. An intentional empty-cache test under `offline_failure` should return code 2 **inside** the verifier. The outer `replay.py` command should exit successfully.

The same command runs the independent checks, regional refits, calibration simulations, reference sequence and mask retrieval, outgroup analysis, original matching, sensitivity analyses, supplementary table extraction, contact checks and reconciliation. It ends with the original PDFs and their inspection. Its final message refers to the first article. The revised analyses follow below. The helper scripts under `new_review` include historical searches and recovery attempts. Running all those scripts as a batch is unnecessary.

Network access remains necessary after the core enters offline mode. Later stages retrieve additional genome files, chain and repeat tables, masks and Europe PMC supplementary archives. The run can spend considerable time in simulations and in chromosome-by-chromosome processing. Review the terminal output if a file is missing. The downloader may report an unsuccessful request before a later verification step stops.

**Checks before the revision**

| File | Expected result |
| --- | --- |
| `reproduction.tsv` | Matching first and second digests for every deterministic table compared |
| `audit/analysis/models.json` | Main frame of 9,678 pairs with 254 joint positives and 216.669889 expected |
| `audit/specificity.tsv` | Original direct estimate of 1.717878 per 1,000 among 9,176 matched pairs |
| `audit/localized.tsv` and `audit/paired_states.tsv` | Localized calls and the original four-state table |
| `calibration/specificity_replicates.tsv` | Replicates needed by the revised odds-ratio analysis |
| `matched/h_points.tsv` and `matched/m_points.tsv` | Historical controls needed by the rematching verifier |

Use the same extraction for all later steps. The revision reads the original `cache`, `covariates`, `matched`, `calibration`, `new_review/records` and `audit/analysis` paths. A standalone copy of `revision` lacks these inputs.

## 3. Run the revision

Change into `revision` once. The last cross-check reads paths relative to this directory. The paths in these commands supersede project-specific paths in the individual analysis notes.

```powershell
Set-Location -LiteralPath '.\revision'

Invoke-StudyPython partition.py

Invoke-StudyPython match/rematch.py
Invoke-StudyPython match/score.py
Invoke-StudyPython match/verify.py

Invoke-StudyPython estimand/analysis.py
Invoke-StudyPython estimand/scale_check.py

Invoke-StudyPython assay/distribution.py

Invoke-StudyPython cross.py
Invoke-StudyPython check_cross.py
```

The first three branches can be run separately once their original inputs exist. The last two commands require both the rematched controls and the replacement assay results. The checks are part of the analysis. Keep the two matching steps in order so that the control sets and their balance are fixed before marks are read.

| Branch | Where to check the run |
| --- | --- |
| Decomposition | `partition/estimates.csv` and `partition/cells.csv`. The broad and localized component draws are checked against the original audit. |
| Covariate matching | `match/flow.tsv`, `balance.tsv`, `geometry.tsv`, `estimates.tsv` and `checks.tsv` in the same folder. Expect 9,010 near pairs and 3,788 pairs with both distances represented. |
| Association scale | `estimand/observed.tsv`, `calibration.tsv` and `scale_check.json`. The broad ratio of odds ratios is approximately 1.194. The scale check replays 8,000 datasets. |
| Profile replacement | `assay/margins.tsv`, `estimates.tsv`, `peak_qc.tsv` and `verification.json`. The regional and matched denominators remain 9,678 and 9,176. |
| Crossed comparisons | `cross/contrasts.csv`, `changes.csv`, `paired_bands.csv`, `regional_OR.csv` and `thinning.csv`. The identical-fragment intersection contains 8,786 pairs. |

For a quick fixture check, append `--test` separately to `match/rematch.py`, `match/score.py` or `estimand/analysis.py`. Fixture-only runs stop before generating the study tables. To check the revision's bibliographic metadata separately, run `Invoke-StudyPython citations.py` from `revision`. It can query Crossref for missing entries. Inspect its printed messages for retrieval errors.

## 4. Input integrity and recovery

- The original code checks `freeze.json`, the core SHA-256 values in `run_exp2.py`, `extra_inputs.tsv` and two derived-table pins under `new_review`. A changed remote release can prevent exact replay. Record the failed file and source, then recover the matching snapshot if available. Preserve the pins.
- For a fresh attempt at the original pipeline, use a separate clean extraction. The driver deliberately refuses existing run directories. Verified files from `cache` can be reused under the same names. The driver rechecks them. Later public downloads still require access.
- The assay script verifies every file in `assay/freeze.json` relative to the **archive root**. These include the six additional compressed peak sets, the timestamped `assay/processed_sources.json`, the original validation script, study tables and supporting GEO and PMC records. Preserve the original compressed bytes. The exact URLs and digests for the additional peak files are in `assay/processed_sources.json`. If files are missing, restore the pinned originals to the listed paths. A changed web page can fail this check even when the peak tables are unchanged.
- For an exact replay, leave `assay/collect.py` and `assay/freeze.py` unused. The collector rewrites the timestamped manifest and the freeze script creates new files exclusively. They document acquisition and specification for a separate, newly dated study. The distribution driver retrieves missing processed peaks and enforces the original hashes for every computational input. It reports absent supporting web pages under new_review/records and the GSM9458915 control metadata record, which are excluded from the archive and do not enter any calculation. If original snapshots are present it checks those too. The full in-house verification included these records.

If a replacement peak file is missing, the following optional recovery step reads the archived manifest from the `revision` working directory. It only requests missing peak files, verifies each SHA-256 value and leaves existing files untouched. The driver already performs this retrieval, so the manual step is optional.

```powershell
$panel = Get-Content -LiteralPath 'assay/processed_sources.json' -Raw | ConvertFrom-Json
foreach ($item in $panel) {
    if ($item.file -notmatch '^[hm]H3K(27ac|4me1|4me3)\.gz$') { continue }
    $target = Join-Path 'assay' $item.file
    if (-not (Test-Path -LiteralPath $target)) {
        Invoke-WebRequest -UseBasicParsing -Uri $item.url -OutFile $target
    }
    if ((Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash -ne $item.sha256) {
        throw "Unexpected source bytes in $target"
    }
}
```

## 5. Interpreting differences

Compare counts, point estimates, stated intervals and the verification reports. Runtime metadata, timestamps and archive packaging can vary. The primary assemblies are hg38 and mm10. Match calculations use a 201 bp window, a k100 Umap proxy and the original 50 kb gene assignment. Far controls necessarily cross the transcription start under the 5 kb distance caliper. The human replacement reuses CT27, and the mouse replacement changes both cell line and peak processing.

The paired audit and rematching branches resample components formed within the relevant cohort. The assay and crossed analyses form components on the full regional cohort before restricting the weights. This preserves links through genes lost during matching. Equal point estimates can therefore have slightly different intervals. The additive contrast is expressed per 1,000 pairs. The complementary scale uses a log odds-ratio difference and its exponential. Neither measure establishes a causal effect.

## 6. Rebuild the article and figures

After the scientific steps, from the revision directory and the same environment, run

    Invoke-StudyPython figures.py
    Invoke-StudyPython documents.py
    Invoke-StudyPython inspect_pdf.py

The two manuscript formats share the same source text. Pagination can differ in a word processor. Large public downloads, historic journal web pages, review correspondence and author certifications are not part of this archive. The internal review and cover letter are omitted from this public build. The ZIP file includes the metadata for the cited journal articles and a source table for the alternative profiles. Check the source repositories for their own conditions of reuse. The study site tables are distributed separately as Additional file 2.

These commands were designed for the stated Windows environment. The original analysis and extensions were executed in stages. A new complete download from all remote services has not been tested as one uninterrupted run.
