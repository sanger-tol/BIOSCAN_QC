# BIOSCAN QC
### Version 3.2 (release candidate, branch `tranche1-fixes`). See CHANGELOG.md

Last release: Version 1.0 [November 2024]
<br><br>
This Rmarkdown script generates a BIOSCAN QC report and filters one consensus sequence per sample using output files from mBRAVE. It is designed specifically for processing the Wellcome Sanger Institute BIOSCAN data. <br> <br>
<p align="center">
  <img src="./2024Sep_QC2.png" alt="QC Report"/>
</p>

## What is new in version 3.2 (agreed 17 December 2026)
- **The control mosquito is a spiked specimen and never passes.** A well with **200 or more control mosquito reads** is EXCLUDED (category 16) as a whole, even if another insect's DNA is in it. Below 200 reads the mosquito sequences are removed and the other insect is categorised as usual, as before.
- **Control mosquito recognised more widely**: BIN BOLD:AAA3436, or the mBRAVE name *Anopheles gambiae* (s.s. or s.l.), or a Culicidae sequence 99% or more identical to the control, or an *Anopheles* sequence 93% or more identical to it. Wild *Anopheles* (*claviger*, *atroparvus*, *maculipalpis*: 86–90% identical) are ordinary sequences.
- **Control mosquito reads are the total** over all its sequences in the well (was the largest single sequence).
- Evidence: photo review of every QC v3.1 PASS well with control mosquito reads (17 December 2026): at 200+ reads the photos showed only the spiked mosquito, the mosquito with another insect, or mosquito parts, never a clean insect; below 200 reads they never showed the mosquito.

## What is new in version 3.1 (agreed 16 December 2026)
- **Category 18 (ON_HOLD)**: a 5–49 read main sequence whose strongest weak sequence (1–4 reads) is from a different family, or has no family name even after inference, and has a quarter (25%) or more of the main's reads. Otherwise such wells stay 17 (PASS).
- **Category 19 split by the evidence that cleared the other sequences** (all PASS): 19 = same family only; 21 = at least one different family under 10% of the main's reads; 22 = at least one possible NUMT (stop codons that could not be fixed). A well with more than one reason goes under the riskiest (21, then 22, then 19).
- **15% cap**: a same-family sequence more than 15% from the main (or too short to compare) no longer clears the well (it is held in 9 or 10).
- **Inferred family names in every rule**, including the 10% release rule (was mBRAVE names only).
- **Equal reads**: the main is mBRAVE's primary; a replacement in the BIP step breaks a full tie by the lowest contig number, so a rerun gives the same barcode.
- **Chimera label**: a main sequence that mBRAVE labels as a chimera is kept (as in February 2026) and flagged (`main_chimera_label` in `qc_categories`).
- Category 11 is unchanged (ON_HOLD); moving it to PASS is to be considered.
- Evidence for every rule: the "BIOSCAN QC v3 evidence" slide deck (photo checks, calibration of the 5% inference and of the 15% cap, BLAST of chimera-labelled sequences).

## What is new in version 3.0
- Every specimen gets a category, including FAILED (13–15) and EXCLUDED (16) wells, with the reason recorded.
- Sequences with fewer than 5 reads (weak sequences) are recorded and used to tell categories 1–3 and 4–7 apart.
- New PASS categories 17 (5–49 read main sequence, only weak other sequences) and 19 (other sequences judged not to be a second insect), and the ON_HOLD category 20 (possible NUMT).
- A BIP step corrects stop codons in sequences with 5 or more reads before the categories are assigned.
- Plate and well are taken from mBRAVE's Sample Plate ID, so controls and specimens sit on their own plate.
- New columns record which rule passed each specimen, the real specimen behind each label (`specimen_id`) and whether it goes to BOLD (`bold_upload`).
- The report opens with a batch summary: verdict, batch health against normal ranges, UMI plate check, points to check, image flags with viewers, and what to hold back from BOLD.

## Installation
No installation is required when running this script on Farm.

## Usage
The QC runs as an LSF array job, one element per batch. Each batch has its own folder, its own copy of the script and its own temporary files, so batches can run in parallel. The mBRAVE files are only read (the input folders hold symbolic links).

1. Build the batch list and the input folders (check the printed list first, then run again with `--write`):
```bash
python3 tranche1/v3run/make_inputs.py <mbrave_batch_data folder> <run folder>
python3 tranche1/v3run/make_inputs.py <mbrave_batch_data folder> <run folder> --write
```
   `--only batch3,batch10` limits the list to those batches (writes `batches_pilot.tsv`).

2. Submit from the run folder (example for 5 batches, all at once):
```bash
LIST=batches_pilot.tsv bsub -J "v3run[1-5]%5" < job_v3_array.sh
```
   Per batch this runs BIP, renders the QC report into `<run>/<batch>/qc_v3/`, and compares the result with the February 2026 rerun where a folder of the same name exists. Logs: `<run>/logs/v3.<job>.<index>.out`.

The settings the script reads from the environment (set by `job_v3_array.sh`):

| Variable | Meaning |
| --- | --- |
| `batch_path`, `output_path`, `batch_no` | input folder, output folder and batch name |
| `QC_RULES` | `v3` (version 3.0 categories) or `documented` (the categories as in version 1.0, for comparison) |
| `QC_STEPS` | `infer5,cap15,release10,release_inferred,bip,quarter18,split19` for version 3.1 (the default in `job_v3_array.sh`; version 3.0 was `infer5,release10,bip`; see Glossary) |
| `BIP_CORRECTIONS_DIR` | folder with the BIP corrections for the batch |
| `V3_TOOLS` | folder with `flag_for_images.py` and `generate_plates.py` (image flags and viewers) |

Unit tests (run before a rerun; each prints `ALL TESTS PASSED`):
```bash
module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1
Rscript tranche1/test_categories_v3.R
Rscript tranche1/test_plates_v3.R
```

`QCBioscan_rerun.Rmd` in this branch is the complete version 3.0 script. The scripts `tranche1/apply_tranche1.py`, `apply_tranche2.py` and `apply_v3run.py` record each change as an exact edit to the dev version and can rebuild it (`git show dev:QCBioscan_rerun.Rmd > QCBioscan_rerun.Rmd`, then run the three in that order).

<br>
<p align="center">
  <img src="./2024Sep_QCoutline.png" alt="QC Report"/>
</p>

## Glossary

### Plates and samples
<b>Partner plate</b>: 96-well plate used by BIOSCAN partners, with each well containing a single insect for individual analysis.   <br><br>
<b>UMI plate</b>: 384-well plate used for sample processing and PCR, with four partner plates transferred onto a single UMI plate.  <br><br>
<b>Positive controls</b>: well G12 of each 96-well partner plate containing a synthetic sequence.  <br><br>
<b>Negative controls</b>: two negative control types are used in BIOSCAN. <b>Lysate controls:</b> well H12 and any wells left empty by the partners on partially empty plates; <b>Empty control:</b> one well per plate selected at random [insect automatically excluded].  <br><br>
<b>Sample</b>: each partner plate contains 93 samples - wells where insect specimens are plated and sequenced.  <br><br>
<b>Sequencing batch</b>: a single sequencing run, typically containing 96 partner plates.  <br><br>
<b>Specimen ID (`specimen_id`)</b>: the specimen behind a sample label, without the run suffix, so repeats and test runs of the same well can be compared (e.g. `FRBX_025_rpt_E10` → `FRBX_025_E10`).  <br><br>
<b>Run variant (`run_variant`)</b>: the suffix removed from the label: `rpt` (repeat), `SDC`, or a test run such as `batch39_50nL`, `15cycles`. Test runs are QC'd but not sent to BOLD.  <br><br>

### Sequences in a well
<b>Primary sequence (main sequence)</b>: the sequence mBRAVE reports as the primary for the well, usually the one with the most reads; after the QC steps, the sequence that represents the specimen. The QC replaces it when it is not an arthropod (strongest arthropod sequence), has no taxonomy (most similar arthropod sequence with 5+ reads, step 2.4), has stop codons that could not be fixed (stop-free named sequence with the most reads, same family; full ties by the lowest contig number) or is the control mosquito.  <br><br>
<b>Read share</b>: a sequence's reads divided by the main sequence's reads (a quarter = 25%). mBRAVE counts at most 250 reads per sequence and 2,500 per well.  <br><br>
<b>Secondary sequence</b>: any sequence detected in a well other than the primary sequence.  <br><br>
<b>Read count</b>: the number of reads supporting a sequence in a well.  <br><br>
<b>Real secondary</b>: a secondary sequence with 5 or more reads. Only real secondaries can put a specimen ON_HOLD.  <br><br>
<b>Weak sequence</b>: a secondary sequence with fewer than 5 reads. Weak sequences are recorded (categories 4–7 and 17) but do not put a specimen ON_HOLD.  <br><br>
<b>Overlap distance</b>: the percentage of differing bases between a secondary and the primary sequence, counted over the part where the two sequences overlap (so a shorter but identical sequence is 0% away).  <br><br>
<b>Within 2%</b>: a secondary whose overlap distance to the primary is 2% or less. It is treated as the same specimen (sequencing variation of the same barcode). A pair can only be compared if the overlap is at least 500 bp and 80% of the shorter sequence; otherwise it counts as more than 2% away.  <br><br>
<b>Far secondary</b>: a real secondary that is more than 2% from the primary sequence (or cannot be compared). It may be a second insect, a NUMT, or DNA from another well. A far secondary puts the specimen ON_HOLD (9–12) unless one of the rules below judges it not to be a second insect (category 19).  <br><br>
<b>Conflicting sequence</b>: a secondary sequence more than 2% from the primary sequence (a far secondary). The family or order is recorded as a label (`other_family`).  <br><br>
<b>Consensus sequence</b>: a single sequence per sample chosen through the QC process; usually the primary sequence, though sometimes a secondary sequence is selected.  <br><br>
<b>Similarity score</b>: a metric indicating how closely a sequence matches reference sequences in the database.  <br><br>

### Rules that judge a far secondary (categories 19, 21, 22)
<b>Rule A (same family)</b>: a far secondary that has the same mBRAVE family name as the primary sequence (both named) is not counted as a second insect.  <br><br>
<b>Inferred family name (step `infer5`)</b>: if the primary or a far secondary has no mBRAVE family name, the family of the closest named main sequence in the batch is used when it is within 5% (right in 99.9–100% of tested cases). Version 3.1: used in every rule (rule A, the release rule and category 18). Checked on the full rerun: the closest named main is the same family in 99.94% of 15,975 cases within 5%; only the family is inferred, never genus or species. Recorded in `main_f_used` and `sec_f_used`.  <br><br>
<b>15% cap (step `cap15`)</b>: version 3.1: a same-family far secondary clears the specimen only if it can be compared and is no more than 15% from the primary. At 15–20% the closest named barcode is the same family only 47% of the time, beyond 20% 16%.  <br><br>
<b>Release rule (step `release10`)</b>: a far secondary of another named family with under 10% of the primary's reads is not counted as a second insect (image checks of whole specimens with such a secondary: a second insect in 4 of 109 judgeable photos, against 2 of 50 at 10-25%, 6 of 48 at 25-50% and 15 of 49 at 50% or more; the main sequence's family matched the insect in 115 of 116; Figure 5). Version 3.0 used mBRAVE names only; version 3.1 uses the inferred names as well (step `release_inferred`).  <br><br>
<b>Possible NUMT</b>: a sequence with a stop codon in every reading frame (invertebrate mitochondrial code), so probably a nuclear copy of the mitochondrial gene rather than a second insect. A far secondary that is a possible NUMT after BIP is not counted (step `bip`).  <br><br>
<b>`reason_19`</b>: which of these rules passed the far secondaries of a category 19, 21 or 22 specimen ("same family", "minor other family", "possible NUMT"). Version 3.1 (step `split19`): any "minor other family" -> 21; else any "possible NUMT" -> 22; else 19.  <br><br>
<b>Category 18 (step `quarter18`)</b>: version 3.1: for a 5–49 read main with only weak other sequences, the strongest weak sequence (most reads; ties: lowest contig) holds the specimen if it is more than 2% away, not the same family (inferred names) and has 25% or more of the main's reads (photo check of 75 specimens: the main was the wrong family in 15 of 34 in that zone, 1 of 32 elsewhere). Recorded in `weak18_contig`, `weak18_share`, `weak18_kind`.  <br><br>
<b>`main_chimera_label`</b>: version 3.1: TRUE when mBRAVE labels the main sequence a chimera. The main is kept: 588 of 868 such mains in the full rerun are 99%+ identical to another specimen's barcode, and BLAST of 12 examples found clean full-length matches to one species for 6, and no clear chimera.  <br><br>

### BIP and stop codons
<b>BIP</b>: a tool (version 1.1.0) that corrects small insertions and deletions in a barcode against a reference set, removing false stop codons. Used for sequences with 5 or more reads that have a stop codon in every frame; a correction with more than 3 internal edits is not used.  <br><br>
<b>Category 20</b>: the primary sequence still has a stop codon in every frame after BIP, and no stop-free named same-family secondary with 5 or more reads could replace it (ON_HOLD).  <br><br>

### Decisions and BOLD
<b>Confidence category</b>: a category assigned to each specimen (Table 1).  <br><br>
<b>PASS / ON_HOLD / FAILED / EXCLUDED</b>: PASS = the sequence is used; ON_HOLD = a usable sequence that needs checking before upload; FAILED = no usable sequence; EXCLUDED = control mosquito well.  <br><br>
<b>`bold_upload`</b>: `yes` for PASS specimens that go to BOLD. Internal and BGE plates (BSN, TOL-, BGEP, BGEG, BGKU, BGPT, BGE), EDTA_PLATE, controls and test runs are QC'd but not sent to BOLD (`bold_reason` says why).  <br><br>
<b>`released_by` / `held_by`</b>: the rule that changed the decision compared with the categories as in version 1.0 (e.g. "1d: release rule (other family under 10%)").  <br><br>
<b>`category_no_release`</b>: the category under the version 3.0 rules without the release rule. A specimen that is PASS but not PASS in this column passes only because of the release rule.  <br><br>

### Report
<b>Batch health</b>: measures of the batch compared with normal ranges from batches 60–64 (Revio, 4 splits); older batches may differ for reasons that are not problems.  <br><br>
<b>UMI plate check</b>: a UMI plate is marked low if under 50% of its specimen wells PASS or its median reads per well is under a quarter of the batch median. Internal plates (BSN) and test runs (e.g. 45cycles, 50nL) are left out, as they can be low on purpose. When plates from different partners fail on the same UMI plate, the cause is likely the library or pooling for that UMI plate rather than the specimens.  <br><br>
<b>Image flags (R1–R7)</b>: wells and plates worth checking in the specimen images: R1 row or column with almost no reads; R2 plate with 15 or more wells under 5 reads; R3 negative control with 50 or more reads; R4 positive control under 30 reads or with an insect on top; R5 PASS well whose main sequence is a likely contaminant; R6 plate with under 70% confident specimens; R7 *Anopheles* outside CAMP plates. Internal and BGE plates are not flagged. Flags do not change any decision.  <br><br>

### R&D columns (no effect on decisions)
<b>15% cap (`category_A_infer_cap`, `cap15_would_hold`)</b>: rule A limited to same-family secondaries within 15% of the primary.  <br><br>
<b>Parasitoid/predator pair (`parapred_pair`, `released_parapred`, `category_release_parapred`)</b>: either sequence is in a family or order that can live in or feed on other insects. Recorded for analysis only.  <br><br>
<b>Option columns (`category_documented`, `category_A`, `category_A_infer`, `category_release`, `category_numt`)</b>: the category of each specimen at each step, for comparisons between versions.  <br><br>

## Input
The script requires the following files from mBRAVE:
<i>
<li>sample_stats.txt
</li>
<li>control_pos_stats.txt
</li>
<li>control_neg_stats.txt
</li>
<li>consensusseq.fas
</li>
<li>consensusseq_network.tsv
</li>
</i>
<br>
The fasta file should contain all sequences, not just the consensus sequences determined by mBRAVE. No filtering should be applied when downloading data from mBRAVE. The names of the downloaded files should not be altered and should contain batch numbers and identifiers. <br><br>
Batches sequenced in several splits are combined by `make_inputs.py` (links to every split's files). For BIP, the job reads the BIP-corrected copy of the batch (`<run>/<batch>/bip_corrected/`) and the corrections (`<run>/<batch>/bip/`).<br><br>
Additionally, the script automatically loads a .csv file with UMI indices from the Farm directory. The directories are set automatically and should not be changed <br>

## Output
The script generates the following output files (`<batch>` = batch name):
- <i>QCBioscan_v3_&lt;batch&gt;.html</i><br>Main QC report, starting with the batch summary.
- <i>qc_categories_&lt;batch&gt;.csv</i><br>One row per specimen well (including FAILED and EXCLUDED): category, decision, reason, `specimen_id`, `run_variant`, `bold_upload`, `bold_reason`, the rule columns (`released_by`, `held_by`, `reason_19`, counts of far secondaries passed by each rule, `category_no_release`) and the R&D columns.
- <i>qc_portal_&lt;batch&gt;.csv</i><br>Decision and report card description per specimen.
- <i>filtered_metadata_&lt;batch&gt;.csv</i> and <i>BOLDfiltered_metadata_&lt;batch&gt;.csv</i><br>Metadata of the categorised specimens; the BOLD file holds only PASS specimens with `bold_upload = yes`. Controls are not included.
- <i>filtered_sequences_&lt;batch&gt;.fasta</i> and <i>BOLD_filtered_sequences_&lt;batch&gt;.fasta</i><br>Consensus sequences for the two metadata files (BIP-corrected where a correction was used).
- <i>other_sequences_&lt;batch&gt;.csv</i><br>Every real and weak secondary sequence with its reads, overlap distance, whether it is within 2%, the family names used, and whether and why it was passed (`pass_far`, `pass_reason`).
- <i>all_arthropod_sequences_&lt;batch&gt;.csv</i><br>All arthropod sequences of the batch before categorisation.
- <i>bip_corrections_&lt;batch&gt;.csv</i> and <i>bold_changes_&lt;batch&gt;.csv</i><br>BIP corrections used, and every specimen whose BOLD sequence differs from mBRAVE's main sequence, with the reason.
- <i>plate_assignment_&lt;batch&gt;.csv</i><br>Plate, row and column of every well, from mBRAVE's Sample Plate ID.
- <i>&lt;batch&gt;_image_flags.csv / .txt</i>, <i>&lt;batch&gt;_image_flags_gallery.html</i>, <i>&lt;batch&gt;_image_flags_on_plates.html</i><br>Image flags and two viewers (images load from the image server). A `_WARNING.txt` file is written when more than 300 wells or 10 plates are flagged.
- <i>read_summary_metadata.csv</i><br>Summary statistics for the sequencing batch including sample numbers, control statistics, and number of samples assigned to all confidence categories [see Table 1]. The tables can be combined across the batches to compare sequencing batches and to calculate statistics. (The step that writes this file is currently switched off in the script.)
- <i>qc_version.txt</i><br>Script version, rules, steps, BIP input and render time.
- <i>retained_*_percentage_&lt;batch&gt;.csv</i><br>Number and percentage of samples retained per partner, partner plate and UMI plate.
- <i>conflicts_&lt;batch&gt;.csv</i><br>Secondary sequences of a different family or order with good read support [> 50 reads or 50% or more of the primary sequence reads], for further analysis of parasites, symbionts and interactions. Not used to exclude samples.
- <i>tar_nem_rot_ann_&lt;batch&gt;.csv and wolbachia_&lt;batch&gt;.csv</i><br>Non-Arthropod sequences and metadata retained for further exploration. These files are not filtered for number of reads nor contain quality categories.
- <i>changes_vs_feb2026_&lt;batch&gt;.csv</i><br>Written by the job: specimens whose decision or category differs from the February 2026 rerun.

## Documentation
The QC process is divided into three parts:<br>
1. <i>Assessment of the sequencing batch</i><br>
2. <i>Assessment of sequence conflicts and contaminants</i><br>
3. <i>Final assessments and plots </i><br><br>

The batch summary at the top of the report brings together the results of all three parts: the verdict, the batch health table, the UMI plate table, numbered points to check (each with the evidence and an action), FAILED wells with 50 or more raw reads, what to hold back from BOLD, the decisions and categories, and the image checks.<br><br>

<i>Assessment of the sequencing batch</i><br><br>
The script evaluates the quality of the sequencing batch by providing statistics for both control and sample data, and quality assessments of the partner and UMI plates.<br>

1.1. Statistics for the positive controls <br>
- Total number of positive controls per batch and per plate.
- Total number of reads in positive controls.
- Maximum and minimum number of reads in positive controls and the associated positive control samples.
- Median, average, standard deviation, and quantiles calculated for the positive control reads in a given batch.
- Histogram showing the read count distribution across positive controls
- Number and names of positive controls in the lower 5% quantile and the names of associated partners.

1.2. Statistics for the negative controls <br>
- Total number of negative controls. Numbers of empty and lysate negative controls in a given batch.
- Number of negative controls per plate.
- Total number of reads in empty and lysate negative controls.
- Minimum and maximum number of reads in empty and lysate negative controls.
- Number of empty and lysate negative controls with 0 reads.
- Median, average, skewness, and quantiles calculated for the empty and lysate negative controls.
- Histograms showing the read count distribution across empty, lysate, and all negative controls.
- Number of empty and lysate negative controls in the upper 5% and 3% quantiles and the names of associated partners.

1.3. Statistics for the samples <br>
- Total number of samples in the batch.
- Total number of partner plates in the batch.
- Total number of sample reads.
- Maximum and minimum number of sample reads [including number of samples with 0 reads if present].
- Median, average, standard deviation, skewness, and quantiles.
- Histogram showing the read count distribution for all samples.
- Number of samples in the lower 10% and 5% quantiles and the names of associated partners.
- Number of samples with 0 reads.

1.4. Partner plate boxplot <br>
The plot shows the total read count per sample for each partner plate [each box]. Box colours indicate partners. The grey horizontal line shows the median, while the brown horizontal line indicates the mean. Blue data points show empty negative controls. Navy data points show lysate negative controls. Green data points show positive controls.
Boxes that are grey inside show plates where the 75th percentile of the data is lower than expected mean read count. These plates are flagged as 'low-performance' and need further attention.

1.5. UMI plate boxplot <br>
The plot shows the read count per sample for each UMI plate [each box]. Data point colours indicate partners. The grey horizontal line shows the median, while the brown horizontal line indicates the mean. Blue data points show empty negative controls. Navy data points show lysate negative controls. Green data points show positive controls. Boxes that are grey inside show plates where the 75th percentile of the data is lower than expected mean read count.
Purple data points transfer the information from the partner plate boxplot. Namely, all purple data points are samples from the 'low-performance' partner plates. The percentage of samples from the low-performance partner plates that are present in the low-performance UMI plates is displayed below the plot. Usually, the 'low-performance' of UMI plates is caused by accumulation of samples from 'low-performance' partner plates, therefore, it is a carry-on effect and not the failure of UMI plates. When plates from several partners are low on the same UMI plate, the UMI plate check in the batch summary (version 3.0) flags it.

1.6. Further, read counts in positive controls in the lower 5% quantile are compared to the average read counts in the samples from the corresponding plate to assess whether the positive control failed or the entire plate has low read count.

1.7. All 'low-performance' partner plates are displayed as heatmaps to facilitate manual evaluation process. Plates flagged as 'low-performance' are not automatically eliminated. Flagged plates should be examined and re-sequenced if required. Each plate heatmap has a colour key on one fixed scale.
<br><br><br>
<i>Assessment of sequence conflicts and contaminants</i><br><br>
At this point, control samples are no longer included. No samples have been removed other than samples with 0 read count. First, the script will merge the mBRAVE consensusseq_network.tsv and consensusseq.fas. An error message is displayed if any of the sequences is not matched to the corresponding sample record. Plate and well of every sequence are taken from mBRAVE's Sample Plate ID.

2.1. Positive control as contamination source <br>
- List of non-positive control samples that contain positive control reads [based on the positive control OTU].
- Number of samples with positive control reads as primary or secondary sequence.
- Plate plots showing the location of positive controls [contamination source] relative to the contaminated samples on both partner and UMI plates. Each plot displays all samples with detected positive control sequences across the entire sequencing batch.
- Histogram of read counts of all secondary sequences across all samples. This can be used to assess whether the contamination level in samples that contain secondary positive control sequences is comparable to the contamination level in samples that contain other unidentified sequences [potential micro splashes].
- At this point, if there's a sample with positive control as a primary sequence, it is going to be replaced with the best [highest read count and similarity score] secondary arthropod sequence or excluded if there's no suitable sequence replacement.


2.2. Negative control contamination<br>
- Distribution of read counts in negative controls - primary and secondary sequences. At this point negative controls are pooled together and no differentiation between empty and lysate controls is applied. Contamination source can be either primary or secondary contig within samples!
- A table of families that are the most common sources of contamination in negative controls.
- Two heatmaps [for partner and UMI plates] showing contamination levels and potential sources. Colour of the squares reflect the number of reads. Negative controls are outlined, colour of the outline correspond with partners. Squares that are not outlined represent potential sources of contamination within plates: identical sequences found within these wells and negative controls. Negative controls with within the higher 2% quantile of reads have thicker chartreuse outline.<br><b>NOTE:</b> No Bovidae reads are included at this step. The current setup allows for a change of 2 nucleotides in the sequence - the sequences found in samples and the negative controls may not be 100% identical [minimum ~99.5%]. This approach is designed to account for potential technical sequencing errors and to identify the most probable source of contamination, rather than accommodating interspecific variation, which can reach approximately 2% sequence dissimilarity.
- The current script allows for a change of 2 nucleotides in the sequence - the sequences found in negative controls and potential corresponding sources of contamination within a plate may not be 100% identical [minimum ~99.5% identity]. This threshold does not impact whether or not any samples pass the QC process and are here just for visualisation purposes to better understand what may be happening on the plates.


2.3. Assessment of primary and secondary sequences<br>
- Number of samples with a primary sequence only.
- Number of samples with primary and secondary sequences.
- Number and percentage of chimeric primary sequences.
- Number and percentage of chimeric secondary sequences.
- Number and percentage of EXCLUDED primary sequences.
- Number and percentage of primary sequences with no taxonomy assigned.

2.4. Samples with no taxonomy assigned are examined next. The first plot shows three histograms of sequence length distribution: I. All sequences; II. A random sequence subset; III. All samples with no taxonomy assigned. These plots were used to evaluate whether shorter sequences systematically do not get mBRAVE taxonomy assigned to them. The script identifies sequences shorter than expected within those without assigned taxonomy and replaces them with the most similar longer secondary sequence within the well that has 5 or more reads [on average 100 bp longer; Levenshtein distance < 150]. The replaced sequence becomes a secondary sequence.

BIP step (before 2.5). BIP v1.1.0 is run on sequences with 5 or more reads that have a stop codon in every frame. A correction is used only if BIP marks it as an automatic edit (not a possible NUMT), it has at most 3 internal edits, and the result has a stop-free reading frame. Only internal edits are used; the original ends of the sequence are kept. Then:
- if step 2.4 replaced a main sequence that is stop-free after BIP and whose family can be inferred, the original main sequence is kept;
- a main sequence that still has a stop codon in every frame is replaced by the stop-free secondary of the same named family with 5 or more reads (most reads first);
- if there is none, the specimen is category 20 (possible NUMT, ON_HOLD).
All corrections and replacements are listed in `bip_corrections_<batch>.csv` and `bold_changes_<batch>.csv`; corrections with 2–3 fixes are listed for review before BOLD upload.

2.5. The next step is evaluation of samples where the primary sequence is not an arthropod. Visual examination of over 50 photos revealed that when the primary sequence comes from Bovidae, Nematoda, Annelida, Wolbachia, Rotifera, Tardigrada or human, the best [highest read count and similarity score] secondary sequence comes from the arthropod plated in the well, unless any other errors, including sequencing errors occur. Therefore, the primary non-arthropod sequences get removed and replaced by the best secondary sequence (matched by contig). The report displays the number of primary non-arthropod sequences in a batch by phylum. Samples where exclusively non-arthropod sequences were detected are category 15 (FAILED). At this point Nematoda, Tardigrada, Rotifera, Annelida, and Wolbachia sequences and sample information gets saved to separate output files.

2.6. In the next step, the script detects the control mosquito: <i>Anopheles gambiae</i> specimens spiked into BIOSCAN plates as internal controls (version 3.2). A sequence is the control mosquito if its BIN is BOLD:AAA3436, or mBRAVE names it <i>Anopheles gambiae</i> (s.s. or s.l.), or it is Culicidae and 99% or more identical to the control reference, or <i>Anopheles</i> and 93% or more identical (500+ bases compared). Every well with control mosquito reads is recorded on every plate (`mosquito_reads` = total reads of its control mosquito sequences; every sequence in `control_mosquito_<batch>.csv`, with how it was matched and what happened to the well). The control mosquito is never the barcode. A well is category 16 (EXCLUDED) if it has 200 or more control mosquito reads (the spiked specimen is in the well, whatever else is there), or 5 or more control mosquito reads and no other arthropod sequence with 5 or more reads; fewer than 5 control mosquito reads and nothing else is category 14 (FAILED). Otherwise the control mosquito sequences are removed, the strongest other arthropod sequence becomes the main sequence if the mosquito was the main, and the usual categories apply. Wild <i>Anopheles</i> species are ordinary sequences. The QC report includes a table listing partner plates where <i>Anopheles</i> sequences were detected, indicating whether each sequence was classified as primary or secondary.

2.7. In the next step, the secondary arthropod sequences in the remaining samples are evaluated. The report displays how many samples have no conflicting sequences at all, meaning that in a given well only one sequence is present. Sequences with fewer than 5 reads are recorded as weak sequences (`other_sequences_<batch>.csv`) and kept for the categories; a primary sequence with fewer than 5 reads is category 14 (FAILED). Fewer than 5 reads cannot confidently support a sequence. This threshold was established based on the manual examination of 30 photos per read count per sample [Figure 1] and the average of 4.8 read support for the secondary sequences across the sequencing batches, which means that 5 reads can come from contamination or secondary sequencing signal and cannot confidently support consensus sequences.

<p align="center">
  <img src="./taxonomy_family_level2.png" alt="QC Report"/>
</p>
<b>Figure 1. A.</b> Photo examination and identification to the family level indicate that family-level taxonomic identification by mBRAVE is more accurate for samples with higher read support. Specifically, when samples have only one read, the majority of specimens are assigned incorrect family-level taxonomy. In samples with five or more reads, the error rate was found to be ~10%. This error rate is significantly reduced when the read count reaches approximately 50 reads for the consensus sequence. These cut-offs [5 and 50 reads] were applied to sample quality scores to exclude samples with insufficient read support [fewer than 5 reads] and those with conflicting sequences [fewer than 50 reads].
<b>B.</b> Breakdown of the number of samples from 23 sequencing batches categorised by read count. The majority of samples have over 200 reads supporting the consensus sequence. The likelihood of accurate taxonomy assignment does not change significantly across categories, except in cases where samples with more than 100 reads have fewer instances of no taxonomy assigned. It is crucial to note that the taxonomy assigned to samples by mBRAVE may still be incorrect, as shown in the first plot.
<br><br>
<p align="center">
  <img src="./contaminant_level.png" alt="QC Report"/>
</p>
<b>Figure 2. A.</b> Eight <i>Anopheles</i> sp. individuals were randomly added to the Campus Plates [Wellcome Sanger Institute]. The plot represents the read count of these mosquitoes detected in other samples as secondary [contamination] sequences In 99% of cases, the read support for these secondary reads was approximately 52 reads or lower. Therefore, we apply a cut-off of 50 reads to support primary sequences in samples with any secondary reads detected, as the detected sequence may represent contamination rather than the actual insect.
<b>B.</b> Distribution of read support in the empty negative controls. Empty negative controls are randomly selected by excluding an insect from each plate. In 95% of cases, the primary sequences detected in these controls had around 30 reads supporting them, which is lower than the 50-read threshold. However, we did observe read counts as high as 320, indicating that cross-plate contamination, though rare, can occur at relatively high levels. In these cases, the primary sequence from the sampled insect may "compete" with the contaminant sequence. Based on this information, we temporarily exclude any samples with secondary sequences that have more than 5 reads of support and retain them for further conflict assessment.
<br><br>

2.8. Next, information about secondary sequences that conflict with the primary sequence is saved to another separate file. Conflicts are defined as cases where primary and secondary sequences within a sample have different family or order classifications. Conflicts are saved for further evaluation. Additionally, samples with conflicting sequences are flagged if the secondary sequence is supported by at least 50% of the read count supporting the primary sequence or by 100 reads when the primary sequence is supported by more than 200 reads. These thresholds are designed to identify samples likely containing multiple insects, based on manual photo examination. They are not used to exclude any samples but to facilitate further analysis of conflicts.

2.9. In the next step, every specimen gets a confidence category [Table 1]. Each real secondary is compared with the primary sequence by overlap distance; far secondaries are then judged by rule A (with inferred family names), the release rule and the possible-NUMT check (see Glossary). All secondary sequences are then removed from the metadata, leaving the consensus sequences; every secondary is kept in `other_sequences_<batch>.csv`.

| Category | Result | Reads (main sequence) | What it means | Report card description |
| --- | --- | --- | --- | --- |
| <b>1</b> | PASS | > 200 | Only one sequence in the well. There is no other sequence, not even one with 1–4 reads. | A single sequence present (>200 reads) |
| <b>2</b> | PASS | 50 - 200 | Only one sequence in the well. | A single sequence present (50 - 200 reads) |
| <b>3</b> | PASS | 5 - 49 | Only one sequence in the well. | A single sequence present (5 - 49 reads) |
| <b>4</b> | PASS | > 200 | Every other sequence has only 1–4 reads, and all are within 2% of the main. | Multiple sequences present with one dominant (>200 reads); other sequences are supported by fewer than 5 reads |
| <b>5</b> | PASS | 50 - 200 | As category 4. | Multiple sequences present with one dominant (50 - 200 reads); other sequences are supported by fewer than 5 reads |
| <b>6</b> | PASS | > 200 | Every other sequence has only 1–4 reads, and at least one is more than 2% different from the main. Sequences this weak cannot hold the specimen. | Multiple sequences present with one dominant (>200 reads); other sequences are supported by fewer than 5 reads |
| <b>7</b> | PASS | 50 - 200 | As category 6. | Multiple sequences present with one dominant (50 - 200 reads); other sequences are supported by fewer than 5 reads |
| <b>8</b> | PASS | 50 or more | Other sequences with 5 or more reads, but all within 2% of the main. | Multiple sequences present but all differ by 2% or less; one sequence is dominant (50 or more reads) |
| <b>17</b> | PASS | 5 - 49 | Every other sequence has only 1–4 reads. The strongest of them is within 2% of the main, the same family (mBRAVE or inferred family), or has a read share under a quarter (fewer than 25% of the main's reads). | Multiple sequences present with one dominant (5 - 49 reads); other sequences are supported by fewer than 5 reads |
| <b>19</b> | PASS | 50 or more | Other sequences with 5 or more reads that are more than 2% different from the main, but all are the same family as the main (mBRAVE or inferred family) and no more than 15% different from it. | Other sequences present, same family as the dominant sequence (50 or more reads) |
| <b>21</b> | PASS | 50 or more | As category 19, but at least one of those sequences is from a different family (mBRAVE or inferred family) and has fewer than 10% of the main's reads. Any others are the same family (no more than 15% different), or have stop codons that could not be fixed (likely NUMTs). | Other sequences present; a different family at under 10% of the dominant sequence's reads (50 or more reads) |
| <b>22</b> | PASS | 50 or more | As category 19, but at least one of those sequences has stop codons that could not be fixed by BIP correction (likely NUMT). Any others are the same family (no more than 15% different). | Other sequences present; likely NUMT alongside the dominant sequence (50 or more reads) |
| <b>9</b> | ON_HOLD | > 200 | At least one other sequence with 5 or more reads is more than 2% different from the main and is not cleared as in categories 19, 21 or 22: for example a different family with 10% or more of the main's reads, a same-family sequence more than 15% different from the main, or a sequence with no family name even after inference. | Multiple sequences present, further QC required |
| <b>10</b> | ON_HOLD | 50 - 200 | As category 9. | Multiple sequences present, further QC required |
| <b>11</b> | ON_HOLD | 5 - 49 | Other sequences with 5 or more reads, but all within 2% of the main. | Multiple sequences present, further QC required |
| <b>12</b> | ON_HOLD | 5 - 49 | At least one other sequence with 5 or more reads is more than 2% different from the main. The checks of categories 19, 21 and 22 apply only from 50 reads. | Multiple sequences present, further QC required |
| <b>18</b> | ON_HOLD | 5 - 49 | Every other sequence has only 1–4 reads, but the strongest of them is more than 2% from the main, from a different family (mBRAVE or inferred) or has no family name even after inference, and has a read share of a quarter or more (25% or more of the main's reads). Photo checks showed the main is often not the insect in the well here. | Multiple sequences present, further QC required |
| <b>20</b> | ON_HOLD | 5 or more | The main sequence has stop codons that could not be fixed by BIP correction (likely NUMT), and no stop-free sequence of the same family with 5 or more reads could replace it. | Possible NUMT: the sequence has a stop codon, further QC required |
| <b>13</b> | FAILED | 0 | No reads. | No sequence obtained |
| <b>14</b> | FAILED | 1 - 4 | Only arthropod sequences with 1–4 reads: too few reads to trust. | Insufficient reads: arthropod sequence supported by fewer than 5 reads |
| <b>15</b> | FAILED | any | Only non-arthropod sequences (for example cow, human, Wolbachia, nematodes). | Non-arthropod sequence only |
| <b>16</b> | EXCLUDED | any | Control mosquito reads ≥ 200; or ≥ 5 control mosquito reads and no other arthropod sequence with ≥ 5 reads. Where control mosquito reads are < 200, the mosquito sequences are removed and the other insect is categorised as usual. | Control mosquito detected |

<b>Table 1.</b> QC categories, results and report card descriptions (version 3.1), grouped by result: PASS, ON_HOLD, FAILED, EXCLUDED. The numbers are kept as before so outputs stay comparable across versions; 17-22 were added in versions 3.0 and 3.1. Inferred family = mBRAVE's family name or, when mBRAVE gives none, the family of the closest named main sequence in the batch within 5%; read share = reads / main sequence reads.

- A sequence needs **5 or more reads** to count (real). Sequences with **fewer than 5 reads** are weak (categories 4 to 7 and 17). Secondary sequences average 4.8 reads across batches, so fewer than 5 reads is within background contamination.
- **Far secondary** = a real secondary more than 2% from the main sequence (see Glossary).
- Categories 9 to 12, 18 and 20 are **ON_HOLD** on the portal: the specimen has a usable sequence that needs checking before upload.
- Categories 13 to 16 are written by the script with the reason (`qc_categories_<batch>.csv`).
- PASS specimens on internal and BGE plates, controls and test runs are not sent to BOLD (`bold_upload`).

<p align="center">
  <img src="./docs/figures/release_rule_10pct.png" alt="Release rule evidence"/>
</p>
<b>Figure 5.</b> Evidence for the release rule (category 19: a far secondary of another family with under 10% of the main sequence's reads does not hold the specimen). Specimen photos of whole specimens were scored for one or two insects, only counting a second insect that can be seen. <b>A.</b> Every photographed whole specimen with a far secondary, by the secondary's share of the main sequence's reads and its distance from the main sequence; red = two insects seen. The 39 specimens whose secondary has more reads than the sequence kept as the main sequence (main sequence replaced because it had no family name or a stop codon; all one insect, family name missing) are shown together at the right. <b>B.</b> Other-family secondaries by read share: two insects in 1 of 53 photos under 5% and 3 of 56 at 5-10% (4 of 109 under 10%), against 2 of 50 at 10-25%, 6 of 48 at 25-50% and 15 of 49 at 50% or more (the bands above 10% topped up to about 50 photos each, scored blind to the read share). Under 10% together: 4 of 109 (95% interval 1-9%). The share of photos with two insects rises with the secondary's share of the reads (trend test across the five bands, p < 0.0001; under 10% against 25% or more, 4 of 109 against 21 of 97, Fisher's exact p < 0.0001). 10-25% (2 of 50) does not differ from under 10%, so the rise is seen from about 25%; 10% is a cautious threshold below that. <b>C.</b> For the specimens the rule releases, the main sequence's family matched the insect in the photo in 115 of 116 judgeable photos. Whiskers are exact 95% intervals. Both insects in a two-insect well come from the same catch, so the reported species is a true occurrence either way; the threshold was kept at 10%.
<br><br>

The report displays the above table with the number of samples assigned to each category. The categories are also included in the final sample metadata. The Decision column indicates whether the samples assigned these categories are going to be included in the BOLD upload.

<p align="center">
  <img src="./qc-catogory-boxplot.png" alt="QC Report"/>
</p>
<b>Figure 3.</b> Number of samples assigned to each of the quality scores within 20 sequencing batches (version 1.0 categories). The majority of samples are of good quality and contain neither conflicting nor secondary sequences. Samples within categories 9 to 12 will be examined further.
<br><br>
<p align="center">
  <img src="./taxonomy_bias.png" alt="QC Report"/>
</p>
<b>Figure 4.</b> Evaluation of order-level taxonomic assignment to samples based on their read support for the primary consensus sequence. The plot on the right shows the breakdown of small insect orders. The distribution of orders is not associated with read support, indicating that no specific orders are more likely to be poorly sequenced or excluded due to the applied quality control cut-offs, thereby causing potential biases in the data. The only order found in categories that could potentially be excluded if secondary sequences are present is Megaloptera. However, as only a few individuals from this order were detected, further evaluation is necessary to assess any potential biases.
<br><br>
<i>Final assessments and plots </i><br><br>
3.1. This part contains:
- Big heatmaps showing the number of sequenced reads per plate well.
- Two similar heatmaps showing the read support for the consensus sequence. The first heatmap displays all retained consensus sequences, the second heatmap shows only the samples in which the decision category indicates they will be retained for BOLD upload.
- Histogram showing the sequence length distribution across the retained samples.
- Tables with percentages of retained samples per partner, partner plate, and UMI plate. These tables are also saved as .csv files in the output directory.
- All partner plates and UMI plates displayed as heatmaps, and the plate heatmaps by category.
