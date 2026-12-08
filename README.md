# Codon Optimality and Evolutionary Sequence Analysis

An exploratory graduate research project by Lindsay Spence (2021–2022). This repository preserves my early Python work examining synonymous codon usage, amino acid composition, and differences between ortholog-associated and comparison gene populations. It is a historical research archive, not a validated production tool.

## Research questions

* How do relative codon and amino acid frequencies differ across gene populations?
* Can codon-frequency-based scoring characterize and rank coding sequences?
* How do alternative synonymous sequences compare with original coding sequences under a frequency-based scoring scheme?
* Which codon frequency differences warrant further investigation using randomized comparisons?

## Approach

The archived scripts explore GenBank/RefSeq record parsing, NM/NP accession mapping, coding sequence extraction, codon and amino acid frequency tables, manually implemented Pearson correlations, frequency-based sequence scoring, and randomized synonymous sequence generation with translation checks. Additional scripts compare group-level codon frequencies, calculate z-scores and normal-approximation p-values, apply a Bonferroni threshold, and visualize results. These are exploratory implementations, not evidence of experimentally validated codon optimization.

## Repository guide

|Area|Representative scripts in `legacy\_scripts/`|
|-|-|
|Record parsing and identifier mapping|`Task1\_Spence.py`, `creating\_NP\_and\_NM\_dict.py`, `creating\_non\_NP\_and\_NM\_dict.py`, `accession\_gene.py`|
|Population comparison|`Creating\_ortholog\_list.py`, `Ortho\_codon\_bias.py`, `Non\_ortho\_codon\_bias.py`, `G\_codon\_bias\_table.py`|
|Frequency and correlation|`Codon\_freq\_table.py`, `correlation\_coefficient.py`, `Graphing\_Codon\_Frequencies.py`|
|Scoring and synonymous alternatives|`codon\_optimal\_score.py`, `codon\_scoring\_full.py`, `Function\_1.2.py`, `Alternative\_sequences.py`|
|Randomization and statistics|`shuffle\_sequences.py`, `Creating\_codon\_diff\_table(shuffle).py`, `Creating\_P\_value.py`, `Sorting\_codons\_based\_on\_pvalue\_sig.py`|
|Visualization|`Function\_1.2\_graphing.py`, `venn\_diagram\_codons.py`|

All 53 historical scripts are retained, including practice scripts and alternative versions. This is a conceptual map, not a verified execution order. See `ARCHIVE\_MANIFEST.tsv` for provenance and modifications.

## Data and dependencies

The original input files and generated results were not included in the recovered script archive. Examples of expected input names include `GRCh38\_latest\_rna.gbff`, `GCF\_000001635.27\_GRCm39\_rna.gbff`, `HMRDD\_orth.gene`, `refGene.txt`, and intermediate frequency/accession tables. Exact releases and cohort definitions must be recovered before reproducing the study. The scripts use Python, Biopython, pandas, NumPy, SciPy, matplotlib and matplotlib-venn. Historical versions are unknown. `requirements.txt` lists observed third-party imports, not a validated environment.

## Reproducibility and limitations

Do not run the entire directory as a pipeline. Scripts contain hard-coded local input/output filenames and iterative research variants; inspect inputs and outputs before executing individually. Some parsers and row-order assumptions require validation. Randomization, replicate counts, statistical assumptions, multiple testing and biological confounding (including GC composition and ancestry) need modern review. Codon frequency is not necessarily biological optimality. No numerical findings are claimed here because the original data and outputs are unavailable. No runtime validation has been performed for this archive.

## Future improvements

Separate reusable functions from scripts, use versioned reference data and explicit CLI arguments, add deterministic random seeds and synthetic test fixtures, validate coding sequence orientation and accession joins, and compare results against established codon-usage methods. Preserve the historical implementation separately from any future refactor.

## Attribution

Lindsay Spence, graduate research, University of Texas at Dallas. Confirm lab and institutional permission before public release; no software license is assigned here pending that review.

