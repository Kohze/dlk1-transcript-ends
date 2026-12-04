# Dlk1 manuscript

The lead manuscript is [article.pdf](article.pdf). Its [40 supplementary figures](article_supplement.pdf) follow the numbering in the lead article. The [crosswalk](lead_supplement_crosswalk.tsv) maps these to the original research edition. The full research edition and its 45-figure supplement preserve the earlier combined analysis.

[Article figure source index](article_figure_sources.html). Each main figure lists the tables read by its rendering code. From a working copy of the manuscript folder, run `python source_data/render_article_figure.py N` with the Article figure number.

[Supplementary figures](supplementary_figures.pdf) and [supplementary data index](supplementary_data.html). Each supplementary figure links to its vector files and plotting code in the index.

[Article edition](article.pdf) and [LaTeX source](article.tex). This edition contains eight main figures, with additional analyses, figures and tables after the main text. The source-data index uses the full research edition figure numbers. The Article data availability section maps both sets of figure numbers.

Open [the compiled paper](manuscript.pdf) or edit [the LaTeX source](manuscript.tex) and [BibTeX bibliography](references.bib). The thirteen figure PDFs are the vector originals used by LaTeX. Editable SVG copies and tab-separated source data accompany them. The source_data folder contains additional compact files linked by the paper.

To build in this folder, run `latexmk -lualatex manuscript.tex`. With a minimal TeX installation, run LuaLaTeX, BibTeX, then LuaLaTeX twice. The article uses the standard article class, natbib and unsrtnat.

To regenerate Figure 1 from the accompanying source tables, run `python source_data/lead_figures.py` in this manuscript directory with Matplotlib, NumPy and pandas installed. The script writes the vector PDF and SVG into this directory.

Figure rendering was checked with Python 3.11.5, Matplotlib 3.7.2, NumPy 1.26.4 and pandas 2.0.3. The Dlk1 scripts also use SciPy 1.11.1. To regenerate a supplementary figure, open its plotting code from the supplementary data index and run that script with Python from the source_data directory in a working copy. Some scripts also regenerate intermediate tables.

For a pixel-identical rendering with the software versions above, set the Matplotlib backend to QtAgg for supplementary figures S20, S21, S23, S27. The remaining supplementary figures reproduced with Agg. Set the backend before starting Python, for example with `$env:MPLBACKEND = "QtAgg"` in PowerShell.

## Reproducing the annotation comparison

Work in a copy of this folder; the analysis scripts write result tables beside their inputs. The release includes the original per-library tables, human and mouse data accessions, 80,653 locus-selected mouse read sequences with qualities, four transcript reference sets, and per-transcript RSEM results.

1. In source_data, run python fetal_liver_cls_benchmark.py to reconstruct the fixed-estimator comparison. In a clean temporary folder the distributed inputs reproduced 32 summary rows and 160 fold rows to numerical tolerance.
2. In source_data/dlk1_rsem_check, use Python with pandas to run build_refs.py. With RSEM 1.3.3, Bowtie2 2.5.2 and samtools available, run bash run.sh, then python summarize.py. The optional variables DLK1_RSEM_BIN and DLK1_RSEM_PERL specify the executable and Perl library directories. Otherwise the script also searches the existing PATH. A separate clean run reproduced all 32 library-by-reference estimates using the included FASTQs. extract_reads.py can retrieve these reads again from the ENCODE BAMs and verify their identities against the original fragment tables.
3. For the reference-sequence checks, the mm10 chr12 interval 109440000 to 109470000 (zero-based, end exclusive) is supplied locally. Other intervals can use an indexed mm10 FASTA via DLK1_MM10_FASTA or the public UCSC sequence API. The four chain subsets contain complete original chain records overlapping the tested locus; whole-genome chain files are available from the UCSC liftOver downloads. Five supporting analyses were rerun in an isolated copy covering the published primer amplicons, prenatal species comparison, matched CpG analysis, orthologous splice sites and motif scores. Some source retrieval and ortholog analyses require internet access.
4. The article figure source index supplies regeneration commands. All eight main figures regenerated with the same rendered pixels. All thirteen embedded vector drawings in each manuscript edition and all 45 supplementary plates matched their distributed PDFs.

The four RSEM references contain 10 and 16 M21 models and 13 and 19 M39 models, respectively. Within each reference generation the only change is the addition of the six published proximal C/C2 models. The diagnostic junction counts share fragments with the quantifier; this benchmark measures within-library concordance on a locus-selected dataset.

### Figure 1 heart E14.5 correction

The original 112-specimen RNA comparison and the input table for the matched developmental cohort omitted heart E14.5. Panels e and f now include separate ENCODE stage means from [four assay-specific specimens](source_data/lead_heart_E145_specimens.tsv). At the focal CpG the WGBS specimens gave 0/14 and 1/11 protected calls. RNA specimens gave 3/21 and 2/25 C-acceptor reads among reads leaving the shared donor. The plotted means give each specimen equal weight within assay. The RNA and WGBS biosample identifiers differ at E14.5 in all three tissues. The expanded focal-site analysis now includes seven E14.5 tissue groups, with the original biosample-matched tests reported separately.

The [recovery script](source_data/lead_heart_E145.py) uses the local ENCODE file catalog, original heart CpG BED files and RNA run-to-biosample mapping. The [archived junction query](source_data/lead_heart_E145_snaptron.tsv) records the positive-strand donor counts for the four technical RNA runs. To redraw Figure 1 from the accompanying tables, use `python source_data/render_article_figure.py 1`.

### Prenatal inventory reconciliation

[All 132 specimens](source_data/dlk1_prenatal_inventory_audit.tsv) carry their strain, tissue, age, original membership, junction counts and both eligibility flags. Figure 1b and the two read-depth sensitivity plates use this inventory. The original focal cohort is retained for analyses explicitly identified as such. Figure 4c shows all five available postnatal forebrain stages. Supplementary Figures S12 and S13 include the expanded tissue-stage comparisons.

### Figure 1c complete reference comparison

The final category adds the same six capture long-read liver models to M21 and M39 separately. The [M21 calculation](source_data/fetal_m21_six_cls.py) uses the original eight libraries and five fragment-hash folds per library. Each fold's held-out C and C2 counts match those of the M39 comparison. The [per-library table](source_data/fetal_m21_six_cls_end_model_test.tsv) gives a mean absolute error of 23.69 percentage points, compared with 80.17 for native M21. All eight libraries improved over native M21. In each, the single short-end addition to M21 had lower error than the six-model addition. These are separately fitted reference variants, not successive additions. The RSEM realignment experiment is reported separately.
