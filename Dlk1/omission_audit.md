# DLK1 manuscript omission audit

4 December 2026. Robin Gounder and Samuel Schmidt manuscript collection.

The reference inventory for this audit is the local ENCODE catalog of prenatal mouse poly(A) RNA transcript quantifications and whole-genome bisulfite calls at the focal locus. The second paper additionally uses liver population and cell collections with distinct eligibility rules. Each sample has an accession, developmental age and an assay-specific denominator in the [prenatal inventory](source_data/dlk1_prenatal_inventory_audit.tsv).

| Comparison | Original coverage | Reconciled coverage and interpretation |
|---|---|---|
| Lead paper, Figure 1b | 112 specimens, 93 above the C+C2 depth threshold | 132 catalogued, 110 above threshold. All 110 have junction C2 share above 50% and M21 share below 50%. All 22 lower-depth points appear as open symbols. |
| Lead paper, developmental direction | Both assays agreed in 13 of 27 contrasts | 16 of 34. Each contrast compares consecutive days, the same strain and tissue, and two eligible specimens per stage. [Contrast table](source_data/dlk1_expanded_adjacent_stages.tsv). |
| Lead paper, Extended Data depth plots | 93 primary-threshold ENCODE specimens | Both plots now use the full catalog. All 110 qualifying specimens have a lower 95% Wilson bound above 50% for the C2 junction fraction. The minimum bound is 55.1%. |
| Lead paper, Figure 4c | Three of five postnatal forebrain stages shown | P0, P3, P14, P28 and P63 now appear, with four libraries per stage. The P14/P0 endpoint control in panel d remains a two-age comparison by design. |
| Lead paper, Supplementary Figures S12 and S13 | Heart lacked E14.5 in S12f. Seven tissue groups lacked E14.5 in the cross-tissue comparisons. | Added facial prominence, heart, intestine, kidney, liver, lung and stomach. Each has two WGBS and two B6NCrl RNA specimens. Focal CpG and RNA move in the same direction in 18/39 intervals, or 17/32 at the RNA depth threshold. The correlation between a regional brain-like methylation change and loss of C donor share is negative (Spearman rho −0.207). |
| Donor–acceptor paper, Figures 1b and 2a | Seven ENCODE livers and 41 libraries across three collections | Fourteen ENCODE livers and 48 libraries qualify. All 48 favor the farther pair at donor D. The between-pair component exceeds the within-pair component in 47. |
| Donor–acceptor paper, Figure 6 and late development | ENCODE trajectory omitted E14, E14.5 and E18 liver preparations | Figure 6 applies its separate threshold within the farther pair, retaining 13 ENCODE livers. E18 C57BL/6J contrasts are +19.01 and +15.02 points for reaching the farther pair. The external E18.5 library gives −0.55 points. Different ages, strains and collections prevent identification of a half-day transition. |
| Donor–acceptor paper, heart | 11 directional ENCODE heart specimens | All 13 informative specimens favor the farther pair. The multiple-testing-adjusted directional probability is 0.0247. Neither E14.5 heart reaches the 20-D-read library threshold. |

## Why the omissions occurred

The original RNA analysis merged a developmental junction inventory with an E14.5 lookup that covered five tissue groups. Matching those records to the complete local catalog found fourteen additional B6NCrl E14.5 specimens and six C57BL/6J liver specimens collected at E14, E14.5 and E18. The two liver strains were kept separate for age-to-age comparisons. The postnatal forebrain figure had an explicit three-age plotting list even though all five stages were present in its source table. Supplementary Figure S12 had a separate plotting script that still read the older data after the first heart correction.

## Exclusions checked

- All 198 fetal libraries in the external terminal-coverage table pass the proximal-coverage rule for lead Figure 4b. Both brain tissues in lead Figure 1d have all five deposited postnatal stages.
- All seven prenatal GSE132034 atlas stages enter the second paper. The single depth-qualified E18.5 atlas library and the two depth-qualified ENCODE E18.0 specimens have separate age labels.
- GSE90047 contains 251 uncultured P1 DLK-positive cells. Twelve additional DLK-positive cells were cultured for two days. The primary within-cell analysis uses the uncultured DLK-positive gate. The revised sensitivity analysis also includes 196 uncultured EpCAM-positive cells from the same experiment. Both gates include the upper- and lowercase spellings of the deposited missing-treatment code. The E18.5 sorted population libraries have 19 and 11 D reads, below the preset minimum.
- The E14.5 RNA and WGBS accessions differ in the restored tissue groups. They support tissue-stage means. They do not form new within-biosample pairs for the companion paper's CpG prediction test.
- The fetal read-model benchmark is an eight-library experiment, and the long-read and protein-structure figures use designated source preparations or structures. Completeness against the ENCODE time matrix applies to the developmental comparisons. This was an audit against the project catalog and specified external collections, not a census of all public DLK1 experiments.
