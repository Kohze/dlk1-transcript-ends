# Can one adrenal read connect splice choice, transcript end, parental haplotype and cell context?

A read can connect the first three by sequence. Cellular context comes from other molecules in the same indexed group. It is an inference about a nucleus, subject to ambient RNA and barcode collisions. Neither this inference nor a terminal A run is direct proof of a cell's identity or a native cleavage site.

## Complete selection path

| Step | Retained | Interpretation |
| --- | ---: | --- |
| ENCODE adrenal nuclear RNA | 13,552,702 | 56 files from 28 experiments, 28 PacBio and 28 ONT files |
| At least three disjoint local 17-mer hits | 227 | Both orientations screened |
| Local anchors and downstream sequence | 160 | All in nuclei_exact.tsv |
| Route, outer span and upstream splice | 7 | One additional P25 ONT C2 read lacks the first exact marker and remains excluded |
| Two exact informative strain markers | 6 | All six are TC, consistent with CAST. All six agree with the archived alignment at MAPQ 60 |
| End in the short window | 5 | Last aligned base in mm10 chr12 109460570–109460680 |
| A run and genomic A-content criteria | 3 | One P4 barcode contains both cortical and medullary markers |
| Medullary profile without any competing panel tags | 2 | From distinct animals and different ages and sexes |
| Immediate A run and at least three genes with two tags each | 0 | Stricter sensitivity test |

## The two candidate examples

| Observation | P10 female | P25 male |
| --- | --- | --- |
| ENCODE experiment | ENCSR628CKI | ENCSR399GDY |
| GEO series | GSE320916 | GSE322466 |
| File | ENCFF468IEZ | ENCFF381VIC |
| Nuclear biosample | ENCBS789TOM | ENCBS826WGQ |
| Route | C2 | A |
| Last aligned base, one-based mm10 | 109460623 | 109460625 |
| Intervening bases before A run | 1 | 0 |
| A run | 15 | 61 |
| Medullary gene and tag combinations | 22 | 19 |
| Distinct medullary genes | 8 | 4 |
| Genes requiring at least three matching 31-mers per tag | 8 | 3 |
| Genes requiring at least two tags per gene | 6 | 2 |
| Other panel tags | 0 | 0 |

No pair of fully phased routes shares a barcode within a file. The strain record identifies B6CASTF1/J with background C57BL/6J × CAST/EiJ. The CAST allele is consistent with paternal transmission under this cross direction. There is no reciprocal comparison here. Strain and parent of origin are confounded. RNA abundance, differential imprinting, age and sex effects cannot be estimated from these two observations.

The independent whole-brain dataset GSE246857 gives a useful control. All nine paternal A reads have 13–17 As in the next 20 genomic bases, so none passes the same genomic A-content screen. See ../additional/brain_linkage.tsv. No cell labels were transferred between studies.

## Reproduction and limits

- nuclear_manifest.tsv contains accessions, MD5 values and source URLs. samples.tsv maps files to library and biosample records. The two platforms can sample the same tissue. Use file plus full three-part barcode as the context identifier.
- The local reference comes from fetal_clone_reference.fa. The one-based strain positions are 109459745 and 109460327. End0 is zero-based exclusive and numerically equal to the last aligned one-based coordinate. The tail_As field in nuclei_exact.tsv counts immediate As only. The runA field in joint.tsv permits one intervening base, recorded as offset. The stored strain calls use exact 8-base flanks, with a 12-base sensitivity test. Quality 20 is uniform at these sites.
- nuclear_markers.tsv lists 118,069 words specific to one gene among GENCODE M21 transcripts. Fifty genes are represented. The screen counts distinct gene and terminal tag combinations without error correction. Zero competing markers means zero detected under these rules. The two platform files from each biosample are kept separate. context_test.tsv records the very low coverage at matching barcode strings on ONT.
- joint.tsv and nuclear_alignment.tsv give read identifiers and sequence or alignment evidence for all six fully phased reads. marker_hits.tsv records tag-level hits. The archived alignment checks the same read, so this check cannot establish biological replication.
- For offline replay run python -B analysis/replay4.py from the four-paper root. For a raw rebuild here run python -B raw_replay.py with an optional path to the folder containing accession.fastq.gz and accession.bam files. Without a local folder the script retrieves about 2.4 GB of FASTQ plus the relevant BAM files. It uses a temporary directory, the supplied marker dictionary and archived metadata. The marker.py generator also documents reconstruction from the GENCODE M21 transcript FASTA. Cross-platform replication of the two assignments remains open.
