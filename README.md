AI-based README
# Prokaryotic ORF Annotation Tool

## Overview
A Python-based bioinformatics tool designed to identify Open Reading Frames (ORFs) in prokaryotic DNA and RNA sequences and annotate predicted coding regions using BLASTp.

The program uses Biopython for sequence processing and translation, then compares predicted protein sequences against a reference protein database to identify potential matches.

## Features
- Parses DNA and RNA sequences from FASTA files.
- Generates six reading frames, including reverse-complement sequences.
- Identifies ORFs using start and stop codons.
- Supports optional start-codon requirements.
- Filters ORFs based on minimum sequence length.
- Translates predicted ORFs into protein sequences.
- Uses BLASTp to compare predicted proteins against a reference database.
- Generates annotated GFF3 and TSV output files.

## Technologies
- Python
- Biopython
- NCBI BLAST+
- FASTA
- GFF3

## Output Files
- `blastp_query.fasta` – Translated ORF sequences submitted to BLASTp.
- `blastp_results.tsv` – BLASTp alignment results.
- `annotated_orfs.gff` – GFF3 file containing annotated ORFs.
- `orf_summary.tsv` – Summary of predicted ORFs and their annotations.
- `run_summary.txt` – Summary of the program execution.

## Future Improvements
- Expand supported start codons.
- Improve handling of overlapping and nested ORFs.
- Add support for additional BLAST search methods.
- Improve error handling and output management.

## Project Context
Developed as a bioinformatics programming project to explore computational gene prediction, sequence analysis, and protein annotation.

*This project is intended for educational and research purposes. Predicted ORFs and BLAST matches should be independently evaluated before being treated as confirmed gene annotations.*
