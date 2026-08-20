# ARGOS Tools and Workflows

This repository contains scripts, utilities, and workflow documentation that I developed or used while contributing to the **FDA-ARGOS (FDA dAtabase for Regulatory-Grade micrObial Sequences)** project.

The repository is intended to organize and document computational tools used for identifying, collecting, and processing publicly available pathogen sequencing data for potential inclusion in ARGOS.

## Project Overview

FDA-ARGOS is a curated database of regulatory-grade microbial reference sequences designed to support infectious disease research, diagnostic development, and validation of next-generation sequencing (NGS) technologies.

My work on the ARGOS project primarily focuses on identifying publicly available genomic data for pathogens that are missing or underrepresented in the ARGOS database and preparing those data for further processing and quality control.

## Repository Contents

The tools and documentation in this repository support tasks including:

- Searching NCBI for pathogen sequencing data using NCBI Taxonomy IDs
- Retrieving sequencing read (SRA/SRR) metadata
- Retrieving nucleotide and genome assembly metadata
- Collecting associated BioSample and BioProject information
- Extracting sample collection dates and geographic metadata
- Filtering datasets by collection year
- Organizing candidate assemblies and sequencing reads for ARGOS review
- Documenting workflows used for downstream ARGOS quality control

## General Workflow

The general data collection workflow is:

**Pathogen Selection → NCBI Search → Metadata Collection → Candidate Dataset Review → ARGOS QC → Data Preparation**

Scripts in this repository automate portions of the NCBI search and metadata collection process.

## Repository Structure

```text
argos-tools/
├── README.md
├── scripts/
│   ├── ncbi_reads/
│   ├── ncbi_nucleotide/
│   └── utilities/
├── workflows/
├── examples/
├── docs/
├── requirements.txt
└── .gitignore
```

### `scripts/`

Contains Python scripts used to retrieve and process pathogen sequence information from public databases such as NCBI.

### `workflows/`

Contains documentation describing workflows used during ARGOS data collection, processing, and quality control.

### `examples/`

Contains small example datasets demonstrating expected script inputs and outputs.

### `docs/`

Contains additional notes and documentation related to ARGOS data collection and processing.

## Data Sources

Sequence and metadata used by these tools are primarily obtained from public NCBI resources, including:

- NCBI Nucleotide
- NCBI Assembly
- NCBI Sequence Read Archive (SRA)
- NCBI BioSample
- NCBI BioProject
- NCBI Taxonomy

## Disclaimer

This is a personal repository containing tools and workflow documentation developed or used during my contributions to the ARGOS project.

It is **not an official FDA-ARGOS repository**, and the code and documentation in this repository should not be interpreted as official FDA software, documentation, or guidance.

Large sequencing datasets, internal project data, credentials, and other restricted information are not included in this repository.
