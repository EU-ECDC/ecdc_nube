# NUBE Usage

## Usage

NUBE can be started with the following command:

```
nextflow run main.nf -c <path/to/your/new/config>
```

NUBE will then run continuously and look for newly created or modified signals to analyse in `data/signals/`. If running NUBE on a server, we recommend using a terminal multiplexer such as `tmux` or `screen`. This allows the pipeline to continue running even if the SSH connection is interrupted.

One signal contains all the information needed to run the analysis for one sample. It is described in detail below. Please ensure to **move the signal files** to the `data/signals/` directory rather than copying them. This is to avoid errors due to the analysis starting on partial signal files.

To terminate the pipeline you can create an empty **STOP** file in the `data/signals/` directory named as `data/signals/STOP`. This will ensure NUBE terminates when all the currently running jobs have finished. You can of course also simply terminate the pipeline directly using Ctrl+c.

## Signal inputs

Analyses are triggered through signals in json format. NUBE constantly checks for signals appearing in `data/signals/` and triggers the appropriate analyses based on type of input data and the expected outputs, which are defined in the "experiment_list" portion of the signal. 

Each json should contain the information needed to run one sample, with the sample ID specified as the key. Please see the various [examples of signals](signals.md) in this repository.

Mandatory fields:
- Defined input in the format of accessions, reads, sequences, or assembly:
  - `accessions`*: SRA or ENA accession to start analysis from publically available reads.
  - `reads`*: Path to fastq file(s), available locally or in cloud.
  - `assembly`: Path to assembly, available locally or in cloud.
  - `sequences`: Path to sequences, available locally or in cloud. Currently used for the experiment `add_to_alignment`.
- `sequencing_technology`*: Sequencing technology used. [ILLUMINA, IONTORRENT, ONT or PACBIO]
- `organism`: Which organism to tailor the analysis for. Available organisms can be found in the [analysis overview](analysis_overview.md).
- `experiment_list`*: Specify one or several post-assembly analyses to perform. The available analysis depending on species is detailed in the [analysis overview](analysis_overview.md).
  - `qc`: Run quality check on the assembly.
  - `allele_call`: Run allele calling with cgMLST or custom schemas.
  - `add_to_alignment`: Add sequences to preexisting phylogenetic tree.
  - `amrfinder`: Run antimicrobial resistance gene profiling.
  - `mlst`: Run multilocus sequence typing.
- `project`: The project name that will be used for naming of the subdirectory for analysis output.

Optional fields:
- `schemas`*: The name of one (or more) schemas to use in allele calling instead of the default schema for the organism.
- `flags`*: Not yet supported.

\* Note that these data should be specified as lists.
