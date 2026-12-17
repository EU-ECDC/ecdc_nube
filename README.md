# NUBE
## Introduction
NUBE (NUBE is an Ultrafast Bioinformatic analyses calculation Engine) is the ECDC's calculation engine for genomic analyses. It relies on containerization and version control to ensure reproducibility, and on a workflow management system to guarantee portability, orchestration, parallelization, and robustness.
The system can leverage cloud infrastructure for scalability, although this is not a strict requirement. NUBE is also modular by design, allowing it to be adapted to different analytical needs.

The current implementation relies on Docker for containerization, git for version control, NextFlow as workflow management system and Microsoft Azure as cloud provider.

### A modular system 
NUBE was designed following a modular approach. Currently there is a main module (main.nf), which is designed to handle genome assemblies and cgMLST allele calling operations. Other specialised modules were created for other type of analyses including QC, AMR or advanced typing analyses. Such modules can be found on the `modules/` folder. The idea is that the user should be able to strip part of the workflow to use it for individual task or as a base for ad-hoc analysis.

## Installation

### Requirements

- Install [nextflow](https://docs.seqera.io/nextflow/install)
- Install [Docker](https://docs.docker.com/engine/install/)
  - Optionally, you can use any of the supported [container platforms](https://docs.seqera.io/nextflow/container), package managers  like [conda](https://docs.seqera.io/nextflow/conda), [spack](https://docs.seqera.io/nextflow/spack) or the container provisioning service [wave](https://docs.seqera.io/nextflow/wave) that are supported in nextflow. However, we have only supplied preinstalled bioinformatic softwares required in NUBE in the form of docker images.

### Bioinformatic software dependencies

In order to run the pipeline (or parts of it) you need to install the tools used in the analysis. At ECDC we have opted for using individual Docker containers for each process in the pipeline. You can either use the prebuilt docker images from [here](XXX) or rebuild them using the Dockerfiles in [this repository](XXX).

### Create your own config file

NUBE is written in nextflow, which offers high flexibility in terms of the surrounding system. Configuring how and where to run the analysis and which run parameters and other settings to use is done in the nextflow config files. As NUBE is run, it will search for nextflow config files in multiple locations as described in the [nextflow documentation](https://docs.seqera.io/nextflow/config#configuration-files). NUBE also uses configurations in additional config files stored in the [conf directory](XXX). As you perform the setup please adapt the config file as follows:
- Copy the **nextflow.config** file in this repository.
- Define process executor to use and any associated executor specific settings.
  - Each process can be executed locally on your system, in the cloud or using HPC schedulers as described in the [nextflow documentation](https://docs.seqera.io/nextflow/executor).
- If you would like to use your own dockerhub repository, set **containerRepository** accordingly. 
- If you use cloud storage solutions for input or output files, please add environment variables for access as described in the [configuration for the cloud solution](https://docs.seqera.io/nextflow/reference/config). 
- Define location for storing output by updating the **output** parameter.
- Set paths for your input reference files and databases that you plan on using during analysis. More information about these input data types are available in the [usage documentation](docs/usage.md). Available parameters to set are:
  - **allelecallSchemas** - Path to allele calling schemas
  - **mlstSchemas** - Path to mlst schemas
  - **speciesReferences** - Path to species reference files
  - **phylogenyAlignments** - Path to existing viral phylogenies
  - **pulsenetQCKB** - Path to QC KB file used by Pulsenet2.0

The above points should cover most use cases, but please refer to the [netflow config documentation](https://docs.seqera.io/nextflow/reference/config) for the full list of available configurations.

## Signals
Analyses are triggered through signals in json format. NUBE constantly checks for signals appearing on `data/signals/` and triggers the appropriate analyses based on type of input data and the expected outputs, which are defined in the "experiment_list" portion of the signal. 

Each json should contain the information needed to run one sample, with the sample ID specified as the key as seen below in the signal example.

Mandatory fields in the json input:
- Defined input in the format of accessions, reads, sequences, or assembly:
  - `accessions`*: SRA or ENA accession to start analysis from publically available reads.
  - `reads`*: Path to fastq file(s), available locally or in cloud.
  - `assembly`: Path to assembly, available locally or in cloud.
  - `sequences`: Path to sequences, available locally or in cloud. Currently used for the experiment `add_to_alignment`.
- `sequencing_technology`*: Sequencing technology used. [ILLUMINA, IONTORRENT, ONT or PACBIO]
- `organism`: Which organism to tailor the analysis for. Available options can be found in the [settings](https://github.com/EU-ECDC/ecdc_nube/blob/main/settings.json).
- `experiment_list`*: Specify one or several post-assembly analyses to perform. The following analyses are available:
  - `qc`: Run quality check on the assembly.
  - `allele_call`: Run allele calling with cgMLST or custom schemas.
  - `add_to_alignment`: Add sequences to preexisting phylogenetic tree (HAVISO and POLIISO only).
  - `amrfinder`: Run antimicrobial resistance gene profiling (CAMPISO, ECOLIISO, SALMISO only).
  - `mlst`: Run multilocus sequence typing (CAMPISO only).
- `project`: The project name that will be used for naming of the subdirectory for analysis output.

Optional fields in the json input:
- `schemas`*: The name of one (or more) schemas to use in allele calling instead of the default schema for the organism.
- `flags`*: Not yet supported.

\* Should be specified as a list.

An example of a signal:
```
{
    "C834F03B-3894-5360-8C00-EABC8F3064D8": {
        "sequencing_technology": [
            "ILLUMINA"
        ],
        "project": "LEGIISO",
        "organism": "LEGIISO",
        "experiment_list": [
            "allele_call",
            "qc"
        ],
        "schemas": [
            "IncHI1B_pNDM-MAR"
        ],
        "reads": [
            [
                "S3|path/to/LEGIISO/025171512401_S11_R1.fastq.gz",
                "S3|path/to/LEGIISO/025171512401_S11_R2.fastq.gz"
            ]
        ]
    }
}
```

Depending on the type of data, the input can be formatted as any of the below options:
```
        "reads": [
            [
                "S3|path/to/LEGIISO/025171512401_S11_R1.fastq.gz",
                "S3|path/to/LEGIISO/025171512401_S11_R2.fastq.gz"
            ]
        ]
```

```
        "accessions": [
            "SRR000001"
        ]
```

```
        "assembly": "az://path/to/LEGIISO/assemblies/025171512401.fasta"
```

```
        "sequences": "az://path/to/LEGIISO/sequences/025171512401.fasta"
```


