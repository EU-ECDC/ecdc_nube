# NUBE
## Introduction
NUBE (NUBE is an Ultrafast Bioinformatic analyses calculation Engine) is the ECDC's calculation engine for genomic analyses. It relies on containerization and version control to ensure reproducibility, and on a workflow management system to guarantee portability, orchestration, parallelization, and robustness.
The system can leverage cloud infrastructure for scalability, although this is not a strict requirement. NUBE is also modular by design, allowing it to be adapted to different analytical needs.

The current implementation relies on Docker for containerization, git for version control, NextFlow as workflow management system and Microsoft Azure as cloud provider.

### A modular system 
NUBE was designed following a modular approach. Currently there is a main module (main.nf), which is designed to handle genome assemblies and cgMLST allele calling operations. Other specialised modules were created for other type of analyses including QC, AMR or advanced typing analyses. Such modules can be found in the [modules folder](modules). The idea is that the user should be able to strip part of the workflow to use it for individual tasks or as a base for ad-hoc analysis in addition to running the full pipeline depending on needs.

## Installation

### Requirements

- Install [nextflow](https://docs.seqera.io/nextflow/install)
- Install [Docker](https://docs.docker.com/engine/install/)
  - Optionally, you can use any of the supported [container platforms](https://docs.seqera.io/nextflow/container), package managers  like [conda](https://docs.seqera.io/nextflow/conda), [spack](https://docs.seqera.io/nextflow/spack) or the container provisioning service [wave](https://docs.seqera.io/nextflow/wave) that are supported in nextflow. However, we have only supplied preinstalled bioinformatic softwares required in NUBE in the form of docker images.

### Bioinformatic software dependencies

In order to run the pipeline (or parts of it) you need to install the tools used in the analysis. At ECDC we have opted for using individual Docker containers for each process in the pipeline. You can either use the prebuilt docker images from [here](XXX) or rebuild them using the Dockerfiles in [this repository](XXX).

### Download schemas and reference files
Please refer to the [reference files documentation](docs/references.md) for instructions on how to download schemas and reference files needed to run NUBE for your analysis.

### Create your own config file

NUBE is written in nextflow, which offers high flexibility in terms of the surrounding system. Configuring how and where to run the analysis and which run parameters and other settings to use is done in the nextflow config files. As NUBE is run, it will search for nextflow config files in multiple locations as described in the [prioritisation of nextflow configuration files](https://docs.seqera.io/nextflow/config#configuration-files). NUBE also uses configurations in additional config files stored in the [conf directory](conf). As you perform the setup please adapt the config file as below. Anything you will not be using can be left as **null**.
- Copy the **nextflow.config** file in this repository.
- Define process executor to use and any associated executor specific settings.
  - Each process can be executed locally on your system, in the cloud or using HPC schedulers depending on the choice of [nextflow executor](https://docs.seqera.io/nextflow/executor).
- If you would like to use your own dockerhub repository, set **containerRepository** accordingly. 
- If you use cloud storage solutions for input or output files, please add environment variables for access as described in the [configuration for the cloud solution](https://docs.seqera.io/nextflow/reference/config). 
- Define location for storing output by updating the **output** parameter.
- Set paths for the input schemas and reference files and databases that you plan on using during analysis. More information is available in the [reference files documentation](docs/references.md).

The above points should cover most use cases, but please refer to the [netflow config documentation](https://docs.seqera.io/nextflow/reference/config) for the full list of available configurations.

## Running the analysis

Please refer to the [usage instructions](docs/usage.md) for information on how to run the NUBE pipeline.