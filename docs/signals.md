# Signal Examples
An input signal is formatted as below. There are also example signals available in the [data directory](../data).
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

## Input data types
NUBE supports input data as accessions, reads, assemblies or viral sequences. How to specify each type in the signal input is examplified below. For input files both local and cloud-based paths are supported.

### Reads
The following is supported:
- single end reads or paired reads.
- single or multiple files for each read direction.
```
        "reads": [
            [
                "S3|path/to/reads_1.fastq.gz",
                "S3|path/to/reads_2.fastq.gz"
            ]
        ]
```
### Accessions
ENA or SRA accessions are supported.
```
        "accessions": [
            "SRR000001"
        ]
```
### Assemblies
```
        "assembly": "/path/to/assembly.fasta"
```
### Viral sequences
```
        "sequences": "/path/to/sequences.fasta"
```
