# Input Reference Files and Reference Databases

## Parameters to set in the config file

The following parameters in the config file define the location of the input reference files, databases or schemas.

| parameter           | Used for                   | Contents                               |
|---------------------|----------------------------|----------------------------------------|
| allelecallSchemas   | Allele calling             | Path to allele calling schemas         | 
| mlstSchemas         | MLST                       | Path to mlst schemas                   |
| speciesReferences   | Species verification       | Path to species reference files        |
| phylogenyAlignments | Viral phylogeny            | Path to existing viral phylogenies     |
| pulsenetQCKB        | Pulsenet2.0 Allele calling | Path to QC KB file used by Pulsenet2.0 |

## Contents in allelecallSchemas path

The allelecallSchemas is the general path used for all schemas and all different allele callers. Any schema to be used should be placed as a subdirectory within this location. Exactly which paths are used for which schema in NUBE is detailed in [the settings file](../settings.json).

## Contents in mlstSchemas path
Path to the mlst schema.

## Required folder structure for speciesReferences

NUBE expects the following directory structure:

```text
<speciesReferences>/
└── SALMISO/
    ├── ref_001.fna
    ├── ref_002.fna
    └── ref_003.fna
```

Where:
- `speciesReferences` is the main directory containing species reference files.
- `SALMISO` is a subdirectory namned as the [organism code](analysis_overview.md) containing reference sequences for the corresponding species.
- `XXX.fna` represents reference genome files in FASTA format. Only .fna suffix is currently supported for these files.