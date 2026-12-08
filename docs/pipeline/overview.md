```mermaid
flowchart TD

    A[Raw Nanopore reads] --> B[Quality control]
    B --> C[Host depletion]
    C --> D[RCA concatemer detection]

    D --> E[Unit consensus]
    E --> F[Unit-based assembly]

    C --> G[Flye assembly]
    G --> H[Multimer collapse]

    F --> I[Genome polishing]
    H --> I

    I --> J[Taxonomic classification]
    J --> K[Species assignment]
    K --> L[Satellite characterization]
    L --> M[Abundance estimation]

    M --> N[GenBank preparation]
    M --> O[Cohort diversity analysis]
```
