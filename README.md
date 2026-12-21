# pyMUZ
Python Tools for MUZ — general-purpose analysis utilities plus regulatory and
biomedical database clients, with a unified `pyMUZ` command line interface.

## Package Organization

### gen — input/output, data wrangling, plots, statistics
```python
import pyMUZ.gen.io as io
import pyMUZ.gen.tidy as t
import pyMUZ.gen.plot as p
import pyMUZ.gen.stat as st
import pyMUZ.gen.image as im
import pyMUZ.gen.web as web
import pyMUZ.gen.com as com
import pyMUZ.gen.html as html
```

### data — biomedical and economic databases
```python
import pyMUZ.data.cosmic as co          # COSMIC
import pyMUZ.data.cvar as cv            # ClinVar
import pyMUZ.data.cBioPortal as cbp     # cBioPortal
import pyMUZ.data.uniprot as up         # UniProt
import pyMUZ.data.pdb as pdb            # PDB
import pyMUZ.data.dssp as dssp          # secondary structure
import pyMUZ.data.ncbi as ncbi          # NCBI config
import pyMUZ.data.bls as bls            # Bureau of Labor Statistics
```

### Regulatory and drug data
```python
import pyMUZ.openfda as openfda                 # FDA drug/device/food endpoints
import pyMUZ.clinical_trials as trials          # ClinicalTrials.gov
import pyMUZ.uspto_odp as uspto                 # USPTO Open Data Portal
import pyMUZ.pubchem as pubchem                 # PubChem PUG REST
import pyMUZ.seer as seer                       # SEER cancer statistics
import pyMUZ.naaccr as naaccr                   # NAACCR
import pyMUZ.ncbi as ncbi_api                   # NCBI E-utilities
import pyMUZ.aggregator as aggregator           # cross-source company intel
```

> Molecular biology and tissue culture workflows live in
> [edms](https://github.com/marczepeda/edms), not here.

## Command Line Interface
```shell
pyMUZ --help
pyMUZ autocomplete            # enable shell completion
pyMUZ config set <id> <value> # stored in ~/.config/pyMUZ
```

| Command | Purpose |
| --- | --- |
| `plot`, `stat`, `io`, `com`, `html` | general analysis utilities |
| `cosmic`, `cvar`, `cBioPortal`, `uniprot`, `pdb`, `dssp` | database clients |
| `pubchem`, `uspto`, `openfda`, `trials`, `naaccr`, `seer`, `ncbi` | regulatory & drug data |
| `intel` | aggregate a company's FDA approvals and patents into one HTML report |

Example:
```shell
pyMUZ intel PFIZER --open
```

## Configuration
API keys are stored in `~/.config/pyMUZ/.config.json`:
```shell
pyMUZ config set USPTO_API_KEY <key>
pyMUZ config set SEER_API_KEY <key>
pyMUZ config set NCBI_API_KEY <key>
pyMUZ config set NCBI_EMAIL <email>
```

## Install
1. Download Anaconda:
    - Mac: https://docs.anaconda.com/anaconda/install/mac-os/
    - Windows: https://docs.anaconda.com/anaconda/install/windows/
    - Linux: https://docs.anaconda.com/anaconda/install/linux/
2. Download Git: https://github.com/git-guides/install-git
3. Clone pyMUZ from github:
    ```shell
    cd ~
    mkdir git
    cd git
    git clone https://github.com/marczepeda/pyMUZ.git
    cd pyMUZ 
    ```
4. Make the environment and install pyMUZ:
    ```shell
    conda create -n pyMUZ python=3.11 # When conda asks you to proceed, type "y"
    conda activate pyMUZ
    pip install -e . # Include the "."; dependencies come from pyproject.toml
    conda deactivate
    ```
### Update
1. Enter the environment and delete pyMUZ:
    ```shell
    cd ~
    cd git
    conda activate pyMUZ
    pip uninstall pyMUZ # Enter 'Y' when prompted
    rm -rf pyMUZ
    ```
2. Clone pyMUZ from github and install pyMUZ:
    ```shell
    git clone https://github.com/marczepeda/pyMUZ.git
    cd pyMUZ
    pip install -e . # Include the "."
    conda deactivate
    ```