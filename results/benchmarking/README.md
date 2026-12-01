# Prediction runs and analysis

## Installation

Use conda to install the environment:

```bash
conda env create -f environment.yml
```

Also install the ModelPipelineIO and PanGenomeTools packages in that environment

```bash
# Activate the environment
conda activate analysis-deepcreComparison

# Install PanGenomeTools
cd ../../code/06_benchmarking/workflows/PanGenomeTools
pip install -e .

# Install ModelPipelineIO
cd ../ModelPipelineIO
pip install -e .
```

Use Jupyter in this environment to run the file `analysis.ipynb`

## Executing Predictions

Please follow the installation and execution instructions in `code/06_benchmarking/README.md`. Please note that you have to run the command `source setup-run-aliases.sh` with your working directory being `code/06_benchmarking`.
