# DeepCRE prediction

## Input

Required inputs for running the pipeline

- Genome sequences (FASTA)
- Genome annotations (GFF, GTF)
- Pangenome index file (CSV)
- DeepCRE models (H5)

## Output

Outputs DeepCRE predictions in common format for each provided model.
The predictions are output into `dataset/` folder.
Files are named as `<Genotype_name><Numerical_model_index>`.

## Run

To run this prediction, run

```bash
cwltool --outdir dataset --log-dir logs run.cwl run.yml
```
