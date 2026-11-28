#!/usr/bin/env cwl-runner

cwlVersion: v1.2
class: Workflow

# Metadata
label: "DeepCis Prediction Workflow"
doc: |
  Complete workflow for DeepCis prediction runs.
  This workflow prepares input files and runs DeepCis predictions.
  Designed to be extensible with additional steps.

# Inputs
inputs:
  pangenome_index_path:
    type: File
    doc: "Pan-genome index CSV file containing genotype, annotation, and assembly information"

  pangenome_path:
    type: Directory
    doc: "Pan-genome root directory path"

  target_genes:
    type: File?
    doc: "Path to target genes CSV file"

  feature_type:
    type: string
    doc: "Type of feature to use for coordinates"

  upstream:
    type: int?
    default: 0
    doc: "Nucleotides to include upstream (5' direction)"
  downstream:
    type: int?
    default: 0
    doc: "Nucleotides to include downstream (3' direction)"

  inner_start:
    type: int?
    default: 0
    doc: "Nucleotides to include from start of feature"

  inner_end:
    type: int?
    default: 0
    doc: "Nucleotides to include from end of feature"

  pad:
    type: int?
    default: 0
    doc: "Number of Ns to pad between segments"

  assays_dir:
    type: Directory
    doc: "Path to the assays directory containing input files"

  models:
    type:
    - File
    - Directory
    doc: "Paths to trained DeepCis models"

  genotypes:
    type: string[]?
    doc: "Genotype(s) to run the analysis for (all by default)"

  skip_short_genes:
    type: boolean?
    default: false
    doc: "Skip genes where the gene is too short to fit the inner extraction regions (alternative: padding with N)"

# Steps
steps:
  # Get the genotypes from the pangenome index
  get_genotypes:
    run: ../../../../code/06_benchmarking/workflows/PanGenomeTools/cwl/get_pangenome_genotypes.cwl
    in:
      pangenome_index: pangenome_index_path
      genotypes: genotypes
    out: [genotypes]

  # Extract sequences
  extract_sequences:
    run: ../../../../code/06_benchmarking/workflows/PanGenomeTools/cwl/extract_genes_from_fasta.cwl
    in:
      pangenome_index: pangenome_index_path
      pangenome_folder: pangenome_path
      output: {default: "."}
      feature_type: feature_type
      target_genes: target_genes
      upstream: upstream
      downstream: downstream
      inner_start: inner_start
      inner_end: inner_end
      pad: pad
      assays_dir: assays_dir
      genotypes: get_genotypes/genotypes
      skip_short_genes: skip_short_genes
    out: [extracted_sequences]
    scatter: genotypes

  # DeepCis prediction
  predict:
    run: ../../../../code/06_benchmarking/workflows/cwl/phytoexpr/predict.cwl
    in:
      input_file: extract_sequences/extracted_sequences
      models: models # Expected size for DeepCis
    out: [predictions]
    scatter: input_file

  # Convert prediction to common format
  convert_prediction:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/phytoexpr/prediction.cwl
    in:
      input_prediction: predict/predictions
      assays_dir: assays_dir
      no_index_header: {default: true}
    out: [prediction_converted, prediction_index]
    scatter: input_prediction

  # Concatenate the index files
  concat_index:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/common/concat_indices.cwl
    in:
      index_files: convert_prediction/prediction_index
    out: [combined_index]

# Outputs
outputs:
  prediction_converted:
    type: {"type": "array", "items": {"type": "array", "items": "File"}}
    outputSource: convert_prediction/prediction_converted
    doc: "DeepCis prediction results (CSV files)"
  prediction_index:
    type: File
    outputSource: concat_index/combined_index
    doc: "DeepCis prediction results (CSV files)"

# Requirements
requirements:
  SubworkflowFeatureRequirement: {}
  ScatterFeatureRequirement: {}
  MultipleInputFeatureRequirement: {}
  StepInputExpressionRequirement: {}
  InlineJavascriptRequirement: {}
