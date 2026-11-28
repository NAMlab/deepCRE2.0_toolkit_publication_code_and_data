#!/usr/bin/env cwl-runner

cwlVersion: v1.2
class: Workflow

# Metadata
label: "PlantCaduceus Prediction Workflow"
doc: |
  Complete workflow for PlantCaduceus prediction runs.
  This workflow prepares input files and runs PlantCaduceus predictions.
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
    type: string?
    default: "CDS"
    doc: "Type of feature to use for coordinates"

  upstream:
    type: int?
    default: 1024
    doc: "Nucleotides to include upstream (5' direction)"
  downstream:
    type: int?
    default: 1024
    doc: "Nucleotides to include downstream (3' direction)"

  model_base:
    type: Directory
    doc: "Trained PlanCAD model used as basis for fine-tuned models"

  model_loraexpression:
    type: Directory
    doc: "Trained LoRA-fine-tuned PlanCAD model for expression prediction"

  assays_dir:
    type: Directory
    doc: "Path to the assays directory containing input files"

  genotypes:
    type: string[]?
    doc: "Genotype(s) to run the analysis for (all by default)"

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
      inner_start: {default: 0}
      inner_end: {default: 0}
      pad: {default: 0}
      assays_dir: assays_dir
      genotypes: get_genotypes/genotypes
    out: [extracted_sequences]
    scatter: genotypes

  # Convert FASTAs to expected TSV input format
  convert_sequences:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/plantcad/fasta_to_tsv.cwl
    in:
      input_file: extract_sequences/extracted_sequences
      sequence_length: {default: 2048}
    out: [output_tsv]
    scatter: input_file

  # Tokenize the input files
  tokenize:
    run: ../../../../code/06_benchmarking/workflows/cwl/plantcad/tokenize.cwl
    in:
      data_file: convert_sequences/output_tsv
      model: model_base
      sequence_length: {default: 2048}
    out: [tokenized]
    scatter: data_file

  # Predict Expression using a LoRA fine-tuned model
  predict_loraexpression:
    run: ../../../../code/06_benchmarking/workflows/cwl/plantcad/predict_loraexpression.cwl
    in:
      data_file: tokenize/tokenized
      model_lora: model_loraexpression
      model_base: model_base
      task_type: {default: "classification"}
    out: [prediction]
    scatter: data_file

  # Convert prediction to common format
  convert_prediction:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/plantcad/lora_prediction.cwl
    in:
      input_prediction: predict_loraexpression/prediction
      pangenome_index_path: pangenome_index_path
      pangenome_path: pangenome_path
      no_index_header: {default: true}
      input_tsv_datasets: convert_sequences/output_tsv
      binary_prediction: {default: true}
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
    doc: "PlantCaduceus prediction results (CSV files)"
  prediction_index:
    type: File
    outputSource: concat_index/combined_index
    doc: "Index of prediction results (CSV file)"

# Requirements
requirements:
  SubworkflowFeatureRequirement: {}
  ScatterFeatureRequirement: {}
