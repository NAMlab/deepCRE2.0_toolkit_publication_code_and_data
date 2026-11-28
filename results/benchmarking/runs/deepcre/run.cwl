#!/usr/bin/env cwl-runner

cwlVersion: v1.2
class: Workflow

# Metadata
label: "DeepCRE Prediction Workflow"
doc: |
  Complete workflow for DeepCRE prediction runs.
  This workflow prepares input files and runs DeepCRE predictions.
  Designed to be extensible with additional steps.

# Inputs
inputs:
  pangenome_index_path:
    type: File
    doc: "Pan-genome index CSV file containing genotype, annotation, and assembly information"

  pangenome_path:
    type: Directory
    doc: "Pan-genome root directory path"

  json_path:
    type: string
    default: "input.json"
    doc: "Output JSON configuration file path"

  output_dir:
    type: string
    default: "."
    doc: "Directory for prediction outputs"

  prediction_models:
    type: File[]
    doc: "Path to prediction models list file (CSV)"

  assays_dir:
    type: Directory
    doc: "Path to the assays directory containing input files"

  genotypes:
    type: string[]?
    doc: "Genotype(s) to run the analysis for (all by default)"

  binary_prediction:
    type: boolean
    doc: "Is the model prediction binary or quantitative?"

# Steps
steps:
  # Step 0: Get the genotypes from the pangenome index
  get_genotypes:
    run: ../../../../code/06_benchmarking/workflows/PanGenomeTools/cwl/get_pangenome_genotypes.cwl
    in:
      pangenome_index: pangenome_index_path
      genotypes: genotypes
    out: [genotypes]

  # Step 0: Create input file
  create_input:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/deepcre/input_preparation.cwl
    in:
      pangenome_index_path: pangenome_index_path
      pangenome_placeholder: {default: "__PANGENOME_PATH__"}
      json_path: json_path
      output_dir: output_dir
      prediction_models_placeholder: {default: "__PREDICTION_MODELS__"}
      genotypes: get_genotypes/genotypes
    out: [json_config]
    scatter: genotypes

  # Step 1: Perform DeepCRE predictions
  perform_prediction:
    run: ../../../../code/06_benchmarking/workflows/cwl/deepcre/predict_crosspredict.cwl
    in:
      pangenome_index_path: pangenome_index_path
      pangenome_path: pangenome_path
      pangenome_path_placeholder: {default: "__PANGENOME_PATH__"}
      json_config: create_input/json_config
      json_path: json_path
      output_dir: output_dir
      prediction_models: prediction_models
      prediction_models_placeholder: {default: "__PREDICTION_MODELS__"}
      assays_dir: assays_dir
    out: [prediction_results]
    scatter: json_config

  # Step 2: Convert prediction to common format
  convert_prediction:
    run: ../../../../code/06_benchmarking/workflows/ModelPipelineIO/cwl/deepcre/prediction.cwl
    in:
      input_prediction: perform_prediction/prediction_results
      pangenome_index_path: pangenome_index_path
      pangenome_path: pangenome_path
      assays_dir: assays_dir
      no_index_header: {default: true}
      binary_prediction: binary_prediction
    out: [prediction_converted, prediction_index]
    scatter: input_prediction

  # Step 3: Concatenate the index files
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
    doc: "DeepCRE prediction results (CSV files)"
  prediction_index:
    type: File
    outputSource: concat_index/combined_index
    doc: "DeepCis prediction results (CSV files)"

# Requirements
requirements:
  SubworkflowFeatureRequirement: {}
  ScatterFeatureRequirement: {}
