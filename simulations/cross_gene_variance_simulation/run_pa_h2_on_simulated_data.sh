#!/bin/bash
#SBATCH -t 0-60:00                         # Runtime in D-HH:MM format
#SBATCH -p bch-compute                        # Partition to run in
#SBATCH --mem=5GB 



simulation_number="${1}"
simulation_type="${2}"
simulated_data_dir="${3}"
plink2_genotype_stem="${4}"
simulation_results_dir="${5}"
pa_h2_code_dir="${6}"

source ~/.bashrc
conda activate PA-h2

# Simulation sample sizes
sample_size_arr=("100" "300")

date
for sample_size in "${sample_size_arr[@]}"; do
    echo $sample_size"_"${simulation_number}


	simulation_name_string="simulation_"${simulation_number}"_sim_type_"${simulation_type}"_default_""N_"${sample_size}
	output_stem=${simulation_results_dir}${simulation_name_string}


	expression_bed_file=${simulated_data_dir}${simulation_name_string}".expression.bed"
	E_var_file=${simulated_data_dir}${simulation_name_string}".interaction_covariates.txt"

	if false; then
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--output-stem $output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--output-stem $output_stem"_perm" \
		--permute True
	fi


	if false; then
	# Run PA-H2 with residualized genotype
	geno_resid_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--output-stem $geno_resid_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--output-stem $geno_resid_output_stem"_perm" \
		--permute True
	fi


	# Run PA-H2 without residualized genotype and cross-validation
	if false; then
	cross_val_output_stem=${simulation_results_dir}${simulation_name_string}"_cross_val"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--cross-fit-folds "4" \
		--output-stem $cross_val_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--cross-fit-folds "4" \
		--output-stem $cross_val_output_stem"_perm" \
		--permute True

	# Run PA-H2 with residualized genotype and cross-validation
	geno_resid_cross_val_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--output-stem $geno_resid_cross_val_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--output-stem $geno_resid_cross_val_output_stem"_perm" \
		--permute True
	fi


	if false; then
	# Run PA-H2 with residualized genotype, cross-validation, and per-gene GRM normalization (K = G*G^T/M)
	geno_resid_cross_val_grm_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val_grm"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--output-stem $geno_resid_cross_val_grm_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--output-stem $geno_resid_cross_val_grm_output_stem"_perm" \
		--permute True

	# Run PA-H2 with residualized genotype, cross-validation, per-gene GRM normalization, and equal weight per gene
	geno_resid_cross_val_grm_eqw_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val_grm_eqw"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm_equal_weight \
		--output-stem $geno_resid_cross_val_grm_eqw_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm_equal_weight \
		--output-stem $geno_resid_cross_val_grm_eqw_output_stem"_perm" \
		--permute True
	fi

	# Run PA-H2 with residualized genotype, cross-validation, per-gene GRM normalization, expression not standardized or centered
	geno_resid_cross_val_grm_raw_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val_grm_raw"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--expression-transform none \
		--output-stem $geno_resid_cross_val_grm_raw_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--expression-transform none \
		--output-stem $geno_resid_cross_val_grm_raw_output_stem"_perm" \
		--permute True

	# Run PA-H2 with residualized genotype, cross-validation, per-gene GRM normalization + equal gene weights, expression not standardized or centered
	geno_resid_cross_val_grm_eqw_raw_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val_grm_eqw_raw"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm_equal_weight \
		--expression-transform none \
		--output-stem $geno_resid_cross_val_grm_eqw_raw_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm_equal_weight \
		--expression-transform none \
		--output-stem $geno_resid_cross_val_grm_eqw_raw_output_stem"_perm" \
		--permute True

	# Run PA-H2 with residualized genotype, cross-validation, per-gene GRM normalization, expression centered but not scaled
	geno_resid_cross_val_grm_center_output_stem=${simulation_results_dir}${simulation_name_string}"_geno_resid_cross_val_grm_center"
	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--expression-transform center \
		--output-stem $geno_resid_cross_val_grm_center_output_stem

	python ${pa_h2_code_dir}PA_h2.py \
		--expression-bed $expression_bed_file \
		--plink2-per-chrom-stem $plink2_genotype_stem \
		--binary-E-interaction-covariate-file $E_var_file \
		--residualize-genotype \
		--cross-fit-folds "4" \
		--gene-normalization grm \
		--expression-transform center \
		--output-stem $geno_resid_cross_val_grm_center_output_stem"_perm" \
		--permute True



done
date