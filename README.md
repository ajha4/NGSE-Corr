No-gold-standard Evaluation (NGSE)

# Overview
Code for NGSE-Corr developed to evaluate quantitative imaging methods without a gold standard. 


# Repo Contents

## numerical experiments
Run run_ngs_diff_bounds_shape.m to conduct the numerical experiment of NGSE-Corr for different shapes and bounds of true value distribution to get raw output
Run run_ngs_diff_corr.m to conduct the numerical experiment of NGSE-Corr for different levels of correlated noise to get raw output
Run analyze_exp_vary_shape_bd.m to analyze the raw output of the numerical experiment for different shapes and bounds of true value distribution
Run analyze_exp_vary_corr_noise.m to analyze the raw output of the numerical experiment for different levels of correlated noise 

## ISIT experiments
Run run_ngs.m to conduct the NGSE experment to get the raw output
Run analyze_ISIT_exp.m to analyze the raw output of ISIT experiment
Data folder contains the ISIT raw data
