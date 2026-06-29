function run_ngs(num_pats)

% clear;clc;

% Load data
data_folder = "pat_" + num2str(num_pats)+ "/";
data_struct = load("./../data/" + data_folder + "data.mat");
data        = data_struct.data;
num_algs    = 3;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Algorithms:
% 1 -- osem_a, 2 -- osem_ads, 3 -- LC-QSPECT, 4 -- ground truth
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Search space
kmi_on  = 1e-5;
kma_on  = 0.02;

kmi_off = -1e-4; 
kma_off = 0.0015;

amin    = [0.75, 0.75, 0.75];
amax    = [1.25, 1.25, 1.25];
bmin    = [-0.1, -0.1, -0.1];
bmax    = [0.4, 0.4, 0.4];
max_beta= 20;

% used for data_no_linear_cons
min_truedist_par        = [1            1           2.3  	0];   % alpha, beta(bata,alpha), g,l
max_truedist_par        = [max_beta     max_beta    2.5   0.2]; % search space used for data_no_linear_cons


Kmin                    = [kmi_on   kmi_off   kmi_off    kmi_on     kmi_off     kmi_on];
Kmax                    = [kma_on   kma_off   kma_off    kma_on     kma_off     kma_on];

minvec                  = [amin bmin Kmin min_truedist_par];
maxvec                  = [amax bmax Kmax max_truedist_par];
searchspace_pars        = [minvec ; maxvec];

% Configuration
num_var                 = length(minvec);
num_fmincon             = 10;
num_sample              = size(data,1);
    
tot_fval_arr            = zeros(num_sample, num_fmincon);
tot_est_pars_arr        = zeros(num_sample, num_fmincon, num_var);

export_path = "./../out/" + data_folder;
if ~isfolder(export_path)
    mkdir(export_path);
end

% Perform ngs
parfor sample_ind = 1:num_sample
    input_data          = cell2mat(data(sample_ind,1));
    xp                  = input_data(:, 1:num_algs);
    
    warning off;
    [fval_arr, est_pars_arr]   = ngs_optimize(xp, searchspace_pars,sample_ind);
    warning on;

    tot_fval_arr(sample_ind, :) = fval_arr;
    tot_est_pars_arr(sample_ind, :, :) = est_pars_arr;
end

save(export_path + "result.mat",'tot_fval_arr','tot_est_pars_arr');
    
end
