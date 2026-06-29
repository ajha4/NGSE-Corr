
function run_ngs_diff_corr(lambda)        

num_noise_realizations      = 200;

disp('----------Experiment details----------');
export_path = './../out/';

if ~exist(export_path, 'dir')
    mkdir(export_path);
end 

export_file = [export_path,'result_numerical_correlated_noise_lambda_',...
               num2str(lambda),'.mat'];
disp(['Output path: ', export_file]);
	 
num_obs                 = 200;
num_algs                = 3;
num_fmincon             = 10;

Ktrue                   = [0.0400 0.0040*lambda 0.0090*lambda; ...
                           0.0040*lambda 0.0900 0.02025*lambda; ...
                           0.0090*lambda 0.02025*lambda 0.2025];
kmi_on                  = 1e-4;
kma_on                  = 0.2500;  
kmi_off                 = -0.02;
kma_off                 = 0.12;
max_beta                = 20;                          

atrue                   = [1.1 0.9 1.05];
btrue                   = [0.1 0.2 0.3];
gbd_alpha               = 1.5;
gbd_beta                = 5;
gbd_l                   = 0.17;
gbd_g                   = 4.67;
amin                    = 0.75*ones(1,num_algs);
amax                    = 1.25*ones(1,num_algs);
bmin                    = 0*ones(1,num_algs);
bmax                    = 0.4*ones(1,num_algs);
max_beta                = 20;
min_truedist_par        = [1            1           4.5   	0];   % alpha, beta(bata,alpha), g,l
max_truedist_par        = [max_beta     max_beta    5   	0.5];
Kmin                    = [kmi_on   kmi_off   kmi_off    kmi_on     kmi_off     kmi_on];
Kmax                    = [kma_on   kma_off   kma_off    kma_on     kma_off     kma_on];

num_var                 = length(amin) + length(bmin) + length(Kmin) + length(min_truedist_par);

tot_fval_arr            = zeros(num_noise_realizations, num_fmincon);
tot_est_pars_arr        = zeros(num_noise_realizations, num_fmincon, num_var);

if isfile(export_file)
    disp('Warning: Experiment already generated!');
    return;
end

% Perform NGS
x       = betarnd(gbd_alpha*ones(num_obs,1), gbd_beta*ones(num_obs,1)) *(gbd_g - gbd_l) + gbd_l;
mu      = repmat(x,[1 num_algs]).*repmat(atrue,[num_obs 1]) + repmat(btrue,[num_obs,1]);

parfor noise_ind = 1:num_noise_realizations
                
    xp                          = mvnrnd(mu, Ktrue);

    minvec                      = [amin bmin Kmin min_truedist_par];
    maxvec                      = [amax bmax Kmax max_truedist_par];
    searchspace_pars            = [minvec ; maxvec];

    warning off;
    [fval_arr, est_pars_arr]    = ngs_evaluate_lin_corr(xp, searchspace_pars,noise_ind);
    warning on;
    
    tot_fval_arr(noise_ind, :) = fval_arr;
    tot_est_pars_arr(noise_ind, :, :) = est_pars_arr;

end

save(export_file,'tot_fval_arr','tot_est_pars_arr');

    
end