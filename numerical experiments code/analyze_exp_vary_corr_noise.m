clear;clc;close all

num_algs                    = 3;
num_noise_realizations      = 200;

gbd_alpha_vec               = 1.5;
gbd_beta_vec                = 5;

a_true                      = [1.10, 0.90, 1.05];
b_true                      = [0.10, 0.20, 0.30];
sig_true                    = [0.04, 0.09, 0.2025].^0.5;
nsr_true                    = sig_true ./ a_true;
off_diag_base               = [0.0040, 0.0090, 0.02025];

g_true                      = 4.67;
l_true                      = 0.17;

scaling_factors             = 1:0.5:5;

% Evaluate accuracy for different levels of correlated noise

u_est 						= [];
v_est 						= [];
sig_est 					= [];
off_diag_est 				= [];
nsr_est 					= [];
alpha_est 					= [];
beta_est 					= [];
g_est 						= [];
l_est 						= [];

delta_nsr_1minus2_vec       = [];
delta_nsr_1minus3_vec       = [];
delta_nsr_2minus3_vec       = [];

correlated_noise_ind        = 0;

all_accurate_ct             = 0;
all_precise_ct              = 0;
all_trial_ct                = 0;

for scaling_fac = scaling_factors
    
    correlated_noise_ind    = correlated_noise_ind + 1;
    
    off_diag_true(correlated_noise_ind,:)   = off_diag_base.*scaling_fac;
    
    trial_ct                = 0;
    accurate_ct             = 0;
    precise_ct              = 0;
    
    for beta_ind = 1
        
        dict                                = load(['./../out/result_numerical_correlated_noise_lambda_',...
                                                    num2str(scaling_fac),'.mat']);
        tot_fval_arr                        = dict.tot_fval_arr;
        tot_est_pars_arr                    = dict.tot_est_pars_arr;
        
        for noise_ind = 1:num_noise_realizations
            
            tmp_fval                        = squeeze(tot_fval_arr(noise_ind,:));
            tmp_est_pars                    = squeeze(tot_est_pars_arr(noise_ind,:,:));
            
            uhatv                           = tmp_est_pars(:,1:num_algs);
            vhatv                           = tmp_est_pars(:,num_algs+1:2*num_algs);
            covhatv                         = tmp_est_pars(:,num_algs*2+1 : num_algs*2 + num_algs*(num_algs+1)/2);
            sighatv                         = sqrt(covhatv(:,[1 4 6]));
            offdiagv                        = covhatv(:,[2 3 5]);
            alphav                          = tmp_est_pars(:,13);
            betav                           = tmp_est_pars(:,14);
            gv                              = tmp_est_pars(:,15);
            lv                              = tmp_est_pars(:,16);
            tmp_nsr_est                     = sighatv ./ uhatv;
            
            deleted_inds                    = find(tmp_fval==0);
            tmp_fval(deleted_inds)          = [];
            uhatv(deleted_inds,:)           = [];
            vhatv(deleted_inds,:) 			= [];
            sighatv(deleted_inds,:)         = [];
            offdiagv(deleted_inds,:) 		= [];
            alphav(deleted_inds,:) 			= [];
            betav(deleted_inds,:) 			= [];
            gv(deleted_inds,:) 				= [];
            lv(deleted_inds,:) 				= [];
            tmp_nsr_est(deleted_inds,:)     = [];
            
            if ~isempty(tmp_nsr_est)
                
                trial_ct                        = trial_ct + 1;

                [~,inds]                        = min(tmp_fval);
                nsr_est(:,trial_ct)             = tmp_nsr_est(inds,:);    
                sig_est(:,trial_ct)             = sighatv(inds,:);
                off_diag_est(:,trial_ct) 		= offdiagv(inds,:);
                u_est(:,trial_ct)               = uhatv(inds,:);
                v_est(:,trial_ct) 				= vhatv(inds,:);
                alpha_est(:,trial_ct)           = alphav(inds,:);
                beta_est(:,trial_ct) 			= betav(inds,:);
                g_est(:,trial_ct) 				= gv(inds,:);
                l_est(:,trial_ct) 				= lv(inds,:);
                
                if tmp_nsr_est(inds,1) < tmp_nsr_est(inds,2) && tmp_nsr_est(inds,2) < tmp_nsr_est(inds,3)
                    accurate_ct = accurate_ct + 1;
                end
                
                if tmp_nsr_est(inds,1) < tmp_nsr_est(inds,2) && tmp_nsr_est(inds,1) < tmp_nsr_est(inds,3) 
                    precise_ct = precise_ct + 1;
                end
                
            end
            
        end
        
        delta_nsr_1minus2   = nsr_est(1,:) - nsr_est(2,:);
        delta_nsr_1minus2_vec = [delta_nsr_1minus2_vec; delta_nsr_1minus2'];
        num1minus2(correlated_noise_ind) = length(delta_nsr_1minus2);
        
        mean_delta_nsr_1minus2(correlated_noise_ind,:)  = mean(delta_nsr_1minus2,2)';
        std_delta_nsr_1minus2(correlated_noise_ind,:)   = std(delta_nsr_1minus2,[],2)';
        
        delta_nsr_1minus3   = nsr_est(1,:) - nsr_est(3,:);
        delta_nsr_1minus3_vec = [delta_nsr_1minus3_vec; delta_nsr_1minus3'];
        num1minus3(correlated_noise_ind) = length(delta_nsr_1minus3);
        
        mean_delta_nsr_1minus3(correlated_noise_ind,:)  = mean(delta_nsr_1minus3,2)';
        std_delta_nsr_1minus3(correlated_noise_ind,:)   = std(delta_nsr_1minus3,[],2)';
        
        delta_nsr_2minus3   = nsr_est(2,:) - nsr_est(3,:);
        delta_nsr_2minus3_vec = [delta_nsr_2minus3_vec; delta_nsr_2minus3'];
        num2minus3(correlated_noise_ind) = length(delta_nsr_2minus3);
        
        mean_delta_nsr_2minus3(correlated_noise_ind,:)  = mean(delta_nsr_2minus3,2)';
        std_delta_nsr_2minus3(correlated_noise_ind,:)   = std(delta_nsr_2minus3,[],2)';
        
        mean_u_est(correlated_noise_ind,:)          = mean(u_est,2)';
        std_u_est(correlated_noise_ind,:)           = std(u_est,[],2)';
        
        mean_v_est(correlated_noise_ind,:)          = mean(v_est,2)';
        std_v_est(correlated_noise_ind,:)           = std(v_est,[],2)';
        
        mean_sig_est(correlated_noise_ind,:)        = mean(sig_est,2)';
        std_sig_est(correlated_noise_ind,:)         = std(sig_est,[],2)';
        
        mean_offdiag_est(correlated_noise_ind,:)    = mean(off_diag_est,2)';
        std_offdiag_est(correlated_noise_ind,:)     = std(off_diag_est,[],2)';
        
        mean_nsr_est(correlated_noise_ind,:)        = mean(nsr_est,2)';
        std_nsr_est(correlated_noise_ind,:)         = std(nsr_est,[],2)';
        
        mean_g_est(correlated_noise_ind,:)          = mean(g_est,2)';
        std_g_est(correlated_noise_ind,:)           = std(g_est,[],2)';
        
        mean_l_est(correlated_noise_ind,:)          = mean(l_est,2)';
        std_l_est(correlated_noise_ind,:)           = std(l_est,[],2)';
        
        mean_alpha_est(correlated_noise_ind,:)      = mean(alpha_est,2)';
        std_alpha_est(correlated_noise_ind,:)       = std(alpha_est,[],2)';

        mean_beta_est(correlated_noise_ind,:)       = mean(beta_est,2)';
        std_beta_est(correlated_noise_ind,:)        = std(beta_est,[],2)';
        
    end
    
    all_accurate_ct = all_accurate_ct + accurate_ct;
    all_precise_ct  = all_precise_ct + precise_ct;
    all_trial_ct    = all_trial_ct + trial_ct;
    
    disp(['lvl ', num2str(correlated_noise_ind), ': accurately ranked ', num2str(accurate_ct), ' / ', num2str(trial_ct), ' ( ', num2str(accurate_ct/trial_ct*100,3), '%), precisely ranked ', num2str(precise_ct), ' / ', num2str(trial_ct), '( ', num2str(precise_ct/trial_ct*100,3), '%)']);
   
end

correct_rank = all_accurate_ct/all_trial_ct;
correct_identify = all_precise_ct/all_trial_ct;

nsr_true
mean_nsr_est
std_nsr_est



