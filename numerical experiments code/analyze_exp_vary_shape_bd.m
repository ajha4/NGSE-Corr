clear;close all;clc;

num_algs                    = 3;
num_noise_realizations      = 200;

max_beta                    = 20;
kmi_off                     = -0.02;
kma_off                     = 0.12;
gbd_alpha_vec               = [1.5 3 5];
gbd_beta_vec                = [5 3 1.5];

gbd_l_vec                   = [0 0.17 0.33 0.5];
gbd_g_vec                   = [4.5 4.67 4.83 5];
    
for beta_ind = 1:length(gbd_alpha_vec)  

    nsr_est 					= [];
    sig_est 					= [];
    off_diag_est 				= [];
    u_est 						= [];
    v_est 						= [];
    alpha_est 					= [];
    beta_est 					= [];
    g_est 						= [];
    l_est 						= [];
    trial_ct                    = 0;
    
    for gbd_l_ind = 1:length(gbd_l_vec) 
                            
        dict = load(['./../out/result_numerical_exp', ...
                                '_gbd_alpha_',num2str(gbd_alpha_vec(beta_ind)), ...
                                '-gbd_beta_',num2str(gbd_beta_vec(beta_ind)),...
                                '-gbd_l_',num2str(gbd_l_vec(gbd_l_ind)),...
                                '-gbd_g_',num2str(gbd_g_vec(gbd_l_ind)),...
                                '.mat']);
                            
        tot_fval_arr = dict.tot_fval_arr;
        tot_est_pars_arr = dict.tot_est_pars_arr;

        for noise_ind = 1:num_noise_realizations

            tmp_fval        = squeeze(tot_fval_arr(noise_ind,:));
            tmp_est_pars    = squeeze(tot_est_pars_arr(noise_ind,:,:));

            uhatv           = tmp_est_pars(:,1:num_algs);
            vhatv 			= tmp_est_pars(:,num_algs+1:2*num_algs);
            covhatv         = tmp_est_pars(:,num_algs*2+1 : num_algs*2 + num_algs*(num_algs+1)/2);
            sighatv         = sqrt(covhatv(:,[1 4 6]));
            offdiagv 		= covhatv(:,[2 3 5]);
            alphav 			= tmp_est_pars(:,13);
            betav 			= tmp_est_pars(:,14);
            gv 				= tmp_est_pars(:,15);
            lv 				= tmp_est_pars(:,16);

            tmp_nsr_est     = sighatv ./ uhatv;

            deleted_inds                    = find(tmp_fval==0);
            tmp_fval(deleted_inds)          = [];
            tmp_nsr_est(deleted_inds,:)     = [];
            covhatv(deleted_inds,:)         = [];
            sighatv(deleted_inds,:)         = [];
            uhatv(deleted_inds,:)           = [];
            vhatv(deleted_inds,:) 			= [];
            offdiagv(deleted_inds,:) 		= [];
            alphav(deleted_inds,:) 			= [];
            betav(deleted_inds,:) 			= [];
            gv(deleted_inds,:) 				= [];
            lv(deleted_inds,:) 				= [];

            if ~isempty(tmp_nsr_est)
                trial_ct 						= trial_ct + 1;

                [~,inds]                        = max(tmp_fval);
                nsr_est(:,trial_ct)             = tmp_nsr_est(inds,:); 
                
                cov_est(:,trial_ct)             = covhatv(inds,:);
                
                sig_est(:,trial_ct)             = sighatv(inds,:);
                off_diag_est(:,trial_ct) 		= offdiagv(inds,:);
                u_est(:,trial_ct)               = uhatv(inds,:);
                v_est(:,trial_ct) 				= vhatv(inds,:);
                alpha_est(:,trial_ct)           = alphav(inds,:);
                beta_est(:,trial_ct) 			= betav(inds,:);
                g_est(:,trial_ct) 				= gv(inds,:);
                l_est(:,trial_ct) 				= lv(inds,:);

            end

        end

    end

    disp('=========================== Slope ===========================');
    a_true = [1.1 0.9 1.05];
    disp(['True:        ', num2str(a_true,'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(u_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(u_est,0,2)','%.3f       ')]);
    
    disp('=========================== Bias ===========================');
    b_true = [0.10 0.20 0.30];
    disp(['True:        ', num2str(b_true,'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(v_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(v_est,0,2)','%.3f       ')]);
    
    disp('====================== Noise std. dev. ======================');
    sig_true = [0.2 0.3 0.45];
    disp(['True:        ', num2str(sig_true,'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(sig_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(sig_est,0,2)','%.3f       ')]);
    
    disp('=================== Noise-to-slope ratio ====================');
    nsr_true = sig_true ./ a_true;
    disp(['True:        ', num2str(nsr_true,'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(nsr_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(nsr_est,0,2)','%.3f       ')]);
    
    disp('================== Off-diagonal elements ====================');
    off_diag_true = [0.0150 0.0200 0.0300];
    disp(['True:        ', num2str(off_diag_true,'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(off_diag_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(off_diag_est,0,2)','%.3f       ')]);
    
    disp('================== alpha ====================');
    disp(['True:        ', num2str(gbd_alpha_vec(beta_ind),'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(alpha_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(alpha_est,0,2)','%.3f       ')]);
    
    disp('================== beta ====================');
    disp(['True:        ', num2str(gbd_beta_vec(beta_ind),'%.3f       ')]);
    disp(['Est. mean:   ', num2str(mean(beta_est,2)','%.3f       ')]);
    disp(['Est. std:    ', num2str(std(beta_est,0,2)','%.3f       ')]);
    
    correct_ct = 0;
    for i = 1:trial_ct
	    if nsr_est(1,i) < nsr_est(2,i) && nsr_est(2,i) < nsr_est(3,i)
		    correct_ct = correct_ct + 1;		
	    end
    end
    disp(['Accurately identified all rankings:              ', num2str(correct_ct), ' / ', num2str(trial_ct), ' (', num2str(correct_ct/trial_ct*100), '%)']);
    
    
    correct_ct = 0;
    for i = 1:trial_ct
	    if nsr_est(1,i) < nsr_est(2,i) && nsr_est(1,i) < nsr_est(3,i) 
		    correct_ct = correct_ct + 1;		
	    end
    end
    disp(['Correctly identified the most precise method:    ', num2str(correct_ct), ' / ', num2str(trial_ct), ' (', num2str(correct_ct/trial_ct*100), '%)']);
    fprintf('\n\n\n')
end
            