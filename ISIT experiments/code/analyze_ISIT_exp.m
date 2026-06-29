clear;clc;close all;

num_algs        = 3;
num_sample      = 100;
num_pats        = 200;

path            = "./../out/pat_" + num2str(num_pats)+ "/";

%% load results 
nsr_est 		= [];
sig_est 		= [];
off_diag_est 	= [];
u_est 			= [];
v_est 			= [];
alpha_est 		= [];
beta_est 		= [];
g_est 			= [];
l_est 			= [];

trial_ct        = 0;

term            = ".mat";
dict            = load(path+"result"+term);

tot_fval_arr    = dict.tot_fval_arr;
tot_est_pars_arr = dict.tot_est_pars_arr;

for sample_ind = 1:num_sample
    
    tmp_fval        = squeeze(tot_fval_arr(sample_ind,:));
    tmp_est_pars    = squeeze(tot_est_pars_arr(sample_ind,:,:));

    uhatv           = tmp_est_pars(:,1:num_algs);               % 1:3
    vhatv 			= tmp_est_pars(:,num_algs+1:2*num_algs);    % 4:6
    covhatv         = tmp_est_pars(:,num_algs*2+1 : num_algs*2 + num_algs*(num_algs+1)/2);   % 7:12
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

        [fval(:,trial_ct),inds]         = min(tmp_fval);
        nsr_est(:,trial_ct)             = tmp_nsr_est(inds,:);
        
        cov_est(:,trial_ct)             = covhatv(inds,:);
        cov_mat                         = build_cov_matrix(cov_est(:,trial_ct),num_algs);
        lead_principal(1,trial_ct)      = cov_mat(1,1);
        lead_principal(2,trial_ct)      = det(cov_mat(1:2,1:2));
        lead_principal(3,trial_ct)      = det(cov_mat);
        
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

correct_ct_rank = 0;
for i = 1:trial_ct
    if nsr_est(3,i) < nsr_est(2,i) && nsr_est(2,i) < nsr_est(1,i)
        correct_ct_rank = correct_ct_rank + 1;		
    end
end

correct_ct_identify = 0;
for i = 1:trial_ct
    if nsr_est(3,i) < nsr_est(1,i) && nsr_est(3,i) < nsr_est(2,i) 
        correct_ct_identify = correct_ct_identify + 1;		
    end
end

correct_ct_rank     = correct_ct_rank/trial_ct;
correct_ct_identify = correct_ct_identify/trial_ct;

disp('=========================== Slope ===========================');
disp(['Est mean:   ', num2str(mean(u_est,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(u_est,[],2)','%.4f       ')]);
fprintf('\n');
disp('=========================== Bias ===========================');
disp(['Est mean:   ', num2str(mean(v_est,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(v_est,[],2)','%.4f       ')]);
fprintf('\n');
disp('====================== Noise std. dev. ======================');
disp(['Est mean:   ', num2str(mean(sig_est,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(sig_est,[],2)','%.4f       ')]);
fprintf('\n');
disp('=================== Noise-to-slope ratio ====================');
disp(['Est mean:   ', num2str(mean(nsr_est,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(nsr_est,[],2)','%.4f       ')]);
fprintf('\n');
disp('=================== Noise variance ====================');
disp(['Est mean:   ', num2str(mean(sig_est.^2,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(sig_est.^2,[],2)','%.4f       ')]);
fprintf('\n');
disp('====================== Off-diagnal elements ======================');
disp(['Est mean:   ', num2str(mean(off_diag_est,2)','%.4f       ')]);
disp(['Est std:    ', num2str(std(off_diag_est,[],2)','%.4f       ')]);
fprintf('\n');
disp('====================== Beta distribution ======================');
disp(['Alpha est mean:   ', num2str(mean(alpha_est)','%.4f       ')]);
disp(['Alpha est std:    ', num2str(std(alpha_est)','%.4f       ')]);
disp(['Beta est mean:   ', num2str(mean(beta_est)','%.4f       ')]);
disp(['Beta est std:    ', num2str(std(beta_est)','%.4f       ')]);
disp(['G est mean:   ', num2str(mean(g_est)','%.4f       ')]);
disp(['G est std:    ', num2str(std(g_est)','%.4f       ')]);
disp(['L est mean:   ', num2str(mean(l_est)','%.4f       ')]);
disp(['L est std:    ', num2str(std(l_est)','%.4f       ')]);

% save(path+"stats_min_fval"+term, 'u_est', 'v_est', 'sig_est',...
%      'nsr_est', 'off_diag_est', 'g_est',...
%      'l_est', 'alpha_est', 'beta_est','fval');

 %% parameters when having truth

load("./../data/pat_" + num2str(num_pats)+ "/true_linear_params.mat",'linear_params')

u_true      = linear_params(1:num_sample,1:3);
v_true      = linear_params(1:num_sample,4:6);
var_true    = linear_params(1:num_sample,7:9);
sig_true    = sqrt(var_true);
nsr_true    = sig_true./u_true;
cov_true    = linear_params(1:num_sample,10:12);
 
%% Plot comparison of no-gold-standard evaluation vs. evaluation with gold standard
linewidth       = 1.5;
color_arr       = [170, 89, 39; 248, 199, 122; 115, 144, 67]./255;
marker_arr      = {'d', 'o', 's'};
marker_size     = 6.5;

figure('Position',[400,300,600,450]); 
plot(1:num_sample, nsr_true(:,1)','LineStyle', '-','Color', color_arr(1,:), 'LineWidth', linewidth, 'Marker', marker_arr{1}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(1,:));
hold on
plot(1:num_sample, nsr_true(:,2)','LineStyle', ':','Color', color_arr(2,:), 'LineWidth', linewidth, 'Marker', marker_arr{2}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(2,:));
hold on
plot(1:num_sample, nsr_true(:,3)','LineStyle', '-.','Color', color_arr(3,:), 'LineWidth', linewidth, 'Marker', marker_arr{3}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(3,:));
ylim([0 0.15]);
title('Gold standards available');
xlabel('Trial index');
ylabel('Noise-to-slope ratio');
set(gca,...
  'Box'         , 'off'     , ...
  'fontsize'    , 26        , ...
  'YGrid'       ,'on'       , ...
  'LineWidth'   , 1.5);

figure('Position',[400,300,600,450]); 
plot(1:num_sample, nsr_est(1,:)','LineStyle', '-','Color', color_arr(1,:), 'LineWidth', linewidth, 'Marker', marker_arr{1}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(1,:));
hold on
plot(1:num_sample, nsr_est(2,:)','LineStyle', ':','Color', color_arr(2,:), 'LineWidth', linewidth, 'Marker', marker_arr{2}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(2,:));
hold on
plot(1:num_sample, nsr_est(3,:)','LineStyle', '-.','Color', color_arr(3,:), 'LineWidth', linewidth, 'Marker', marker_arr{3}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(3,:));
ylim([0 0.15]);
title('No-gold-standard evaluation');
xlabel('Trial index');
ylabel('Noise-to-slope ratio');
set(gca,...
  'Box'         , 'off'     , ...
  'fontsize'    , 26        , ...
  'YGrid'       ,'on'       , ...
  'LineWidth'   , 1.5);