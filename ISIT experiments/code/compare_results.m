clc;clear;close all;

num_algs        = 3;
num_sample      = 100;
num_pats        = 200;

path            = "pat_" + num2str(num_pats) + "/";

%% choose sample index
choose_ind = 1:100;
num_choose = length(choose_ind);

%% load NGS statistics !!!! NGSE need to have output for all the initial samples, remember to check that
load("./../out/" + path +"stats_min_fval.mat",...
    'u_est', 'v_est', 'sig_est','nsr_est', 'off_diag_est',...
    'g_est','l_est', 'alpha_est', 'beta_est','fval');  

u_est       = u_est(:,choose_ind);
v_est       = v_est(:,choose_ind);
sig_est     = sig_est(:,choose_ind);
nsr_est     = nsr_est(:,choose_ind);
off_diag_est= off_diag_est(:,choose_ind);

alpha_est   = alpha_est(choose_ind);
beta_est    = beta_est(choose_ind);
g_est       = g_est(choose_ind);
l_est       = l_est(choose_ind);

fval        = fval(choose_ind);

correct_ct_rank = 0;
for i = 1:num_choose
    if nsr_est(3,i) < nsr_est(2,i) && nsr_est(2,i) < nsr_est(1,i)
        correct_ct_rank = correct_ct_rank + 1;		
    end
end

correct_ct_identify = 0;
for i = 1:num_choose
    if nsr_est(3,i) < nsr_est(1,i) && nsr_est(3,i) < nsr_est(2,i) 
        correct_ct_identify = correct_ct_identify + 1;		
    end
end

correct_ct_rank     = correct_ct_rank/num_choose;
correct_ct_identify = correct_ct_identify/num_choose;


%% parameters when having truth

load("./../data/pat_" + num2str(num_pats)+ "/true_linear_params.mat",'linear_params')

u_true      = linear_params(choose_ind,1:3);
v_true      = linear_params(choose_ind,4:6);
var_true    = linear_params(choose_ind,7:9);
sig_true    = sqrt(var_true);
nsr_true    = sig_true./u_true;
cov_true    = linear_params(choose_ind,10:12);


%%
disp('=========================== Slope ===========================');
disp(['True mean:   ', num2str(mean(u_true,1),'%.3f       ')]);
disp(['True std:    ', num2str(std(u_true,0,1),'%.3f       ')]);
disp(['Est. mean:   ', num2str(mean(u_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(u_est,0,2)','%.3f       ')]);

disp('=========================== Bias ===========================');
disp(['True mean:   ', num2str(mean(v_true,1),'%.3f       ')]);
disp(['True std:    ', num2str(std(v_true,0,1),'%.3f       ')]);
disp(['Est. mean:   ', num2str(mean(v_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(v_est,0,2)','%.3f       ')]);

disp('====================== Noise std. dev. ======================');
disp(['True mean:   ', num2str(mean(sig_true,1),'%.3f       ')]);
disp(['True std:    ', num2str(std(sig_true,0,1),'%.3f       ')]);
disp(['Est. mean:   ', num2str(mean(sig_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(sig_est,0,2)','%.3f       ')]);

disp('=================== Noise-to-slope ratio ====================');
disp(['True mean:   ', num2str(mean(nsr_true,1),'%.3f       ')]);
disp(['True std:    ', num2str(std(nsr_true,0,1),'%.3f       ')]);
disp(['Est. mean:   ', num2str(mean(nsr_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(nsr_est,0,2)','%.3f       ')]);

disp('================== Off-diagonal elements ====================');
disp(['True mean:   ', num2str(mean(cov_true,1),'%.3f       ')]);
disp(['True std:    ', num2str(std(cov_true,0,1),'%.3f       ')]);
disp(['Est. mean:   ', num2str(mean(off_diag_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(off_diag_est,0,2)','%.3f       ')]);

disp('================== alpha ====================');
disp(['Est. mean:   ', num2str(mean(alpha_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(alpha_est,0,2)','%.3f       ')]);

disp('================== beta ====================');
disp(['Est. mean:   ', num2str(mean(beta_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(beta_est,0,2)','%.3f       ')]);

disp('================== l ====================');
disp(['Est. mean:   ', num2str(mean(l_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(l_est,0,2)','%.3f       ')]);

disp('================== g ====================');
disp(['Est. mean:   ', num2str(mean(g_est,2)','%.3f       ')]);
disp(['Est. std:    ', num2str(std(g_est,0,2)','%.3f       ')]);

disp(['Accurately identified all rankings:              ', num2str(correct_ct_rank)]);
disp(['Accurately identified the most precise method:   ', num2str(correct_ct_identify)]);


%% Plot comparison of no-gold-standard evaluation vs. evaluation with gold standard
linewidth       = 1.5;
color_arr       = [170, 89, 39; 248, 199, 122; 115, 144, 67]./255;
marker_arr      = {'d', 'o', 's'};
marker_size     = 6.5;

figure('Position',[400,300,600,450]); 
plot(1:num_choose, nsr_true(:,1)','LineStyle', '-','Color', color_arr(1,:), 'LineWidth', linewidth, 'Marker', marker_arr{1}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(1,:));
hold on
plot(1:num_choose, nsr_true(:,2)','LineStyle', ':','Color', color_arr(2,:), 'LineWidth', linewidth, 'Marker', marker_arr{2}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(2,:));
hold on
plot(1:num_choose, nsr_true(:,3)','LineStyle', '-.','Color', color_arr(3,:), 'LineWidth', linewidth, 'Marker', marker_arr{3}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(3,:));
% xlim([0 num_choose]);
ylim([0 0.15]);
title('Gold standards available');
xlabel('Trial index');
ylabel('Noise-to-slope ratio');
set(gca,...
  'Box'         , 'off'     , ...
  'fontsize'    , 18        , ...
  'YGrid'       ,'on'       , ...
  'LineWidth'   , 1.5);

figure('Position',[400,300,600,450]); 
plot(1:num_choose, nsr_est(1,:)','LineStyle', '-','Color', color_arr(1,:), 'LineWidth', linewidth, 'Marker', marker_arr{1}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(1,:));
hold on
plot(1:num_choose, nsr_est(2,:)','LineStyle', ':','Color', color_arr(2,:), 'LineWidth', linewidth, 'Marker', marker_arr{2}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(2,:));
hold on
plot(1:num_choose, nsr_est(3,:)','LineStyle', '-.','Color', color_arr(3,:), 'LineWidth', linewidth, 'Marker', marker_arr{3}, 'MarkerSize', marker_size, 'MarkerFaceColor',color_arr(3,:));
% xlim([0 num_choose]);
ylim([0 0.15]);
title('No-gold-standard evaluation');
xlabel('Trial index');
ylabel('Noise-to-slope ratio');
set(gca,...
  'Box'         , 'off'     , ...
  'fontsize'    , 18        , ...
  'YGrid'       ,'on'       , ...
  'LineWidth'   , 1.5);





