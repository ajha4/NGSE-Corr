clc;clear;close all;

num_pats        = 25:25:200;

num_algs        = 3;

nsr_est_mean    = [];
nsr_est_std     = [];
nsr_true_mean   = [];
nsr_true_std    = [];


correct_ranks        = zeros(1, length(num_pats));
correct_identifys   = zeros(1, length(num_pats));

for ind = 1:length(num_pats)
    
    path        = "/pat_" + num2str(num_pats(ind));
    load("./../out/" + path +"/stats_min_fval.mat",'nsr_est');  
    nsr_est_mean (:,ind)  = mean(nsr_est,2); 
    nsr_est_std (:,ind)   = std(nsr_est,[],2);
    
    
    load("./../data/pat_" + num2str(num_pats(ind))+ "/true_linear_params.mat",'linear_params')

    u_true      = linear_params(:,1:3)';
    var_true    = linear_params(:,7:9)';
    sig_true    = sqrt(var_true);
    nsr_true    = sig_true./u_true;
    nsr_true_mean (:,ind)  = mean(nsr_true,2); 
    nsr_true_std (:,ind)   = std(nsr_true,[],2);
    
    num_sample = size(nsr_est,2);
    
    correct_ct_rank = 0;
    for i = 1:num_sample
        if nsr_est(3,i) < nsr_est(2,i) && nsr_est(2,i) < nsr_est(1,i)
            correct_ct_rank = correct_ct_rank + 1;		
        end
    end
    correct_ranks(1,ind) = correct_ct_rank/num_sample;

    correct_ct_identify = 0;
    for i = 1:num_sample
        if nsr_est(3,i) < nsr_est(1,i) && nsr_est(3,i) < nsr_est(2,i) 
            correct_ct_identify = correct_ct_identify + 1;		
        end
    end
    correct_identifys(1,ind) = correct_ct_identify/num_sample;
    
end

linewidth       = 2;
marksize        = 11;
capsize         = 14;
color_arr       = [170, 89, 39; 248, 199, 122; 115, 144, 67]./255;
marker_arr      = {'d', 'o', 's'};

figure; 
errorbar(num_pats, nsr_est_mean(1,:), nsr_est_std(1,:), 'LineStyle', '-', 'CapSize', capsize, 'Color', color_arr(1,:), 'LineWidth', linewidth, 'Marker', marker_arr{1}, 'MarkerSize', marksize, 'MarkerFaceColor',color_arr(1,:));
hold on
errorbar(num_pats, nsr_est_mean(2,:), nsr_est_std(2,:), 'LineStyle', ':', 'CapSize', capsize, 'Color', color_arr(2,:), 'LineWidth', linewidth, 'Marker', marker_arr{2}, 'MarkerSize', marksize, 'MarkerFaceColor',color_arr(2,:));
hold on
errorbar(num_pats, nsr_est_mean(3,:), nsr_est_std(3,:), 'LineStyle', '-.', 'CapSize', capsize, 'Color', color_arr(3,:), 'LineWidth', linewidth, 'Marker', marker_arr{3}, 'MarkerSize', marksize, 'MarkerFaceColor',color_arr(3,:));
xlabel('Number of Patients');
ylabel('Noise-to-slope Ratio');
set(gca, ...
  'Box'         , 'off'     , ...
  'XMinorTick'  , 'off'      , ...
  'YMinorTick'  , 'off'      , ...
  'YGrid'       , 'on'      , ...
  'XTick'       , [25    50    75    100    125   150  175  200], ...
  'XTickLabel'  , {'25', '50', '75', '100', '125', '150', '175', '200'}, ...
  'YTick'       , -0.02:0.04:0.14 , ...
  'YTickLabel'  , {'-0.02', '0.02', '0.06', '0.1', '0.14'}, ...
  'XLim'        , [20, 200]   , ...
  'YLim'        , [-0.02, 0.14]   , ...
  'LineWidth'   , 2         , ...
  'FontSize'    , 26);
set(gcf,'Position',[500            150      600            450]);


figure;
b = bar(25:25:200, cat(1, correct_ranks.*100, correct_identifys.*100));
% b(1).FaceColor = [1 0 0];
% b(2).FaceColor = [0 0 1];
xlabel('Number of Patients');
ylabel('Percentage (%)');
set(gca, ...
  'Box'         , 'off'     , ...
  'YGrid'       , 'on'      , ...
  'LineWidth'   , 2         , ...
  'FontSize'    , 26);
set(gcf,'Position',[500            150      600            450]);





