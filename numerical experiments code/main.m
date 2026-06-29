clear;clc

%% different bounds and shape of the true value distribution
gbd_alpha_vec   = [1.5,3, 5];
gbd_beta_vec    = [5,  3, 1.5];

gbd_l_vec       = [0,    0.17,  0.33,  0.5];
gbd_g_vec       = [4.5,  4.67,  4.83,  5];

for beta_ind = 1:length(gbd_alpha_vec)
    
    gbd_alpha = gbd_alpha_vec(beta_ind);
    gbd_beta  = gbd_beta_vec(beta_ind);
    
    for gbd_ind_1 = 1:length(gbd_l_vec)
        
        gbd_l = gbd_l_vec(gbd_ind_1);
            
        gbd_g = gbd_g_vec(gbd_ind_1);
            
        run_ngs_diff_bounds_shape(gbd_alpha,gbd_beta,gbd_l,gbd_g);
        
    end
    
end

%% different level of correlated noise
for lambda = 1:0.5:5
    run_ngs_diff_corr(lambda);
end




