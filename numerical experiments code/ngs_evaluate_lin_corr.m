function [fval_arr, est_pars_arr] = ngs_evaluate_lin_corr(Thetahat, searchspace_pars, noise_ind)

% This function performs the MATLAB fmincon searching algorithm

num_algs            = size(Thetahat,2);

amin                = searchspace_pars(1, 1 : num_algs);
amax                = searchspace_pars(2, 1 : num_algs);

bmin                = searchspace_pars(1, num_algs+1:2*num_algs);
bmax                = searchspace_pars(2, num_algs+1:2*num_algs);

Kmin                = searchspace_pars(1, 2*num_algs+1 : 2*num_algs+(num_algs+1)*num_algs/2);
Kmax                = searchspace_pars(2, 2*num_algs+1 : 2*num_algs+(num_algs+1)*num_algs/2);

min_truedist_par    = searchspace_pars(1, 2*num_algs+(num_algs+1)*num_algs/2+1 : end);
max_truedist_par    = searchspace_pars(2, 2*num_algs+(num_algs+1)*num_algs/2+1 : end);

no_var              = 2*num_algs+(num_algs+1)*num_algs/2+4;

INF                 = 1e7;

minvec              = [amin bmin Kmin min_truedist_par];
maxvec              = [amax bmax Kmax max_truedist_par];

max_global_iterations = 10;

soln_conv           = 0;
iter_count          = 0;
max_fun_evals       = 100*no_var;
max_iter_counts     = 100;
tolerancex          = 1e-15;
tolerance_fun       = 1e-6;

est_pars_arr        = zeros(max_global_iterations, no_var);
fval_arr            = zeros(max_global_iterations, 1);

max_tot_cts         = 50;
max_tot_ct          = 0;

while(~soln_conv)

    
    max_tot_ct      = max_tot_ct + 1;
    
    % Initialize starting points for fmincon algorithm
    startvec = (maxvec - minvec) .* rand(1) + minvec;
    
    warning off;
    condition       = true;
    
    gen_betacostfun_correlated(startvec,Thetahat);
    positive_definite(startvec,Thetahat);
    
    while(condition)

        % Fix the error due to the initialization of covariance matrix
        % Error using barrier. Objective function is undefined at initial point. Fmincon cannot continue.
    
        try
            [vals,fval,exitflag] = fmincon(@(vals)gen_betacostfun_correlated(vals,Thetahat),...
                                    startvec,[],[],[],[],...
                                    minvec,maxvec, ...
                                    @(vals)positive_definite(vals,Thetahat),...
                                    optimset('TolX',tolerancex,...
                                             'TolFun',tolerance_fun,...
                                             'Display','off',...
                                             'MaxIter',max_iter_counts,...
                                             'MaxFunEvals',max_fun_evals));
            condition = false;  
        catch
            % Initialize starting points for fmincon algorithm
            startvec = (maxvec - minvec) .* rand(1) + minvec;
        end

    end
    
    if exitflag > 0 && fval < INF

        iter_count = iter_count + 1;
        fval_arr(iter_count) = fval;
        est_pars_arr(iter_count,:) = vals;

    end
    
    if(iter_count >= max_global_iterations || max_tot_ct >= max_tot_cts)
        soln_conv = 1;
        disp(['Noise index = ', num2str(noise_ind),' finished (', num2str(iter_count), ' / ', num2str(max_tot_ct)]);
    end
    
end

end