function [fval_arr, est_pars_arr] = ngs_optimize(Thetahat,searchspace,sample_ind)

no_var              = size(searchspace,2);

minvec              = searchspace(1,:);
maxvec              = searchspace(2,:);

success_ct          = 0;
max_success         = 10;

trial_ct            = 0;
max_trials          = 50;

soln_conv           = 0;

INF                 = 1e7;

est_pars_arr        = zeros(max_success, no_var);
fval_arr            = zeros(max_success, 1);

TolX                = 1e-10;             
TolFun              = 1e-12;
MaxIter             = 1000;       
MaxFunEvals         = 1000*no_var;

while(~soln_conv)
    
    trial_ct        = trial_ct + 1;
    
    % Random initialization
    startvec        = (maxvec - minvec) .* rand(1,no_var) + minvec;

    % Sanity check function correctness
    gen_betacostfun(startvec,Thetahat);
    positive_definite(startvec,Thetahat);
    
    % Perform optimization using fmincon
    warning off;
    condition       = true;
    while (condition)
        try 
            [vals,fval,exitflag] = fmincon(@(vals)gen_betacostfun(vals,Thetahat),...
                                    startvec,...
                                    [],[],[],[],...
                                    minvec,maxvec, ...
                                    @(vals)positive_definite(vals,Thetahat),...
                                    optimset('TolX',TolX,...
                                             'TolFun',TolFun,...
                                             'Display','off',...
                                             'MaxIter',MaxIter,...
                                             'MaxFunEvals',MaxFunEvals));
            condition = false;
        catch
            
            % Re-initialize
              startvec        = (maxvec - minvec) .* rand(1,no_var) + minvec;
        end
    end
    
%     exitflag
    
    if exitflag > 0 && fval < INF
        success_ct                  = success_ct + 1;
        fval_arr(success_ct)        = fval;
        est_pars_arr(success_ct,:)  = vals;
    end
    
    if(success_ct >= max_success || trial_ct >= max_trials)
        soln_conv                   = 1;
        disp(['Sample index = ', num2str(sample_ind),' finished (', num2str(success_ct), ' / ', num2str(trial_ct)]);
    end
        
end

end