function [val] = gen_betacostfun_correlated(params,Thetahat)

% This code computes the likelihood for the generalized beta distribution function by incorporating correlated noise.

num_obs     = size(Thetahat,1); 
num_algs    = size(Thetahat,2);

u           = params(1:num_algs);
v           = params(num_algs+1:2*num_algs);

cov         = params(2*num_algs+1:2*num_algs+(num_algs+1) * num_algs / 2);

% Build the covariance matrix from cov
cov_mat     = zeros(num_algs,num_algs);
cur = 1;
for n = 1:num_algs
    num = num_algs + 1 - n;
    cov_mat(n:num_algs , n) = cov(cur:cur+num-1);
    cur = cur + num;
end
di = diag(diag(cov_mat));
tmp = cov_mat - di;
cov_mat = cov_mat + tmp';

beta_param = params(2*num_algs+(num_algs+1) * num_algs / 2+1:2*num_algs+(num_algs+1) * num_algs / 2+4);

num_vals    = 100;
INF         = 1e7;  %Just some large value
INFSMALL    = 1e-6; %Very small value

xp          = linspace(beta_param(4),beta_param(3),num_vals)';
pr_beta     = betapdf((xp - beta_param(4))/(beta_param(3) - beta_param(4)),beta_param(1),beta_param(2))./(beta_param(3) - beta_param(4));
pr_beta(isinf(pr_beta)) = INFSMALL; 

delxp       = (beta_param(3) - beta_param(4))/num_vals;
pr_beta     = pr_beta/(sum(pr_beta)*delxp);
const_fac   = ((2*pi)^num_algs*det(cov_mat))^(-1/2) .* pr_beta;

P = zeros(num_obs,1);
for obs_ind = 1:num_obs 
    
    term = repmat(Thetahat(obs_ind,:),[num_vals,1]) - repmat(u,[num_vals,1]).*repmat(xp,[1,num_algs]) - repmat(v,[num_vals, 1]);
    
    exp_term = 1/2 * term * (cov_mat\term');
    
    exp_term = diag(exp_term);
    
    tmp = const_fac.*exp(-exp_term);
          
    P(obs_ind) = trapz(xp,tmp);
    
end

val = -sum(log(P));

if(isnan(val) || isinf(val))
    %disp('Probably too large value for exp_term');
    val = INF;
end

end