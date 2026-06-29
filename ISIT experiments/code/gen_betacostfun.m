function val = gen_betacostfun(params, Thetahat)

num_obs         = size(Thetahat,1);
num_algs        = size(Thetahat,2);

% Slope
u               = params(1:num_algs);

% Bias
v               = params((num_algs+1):(2*num_algs));

% Covariance matrix
cov             = params((2*num_algs+1):(2*num_algs+(num_algs+1)*num_algs/2));
cov_mat         = build_cov_matrix(cov,num_algs);

% FPBD
beta_param      = params((2*num_algs+(num_algs+1)*num_algs/2+1):(2*num_algs+(num_algs+1)*num_algs/2+4));
pdf_alpha       = beta_param(1);
pdf_beta        = beta_param(2);
pdf_g           = beta_param(3);
pdf_l           = beta_param(4);

num_vals        = 100;

xp              = linspace(pdf_l,pdf_g,num_vals)';
pr_beta         = ((xp-pdf_l).^(pdf_alpha-1)) .* ((pdf_g-xp).^(pdf_beta-1)) ./ ( beta(pdf_alpha,pdf_beta) * (pdf_g-pdf_l).^(pdf_alpha+pdf_beta-1) );
if ~isempty(pr_beta(isinf(pr_beta)))
    error(['Error: Some entry in pr_beta is +/- inf: min = ', num2str(min(pr_beta)), ' max = ', num2str(max(pr_beta))]);
end
delxp           = (pdf_g - pdf_l)/num_vals;
pr_beta         = pr_beta/(sum(pr_beta)*delxp);

scaling_fac     = ((2*pi)^num_algs*det(cov_mat))^(-0.5) .* pr_beta;

P               = zeros(num_obs,1);
for obs_ind = 1:num_obs 
    term        = repmat(Thetahat(obs_ind,:),[num_vals,1]) - repmat(u,[num_vals,1]).*repmat(xp,[1,num_algs]) - repmat(v,[num_vals, 1]);
    exp_term    = 1/2 * sum((term/cov_mat).* term,2);
    pr          = scaling_fac.*exp(-exp_term);     
    P(obs_ind)  = trapz(xp,pr); 
end

val             = -sum(log(P));

end