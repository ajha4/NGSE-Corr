function [c,ceq] = positive_definite(params,Thetahat)

% This function defines the nonlinear constraint for the fmincon algorithm

% The constraint is defined to ensure that the estimated covariance matrix is positive definite

num_algs = size(Thetahat,2);

cov  = params(2*num_algs+1 : 2*num_algs+(num_algs+1)*num_algs/2);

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

c = zeros(1, num_algs);

for n = 1:num_algs
    c(n) = -det(cov_mat(1:n,1:n));
end

ceq = [];

end