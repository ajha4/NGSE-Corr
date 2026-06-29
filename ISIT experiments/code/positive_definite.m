function [c, ceq] = positive_definite(params, Thetahat)

num_algs        = size(Thetahat,2);

cov             = params((2*num_algs+1):(2*num_algs+(num_algs+1)*num_algs/2));
cov_mat         = build_cov_matrix(cov,num_algs);

c               = zeros(1, num_algs);
for n = 1:num_algs
    c(n)        = -det(cov_mat(1:n,1:n));
end

ceq             = 0;

end