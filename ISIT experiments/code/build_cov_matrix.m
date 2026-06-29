function cov_mat = build_cov_matrix(cov, num_algs)

cov_mat         = zeros(num_algs,num_algs);

cur             = 1;
for n = 1:num_algs
    num                         = num_algs + 1 - n;
    cov_mat(n:num_algs , n)     = cov(cur:cur+num-1);
    cur                         = cur + num;
end

di              = diag(diag(cov_mat));
tmp             = cov_mat - di;
cov_mat         = cov_mat + tmp';

end