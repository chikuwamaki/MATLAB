function output = optimize(F_mat)
    lambda = 1/sqrt(max(size(F_mat)));
    tol = 1e-5 * norm(double(F_mat), 'fro');
    maxIter = 1000;
    lambda1 = 5 * lambda;
    lambda2 = 1000 * lambda;
    output = alm_rpca(F_mat, lambda1, lambda2, tol, maxIter);
    
end