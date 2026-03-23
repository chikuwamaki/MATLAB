function output = optimize_new(F_mat)
    lambda = 1/sqrt(max(size(F_mat)));
    tol = 1e-4 * norm(double(F_mat), 'fro');
    maxIter = 1000;
    lambda1 = 8000 * lambda;
    lambda2 = 1000 * lambda;
    lambda0 = 8000.0;
    %output = alm_rpca_new(F_mat, lambda0, lambda1, lambda2, tol, maxIter);

    alpha = 1.0;
    output = prox_grad(F_mat, lambda0, lambda1, lambda2, alpha, tol, maxIter);
    
end