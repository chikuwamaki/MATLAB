function output = distributed_multiview_optimize(F_mat, G)
    lambda = 1/sqrt(max(size(F_mat)));
    tol = 1e-4 * norm(double(F_mat), 'fro');
    maxIter = 1000;
    %lambda1 = 1000 * lambda;
    %lambda2 = 2000 * lambda;

    lambda1 = 8000 * lambda;
    lambda2 = 1000 * lambda;
    lambda0 = 1000;

    alpha_ini = 0.65;
    
    output = dis_multi_prox_grad(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter);
end