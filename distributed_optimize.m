function output = distributed_optimize(F_mat, G)
    lambda = 1/sqrt(max(size(F_mat)));
    tol = 1e-4 * norm(double(F_mat), 'fro');
    maxIter = 1000;
    %lambda1 = 1000 * lambda;
    %lambda2 = 2000 * lambda;

    lambda1 = 16000 * lambda;
    lambda2 = 1000 * lambda;
    lambda0 = 8000;

    lambda1_2 = 16000 * lambda;
    lambda2_2 = 1000 * lambda;
    lambda0_2 = 8000;

    alpha_ini = 0.65;
    %output = dis_alm_rpca(F_mat, G, lambda1, lambda2, tol, maxIter);
    %output = grad_rpca(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter,alpha_ini);
    %output = grad_rpca_2(F_mat, G, lambda0_2, lambda1_2, lambda2_2, tol, maxIter,alpha_ini);
    output = dis_prox_grad(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter);
    %output = demo(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter);
    %output = dis_prox_grad2(F_mat, G, lambda0_2, lambda1_2, lambda2_2, tol, maxIter);
end