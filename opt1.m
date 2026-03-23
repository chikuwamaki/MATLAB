function output = opt1(f_mat, B_ck, E_ck, N_ck, Y, mu, lambda1, lambda2)
    % f_mat: H x numNodes x channels
    % B_ck, E_ck, N_ck, Y: same size
    % mu, lambda1, lambda2: scalars
    Invmu = 1 / mu;

    F = double(f_mat);
    B = double(B_ck);
    E = double(E_ck);
    N = double(N_ck);
    Y1 = double(Y);

    [h, w, nch] = size(F);

    % threshold parameters
    svd_tau = 1 / mu;        % threshold for singular values (nuclear norm)
    sparse_tau = lambda1 / mu; % threshold for sparse component

    for ch = 1:nch
        % build matrix to decompose
        M = F(:,:,ch) - E(:,:,ch) - N(:,:,ch) + Invmu * Y1(:,:,ch);

        % SVD
        [U, S, V] = svd(M, 'econ');
        s = diag(S);

        % soft-threshold singular values (nuclear norm prox)
        s_shrunk = max(s - svd_tau, 0);

        r = sum(s_shrunk > 0);
        if r == 0
            B(:,:,ch) = zeros(size(M));
        else
            U_r = U(:,1:r);
            V_r = V(:,1:r);
            S_r = diag(s_shrunk(1:r));
            B(:,:,ch) = U_r * S_r * V_r';
        end

        % sparse component (elementwise soft-threshold)
        T = F(:,:,ch) - B(:,:,ch) - N(:,:,ch) + Invmu * Y1(:,:,ch);
        E(:,:,ch) = sign(T) .* max(abs(T) - sparse_tau, 0);

        % noise update (quadratic penalty)
        N(:,:,ch) = (mu * (F(:,:,ch) - B(:,:,ch) - E(:,:,ch) + Invmu * Y1(:,:,ch))) / (mu + lambda2);

        % lagrange multiplier update
        Y1(:,:,ch) = Y1(:,:,ch) + mu * (F(:,:,ch) - B(:,:,ch) - E(:,:,ch) - N(:,:,ch));
    end

    output.B = B;
    output.E = E;
    output.N = N;
    output.Y1 = Y1;
    output.error = norm(F - B - E - N, 'fro');
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.mu = mu;
end
