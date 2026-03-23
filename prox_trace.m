function output = prox_trace(L_l_dash, beta)
    L = zeros(size(L_l_dash));

    [U1, S1, V1] = svd(L_l_dash(:,:,1), 'econ');
    [U2, S2, V2] = svd(L_l_dash(:,:,2), 'econ');
    [U3, S3, V3] = svd(L_l_dash(:,:,3), 'econ');

    U = zeros(size(U1,1), size(U1,2), size(L,3));
    V = zeros(size(V1,1), size(V1,2), size(L,3));
    S = zeros(size(S1,1), size(S1,2), size(L,3));

    U(:,:,1) = U1;
    U(:,:,2) = U2;
    U(:,:,3) = U3;

    V(:,:,1) = V1;
    V(:,:,2) = V2;
    V(:,:,3) = V3;

    S(:,:,1) = S1;
    S(:,:,2) = S2;
    S(:,:,3) = S3;

    %disp(S)

    for i = 1:size(L,3)
        L(:,:,i) = U(:,:,i) * shrinkage_operator(S(:,:,i), beta) * V(:,:,i)';
        
    end

    output = L;

end