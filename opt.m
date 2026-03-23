function output = opt(f_mat, B_ck, E_ck, N_ck, Y, mu, lambda1, lambda2)

    
    Invmu = 1/mu;%20

    F = double(f_mat);

    B = double(B_ck);
    E = double(E_ck);
    N = double(N_ck);
    Y1 = double(Y);


    [U1, S1, V1] = svd(F(:,:,1) - E(:,:,1) - N(:,:,1) + Y1(:,:,1) * Invmu, 'econ');
    [U2, S2, V2] = svd(F(:,:,2) - E(:,:,2) - N(:,:,2) + Y1(:,:,2) * Invmu, 'econ');
    [U3, S3, V3] = svd(F(:,:,3) - E(:,:,3) - N(:,:,3) + Y1(:,:,3) * Invmu, 'econ');

    U = zeros(size(U1,1), size(U1,2), size(F,3));
    V = zeros(size(V1,1), size(V1,2), size(F,3));
    S = zeros(size(S1,1), size(S1,2), size(F,3));
        
    S_lowrank  = zeros(size(S));

    U(:,:,1) = U1;
    U(:,:,2) = U2;
    U(:,:,3) = U3;

    V(:,:,1) = V1;
    V(:,:,2) = V2;
    V(:,:,3) = V3;

    S(:,:,1) = S1;
    S(:,:,2) = S2;
    S(:,:,3) = S3;
        
    S_lowrank(1,1,1) = max(max(S(:,:,1)));
    S_lowrank(1,1,2) = max(max(S(:,:,2)));
    S_lowrank(1,1,3) = max(max(S(:,:,3)));

    for i = 1:size(F,3)
            
        B(:,:,i) = U(:,:,i) * S_lowrank(:,:,i) * V(:,:,i)';
        E(:,:,i) = shrinkage_operator(F(:,:,i) - B(:,:,i) - N(:,:,i) + Invmu * Y1(:,:,i), lambda1 * Invmu);
        N(:,:,i) = (mu * (F(:,:,i) - B(:,:,i) - E(:,:,i) + Y1(:,:,i) * Invmu)) / (mu + lambda2);

        Y1(:,:,i) = Y1(:,:,i) + mu * (F(:,:,i) - B(:,:,i) - E(:,:,i) - N(:,:,i));
            
    end

        
    error = norm(F - B - E - N, 'fro');
    fprintf('opt_error:%f\n',error);
        
    %mu = mu * rho;
    %Invmu = 1/mu;
   
    %output.A = uint8(clip(A, 0, 255));
    output.B = B;
    output.E = E;
    output.N = N;
    output.Y1 = Y1;
    output.error = error;
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.mu = mu;

end