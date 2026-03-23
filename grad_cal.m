function output = grad_cal(f_mat, B_ck, E_ck, N_ck, Y, mu, lambda0, lambda1, lambda2)
    
    Invmu = 1 / mu;

    F = double(f_mat);
    B = double(B_ck);
    E = double(E_ck);
    N = double(N_ck);
    Y1 = double(Y);

    dB = zeros(size(B));
    dE = zeros(size(E));
    dN = zeros(size(N));


    [U1, S1, V1] = svd(B(:,:,1), 'econ');
    [U2, S2, V2] = svd(B(:,:,2), 'econ');
    [U3, S3, V3] = svd(B(:,:,3), 'econ');

    
    %[U1, S1, V1] = svd(F(:,:,1) - E(:,:,1) - N(:,:,1) , 'econ');
    %[U2, S2, V2] = svd(F(:,:,2) - E(:,:,2) - N(:,:,2) , 'econ');
    %[U3, S3, V3] = svd(F(:,:,3) - E(:,:,3) - N(:,:,3) , 'econ');

    %[U1, S1, V1] = svd(F(:,:,1) - E(:,:,1) - N(:,:,1) + Y1(:,:,1) * Invmu, 'econ');
    %[U2, S2, V2] = svd(F(:,:,2) - E(:,:,2) - N(:,:,2) + Y1(:,:,2) * Invmu, 'econ');
    %[U3, S3, V3] = svd(F(:,:,3) - E(:,:,3) - N(:,:,3) + Y1(:,:,3) * Invmu, 'econ');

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

    S_lowrank = sign(S);

    S_lowrank(1,1,1) = 0.0;
    S_lowrank(1,1,2) = 0.0;
    S_lowrank(1,1,3) = 0.0;

    %S_lowrank(1,1,1) = max(max(S(:,:,1)));
    %S_lowrank(1,1,2) = max(max(S(:,:,2)));
    %_lowrank(1,1,3) = max(max(S(:,:,3)));


    for i = 1:size(F,3)

        R = (F(:,:,i) - E(:,:,i) - N(:,:,i) - B(:,:,i));
        %temp = U(:,:,i) * S_lowrank(:,:,i) * V(:,:,i)';
        %disp(lambda0 * temp(round(size(F,1)/2 - 1000),:));
        %disp(R(round(size(F,1))/2 - 1000,:));
        %disp(S(:,:,i));

        %dB(:,:,i) = lambda0 * U(:,:,i) * S_lowrank(:,:,i) * V(:,:,i)' - Y1(:,:,i) - mu * R;
        dB(:,:,i) = lambda0 * U(:,:,i) * V(:,:,i)' - Y1(:,:,i) - mu * R;
        dE(:,:,i) = lambda1 * sign(E(:,:,i)) - Y1(:,:,i) - mu * R;
        dN(:,:,i) = lambda2 * N(:,:,i) - Y1(:,:,i) - mu * R;

        %Y1(:,:,i) = Y1(:,:,i) + mu * R;
    end

    output.dB = dB;
    output.dE = dE;
    output.dN = dN;
    output.Y = Y1;
end