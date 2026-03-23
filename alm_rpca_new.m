function output = alm_rpca_new(F_mat, lambda0, lambda1, lambda2, tol, maxIter)
    
    fprintf('lambda1: %.4f\n', lambda1);
    fprintf('lambda2: %.4f\n', lambda2);
    fprintf('tol    : %.8f\n', tol);
    
    F = double(F_mat);
    Y1 = zeros(size(F));
    %Y2 = zeros(size(F));
    mu = 0.0001;
    rho = 1.5;
    Invmu = 1/mu;%20

    error_data = zeros(maxIter,1);
    value_data = zeros(maxIter,1);
    T = zeros(maxIter,1);

    B = zeros(size(F));
    %A = zeros(size(F));
    E = zeros(size(F));
    N = zeros(size(F));

    count = 0;

    while(count < maxIter)
        tic;
        count = count + 1;
        
        %[U1, S1, V1] = svd(B(:,:,1) + Y2(:,:,1) * Invmu, 'econ');
        %[U2, S2, V2] = svd(B(:,:,2) + Y2(:,:,2) * Invmu, 'econ');
        %[U3, S3, V3] = svd(B(:,:,3) + Y2(:,:,3) * Invmu, 'econ');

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
        %disp(S_lowrank);

        for i = 1:size(F,3)
            %A(:,:,i) = U(:,:,i) * S_lowrank(:,:,i) * V(:,:,i)';
            %A(:,:,i) = U(:,:,i) * S(:,:,i) * V(:,:,i)';
            %E(:,:,i) = shrinkage_operator(F(:,:,i) - B(:,:,i) - N(:,:,i) + Y1(:,:,i) * Invmu, lambda1 * Invmu);
            %N(:,:,i) = ((mu/(mu + lambda2)) * (F(:,:,i) - B(:,:,i) - E(:,:,i) + Y1(:,:,i) * Invmu));
            %T = F(:,:,i) + A(:,:,i) - E(:,:,i) - N(:,:,i) + Invmu * (Y1(:,:,i) - Y2(:,:,i));
            %B(:,:,i) = T / 2.0;
            
            %B(:,:,i) = U(:,:,i) * S_lowrank(:,:,i) * V(:,:,i)';
            B(:,:,i) = U(:,:,i) * shrinkage_operator(S(:,:,i),Invmu) * V(:,:,i)';
            %B(:,:,i) = U(:,:,i) * wthresh(S(:,:,i), 's', Invmu) * V(:,:,i)'; % ソフトしきい値処理
            E(:,:,i) = shrinkage_operator(F(:,:,i) - B(:,:,i) - N(:,:,i) + Invmu * Y1(:,:,i), lambda1 * Invmu);
            %E(:,:,i) = wthresh(F(:,:,i) - B(:,:,i) - N(:,:,i) + Invmu * Y1(:,:,i), 's', lambda1 * Invmu);
            N(:,:,i) = (mu * (F(:,:,i) - B(:,:,i) - E(:,:,i) + Y1(:,:,i) * Invmu)) / (mu + lambda2);



            Y1(:,:,i) = Y1(:,:,i) + mu * (F(:,:,i) - B(:,:,i) - E(:,:,i) - N(:,:,i));
            
        end

        mu = mu * rho;
        Invmu = 1/mu;

        T(count) = toc;
        fprintf('time:%f sec\n', T(count));
        %disp(B(2000000-1000,:,:));

        %error = norm(F - B - E - N, 'fro') + norm(B - A, 'fro');
        error = norm(F - B - E - N, 'fro');
        value = lambda0*nuclear_norm(B)+lambda1*l1_norm(E);

        fprintf('Iteration %d, error: %f, value: %f\n', count, error, value);

        error_data(count) = error;
        value_data(count) = value;

        if error < tol
            fprintf('Converged at iteration %d, error: %f\n', count, error);
            break;
        end
        

        field_h = 600; % height of the field
        field_w = 800; % width of the field

        
        F_img = mat_to_img(uint8(clip(F,0,255)), field_h, field_w);
        B_img = mat_to_img(uint8(clip(B,0,255)), field_h, field_w);
        E_img = mat_to_img(uint8(clip(E,0,255)), field_h, field_w);
        N_img = mat_to_img(uint8(clip(N,0,255)), field_h, field_w);
        
        for i = 1:size(F_img, 4)
            figure(i); %clf; % 1枚ずつ更新
            subplot(1,4,1); imshow(F_img(:,:,:,i)); title('Original');
            subplot(1,4,2); imshow(B_img(:,:,:,i)); title('Low-Rank');
            subplot(1,4,3); imshow(E_img(:,:,:,i)); title('Sparse');
            subplot(1,4,4); imshow(N_img(:,:,:,i)); title('Noise');
            drawnow; % 描画更新を即座に反映
        end
        
    end
    %output.A = uint8(clip(A, 0, 255));
    output.B = uint8(clip(B, 0, 255));
    output.E = uint8(clip(E, 0, 255));
    output.iter = count;
    output.N = uint8(clip(N, 0, 255));
    output.Y1 = uint8(clip(Y1, 0, 255));
    output.error = error_data(1:count);
    output.value = value_data(1:count);
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.time = T(1:count);
    output.name = 'alm_rpca_new';
end