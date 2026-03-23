function output = prox_grad(F_mat, lambda0, lambda1, lambda2, alpha, tol, maxIter)
    
    fprintf('lambda1: %.4f\n', lambda1);
    fprintf('lambda2: %.4f\n', lambda2);
    fprintf('alpha: %.4f\n', alpha);
    fprintf('tol    : %.8f\n', tol);
    
    F = double(F_mat);
    Y = zeros(size(F));
    %Y2 = zeros(size(F));
    mu = 0.05;
    rho = 1.01;
    rho1 = 1.01;
    Invmu = 1/mu;%20

    alpha = Invmu;

    error_data = zeros(maxIter,1);
    value_data = zeros(maxIter,1);
    nuclear_value = zeros(maxIter,1);
    l1_value = zeros(maxIter,1);
    value_diff = zeros(maxIter,1);
    T = zeros(maxIter,1);

    %B = zeros(size(F));
    B = F;
    %A = zeros(size(F));
    E = zeros(size(F));
    N = zeros(size(F));

    B_dash = zeros(size(F));
    E_dash = zeros(size(F));
    %Y_dash = zeros(size(F));
    %N_dash = zeros(size(F));


    count = 0;
    
    while(count < maxIter)
        tic;
        count = count + 1;
        B_dash = zeros(size(F));
        E_dash = zeros(size(F));
        
        B_dash = B + mu * alpha * (F - B - E + Invmu*Y);

        [U1, S1, V1] = svd(B_dash(:,:,1), 'econ');
        [U2, S2, V2] = svd(B_dash(:,:,2), 'econ');
        [U3, S3, V3] = svd(B_dash(:,:,3), 'econ');

        U = zeros(size(U1,1), size(U1,2), size(F,3));
        V = zeros(size(V1,1), size(V1,2), size(F,3));
        S = zeros(size(S1,1), size(S1,2), size(F,3));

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

        for i = 1:size(F,3)
            B(:,:,i) = U(:,:,i) * shrinkage_operator(S(:,:,i), lambda0 * alpha) * V(:,:,i)';
            
        end

        E_dash = E + mu * alpha * (F - B - E + Invmu*Y);

        for i = 1:size(F,3)
            E(:,:,i) = shrinkage_operator(E_dash(:,:,i), lambda1 * alpha);

        end

        Y = Y + mu * (F - B - E);

        mu = mu * rho;
        %alpha = 1/sqrt(count);
        alpha = alpha / rho;
        Invmu = 1/mu;

        T(count) = toc;
        fprintf('Time:%f sec\n', T(count));

        L_value = nuclear_norm(B);
        S_value = l1_norm(E);

        %error = norm(F - B - E - N, 'fro');
        error = norm(F - B - E,'fro');
        value = lambda0 * L_value + lambda1 * S_value;

        fprintf('Iteration %d, error: %f\n', count, error);
        error_data(count) = error;
        L_value = nuclear_norm(B);
        S_value = l1_norm(E);
        %error = norm(A - B - E, 'fro');
        
        fprintf('error:%f, value:%f\n',error,value);
        value_data(count) = value;
        nuclear_value(count) = L_value;
        l1_value(count) = S_value;

        if count ~= 1
            value_diff(count) = value - value_data(count-1);
        end

        if error < tol
            if (value_data(count) - value_data(count-1))/max(value_data(1:count)) < 10^(-4)
                break;
            end
        end


        
        %{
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
        %}
    end
    %output.A = uint8(clip(A, 0, 255));
    output.B = uint8(clip(B, 0, 255));
    output.E = uint8(clip(E, 0, 255));
    output.iter = count;
    output.N = uint8(clip(N, 0, 255));
    output.Y1 = uint8(clip(Y, 0, 255));
    output.error = error_data(1:count);
    output.value = value_data(1:count);
    output.nuclear_value = nuclear_value(1:count);
    output.l1_value = l1_value(1:count);
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.lambda0 = lambda0;
    output.alpha = alpha;
    output.time = T(1:count);
    output.name = 'prox_grad';
end