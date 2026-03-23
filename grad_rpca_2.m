function output = grad_rpca_2(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter, alpha_ini)

    [pnum, n, img_c] = size(F_mat);
    
    cliques = maximalCliques(G);
    disp('極大クリーク:');
    for i = 1:length(cliques)
        disp(cliques{i});
    end

    cliques_num = length(cliques);
    node_num = numnodes(G);
    node_member = find_node(cliques);
    K = cell(node_num,1);

    mu = 0.05;
    rho1 = 1.05;
    Invmu = 1/mu;%20
    rho2  = 1.05;
    alpha_base = alpha_ini;
    maxinnerIter = 20;
    
    alpha = cell(node_num,1);

    error_data = zeros(maxIter,1);

    B_ck = cell(cliques_num,1);
    E_ck = cell(cliques_num,1);
    N_ck = cell(cliques_num,1);
    Y_ck = cell(cliques_num,1);

    grad_B_ck = cell(cliques_num,1);
    grad_E_ck = cell(cliques_num,1);
    grad_N_ck = cell(cliques_num,1);

    f_mat_ck = cell(cliques_num,1);
    output_ck = cell(cliques_num,1);
    B = double(zeros(size(F_mat)));
    E = double(zeros(size(F_mat)));
    N = double(zeros(size(F_mat)));

    count_out = 0;

    for i = 1:cliques_num
        f_mat_ck{i} = Make_mat(double(F_mat), cliques{i});
        Y_ck{i} = zeros(size(f_mat_ck{i}));
        
        %B_ck{i} = Make_mat(F_mat, cliques{i});
        B_ck{i} = zeros(size(f_mat_ck{i}));
        %E_ck{i} = Make_mat(F_mat, cliques{i});
        E_ck{i} = zeros(size(f_mat_ck{i}));
        N_ck{i} = zeros(size(f_mat_ck{i}));
    end



    while(maxIter > count_out)
        count_out = count_out + 1;
        error = 0;
        count_in = 0;
        %alpha_base = alpha_ini;
        
        while (maxinnerIter > count_in)
            count_in = count_in + 1;
            error = 0;
            for i = 1:cliques_num
                disp(['Clique ', num2str(i), ': ', num2str(cliques{i})]);
                output_ck{i} = grad_cal(f_mat_ck{i}, B_ck{i}, E_ck{i}, N_ck{i}, Y_ck{i}, mu, lambda0, lambda1, lambda2);

                grad_B_ck{i} = output_ck{i}.dB;
                grad_E_ck{i} = output_ck{i}.dE;
                grad_N_ck{i} = output_ck{i}.dN;
                Y_ck{i} = output_ck{i}.Y;
            end

            for i = 1:node_num
                Bi = zeros(size(B,1), 1, size(B,3));
                Ei = zeros(size(B,1), 1, size(B,3));
                Ni = zeros(size(B,1), 1, size(B,3));
                yi = zeros(size(B,1), 1, size(B,3));
                K{i} = length(node_member{i});
                alpha{i} = alpha_base/K{i};

                for j = 1:K{i}
                    idx = node_member{i}(j);
                    col = get_node_index(cliques{idx}, i);

                    Bi = Bi + double(grad_B_ck{idx}(:, col, :));
                    Ei = Ei + double(grad_E_ck{idx}(:, col, :));
                    Ni = Ni + double(grad_N_ck{idx}(:, col, :));

                end

                %B(:,i,:) = clip(B(:,i,:) - alpha * Bi, 0, 255);
                %E(:,i,:) = clip(E(:,i,:) - alpha * Ei, 0, 255);
                %N(:,i,:) = clip(N(:,i,:) - alpha * Ni, 0, 255);
            
                B(:,i,:) = B(:,i,:) - alpha{i} * Bi;
                E(:,i,:) = E(:,i,:) - alpha{i} * Ei;
                N(:,i,:) = N(:,i,:) - alpha{i} * Ni;
            
            end

            for i = 1:cliques_num
                B_ck{i} = Make_mat(B, cliques{i});
                E_ck{i} = Make_mat(E, cliques{i});
                N_ck{i} = Make_mat(N, cliques{i});
                error = error + norm(f_mat_ck{i} - B_ck{i} - E_ck{i} - N_ck{i}, 'fro');
                fprintf('clique_error:%f\n',norm(f_mat_ck{i} - B_ck{i} - E_ck{i} - N_ck{i}, 'fro'));
            end

            fprintf('distributed_rpca_error: %f, tol:%f\n', norm(double(F_mat) - B - E - N, 'fro') ,tol);

            if (norm(double(F_mat) - B - E - N, 'fro') > tol)
                break;
            end

            alpha_base = alpha_base/rho2;
        end

        %error = norm(F_mat - B - E - N, 'fro');
        
        fprintf('clique_error_sum:%f\n',error);
        error_data(count_out) = error;

        if error < tol
            break;
        end

        for i = 1:cliques_num
            Y_ck{i} = Y_ck{i} + mu * (f_mat_ck{i} - B_ck{i} - E_ck{i} - N_ck{i});
        end
        mu = mu * rho1;
        

        field_h = 600; % height of the field
        field_w = 800; % width of the field

        F_img = mat_to_img(F_mat, field_h, field_w);
        B_img = mat_to_img(uint8(clip(B,0,255)), field_h, field_w);
        E_img = mat_to_img(uint8(clip(E,0,255)), field_h, field_w);
        N_img = mat_to_img(uint8(clip(N,0,255)), field_h, field_w);

        for i = 1:n
            figure(i);
            title_str = sprintf('Result after %d iterations, lambda1:%f, lambda2:%f', count_out, lambda1, lambda2);
            sgtitle(title_str);
            subplot(2,2,1); imshow(F_img(:,:,:,i)); title('Original Image');
            subplot(2,2,2); imshow(B_img(:,:,:,i)); title('Low-Rank Image');
            subplot(2,2,3); imshow(E_img(:,:,:,i)); title('Sparse Image');
            subplot(2,2,4); imshow(N_img(:,:,:,i)); title('Noise Image');
            drawnow;
        end

    end

    output.B = uint8(clip(B,0,255));
    output.E = uint8(clip(E,0,255));
    output.N = uint8(clip(N,0,255));
    output.iter = count_out;
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.lambda0 = lambda0;
    output.error = error_data;

end

