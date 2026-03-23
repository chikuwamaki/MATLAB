function output = dis_alm_rpca(F_mat, G, lambda1, lambda2, tol, maxIter)
    % Distributed ALM for RPCA
    % F_mat: input data matrix (each column is a data point)
    % G: graph object representing the relationships between data points
    % lambda1, lambda2: regularization parameters
    % tol: tolerance for convergence
    % maxIter: maximum number of iterations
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

    mu = 0.005;
    rho = 1.05;
    Invmu = 1/mu;%
        

    B_ck = cell(cliques_num,1);
    E_ck = cell(cliques_num,1);
    N_ck = cell(cliques_num,1);
    Y_ck = cell(cliques_num,1);
    f_mat_ck = cell(cliques_num,1);
    output_ck = cell(cliques_num,1);
    B = double(zeros(size(F_mat)));
    E = double(zeros(size(F_mat)));
    N = double(zeros(size(F_mat)));

    count = 0;
    for i = 1:cliques_num
        f_mat_ck{i} = Make_mat(F_mat, cliques{i});
        Y_ck{i} = zeros(size(f_mat_ck{i}));
        B_ck{i} = zeros(size(f_mat_ck{i}));
        E_ck{i} = zeros(size(f_mat_ck{i}));
        N_ck{i} = zeros(size(f_mat_ck{i}));
    end

    while(maxIter > count)
        count = count + 1;
        error = 0;
        fprintf('Iteration %d\n', count);

        for i = 1:cliques_num
            disp(['Clique ', num2str(i), ': ', num2str(cliques{i})]);
            
            
            
            output_ck{i} = opt(f_mat_ck{i}, B_ck{i}, E_ck{i}, N_ck{i}, Y_ck{i}, mu, lambda1, lambda2);

            B_ck{i} = output_ck{i}.B;
            E_ck{i} = output_ck{i}.E;
            N_ck{i} = output_ck{i}.N;
            Y_ck{i} = output_ck{i}.Y1;

            %F_img = mat_to_img(F_mat, 2000, 2000);
            %B_img = mat_to_img(uint8(clip(B_ck{i},0,255)), 2000, 2000);
            %E_img = mat_to_img(uint8(clip(E_ck{i},0,255)), 2000, 2000);
            %N_img = mat_to_img(uint8(clip(N_ck{i},0,255)), 2000, 2000);

            %for j = 1:length(cliques{i})
            %    figure(j);
            %    title_str = sprintf('Result after %d iterations, lambda1:%d, lambda2:%d', count, lambda1, lambda2);
            %    sgtitle(title_str);
            %    subplot(2,2,1); imshow(F_img(:,:,:,j)); title('Original Image');
            %    subplot(2,2,2); imshow(B_img(:,:,:,j)); title('Low-Rank Image');
            %    subplot(2,2,3); imshow(E_img(:,:,:,j)); title('Sparse Image');
            %    subplot(2,2,4); imshow(N_img(:,:,:,j)); title('Noise Image');
            %    drawnow;
            %end

        end

        for i = 1:node_num
            Bi = zeros(size(B,1), 1, size(B,3));
            Ei = zeros(size(B,1), 1, size(B,3));
            Ni = zeros(size(B,1), 1, size(B,3));
            yi = zeros(size(B,1), 1, size(B,3));
            K{i} = length(node_member{i});

            for j = 1:K{i}
                idx = node_member{i}(j);
                col = get_node_index(cliques{idx}, i);
                Bi = Bi + double(B_ck{idx}(:, col, :));
                Ei = Ei + double(E_ck{idx}(:, col, :));
                Ni = Ni + double(N_ck{idx}(:, col, :));
                yi = yi + double(Y_ck{idx}(:, col, :));

            end

            B(:,i,:) = Bi / K{i};
            E(:,i,:) = Ei / K{i};
            %N(:,i,:) = Ni / K{i};
            N(:,i,:) = (yi / K{i} + mu * (double(F_mat(:,i,:)) - B(:,i,:) - E(:,i,:)))/(lambda2 + mu);

        end

        for i = 1:cliques_num
            B_ck{i} = Make_mat(B, cliques{i});
            E_ck{i} = Make_mat(E, cliques{i});
            N_ck{i} = Make_mat(N, cliques{i});
            error = error + norm(f_mat_ck{i} - B_ck{i} - E_ck{i} - N_ck{i}, 'fro');
        end

        fprintf('distributed_rpca_error: %f, tol:%f\n', error,tol);
        fprintf('iter %d: ||F-B-E-N||=%.4e, ||B||_F=%.4e, ||E||_1=%.4e\n', count, error, norm(B(:)), sum(abs(E(:))));

        if error < tol
            break;
        end

        mu = mu * rho;
        %Invmu = 1/mu;

        field_h = 600; % height of the field
        field_w = 800; % width of the field

        F_img = mat_to_img(F_mat, field_h, field_w);
        B_img = mat_to_img(uint8(clip(B,0,255)), field_h, field_w);
        E_img = mat_to_img(uint8(clip(E,0,255)), field_h, field_w);
        N_img = mat_to_img(uint8(clip(N,0,255)), field_h, field_w);

        for i = 1:n
            figure(i);
            title_str = sprintf('Result after %d iterations, lambda1:%f, lambda2:%f', count, lambda1, lambda2);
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
    output.iter = count;
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;

end