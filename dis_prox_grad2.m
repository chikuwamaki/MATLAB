function output = dis_prox_grad(F_mat, G, lambda0, lambda1, lambda2, tol, maxIter)

    fprintf('lambda1: %.4f\n', lambda1);
    fprintf('lambda2: %.4f\n', lambda2);
    fprintf('lambda0: %.4f\n', lambda0);
    fprintf('tol    : %.8f\n', tol);

    [pnum, n, img_c] = size(F_mat);
    A = double(F_mat);

    cliques = cell(4,1);
    %{
    for i = 1:n
        cliques{1} = [cliques{1},i];
    end
    %}
    
    for i = 1:4
        for j=1:20
            cliques{i} = [cliques{i}, 10 * (i-1) + j];
        end
    end
    
    

    disp('極大クリーク:');
    for i = 1:length(cliques)
        disp(cliques{i});
    end
    

    cliques_num = length(cliques);
    %disp(cliques_num);
    node_num = numnodes(G);
    node_member = find_node(cliques);
    K = cell(node_num,1);
    %disp(cliques_num);
    %disp(node_num);

    mu = 0.05;
    %mu = pnum/(n * norm(A, 'fro'));
    mu_dash = 0.1;
    rho = 1.01;
    rho_dash = 1.005;
    Invmu = 1/mu;%20
    Invmu_dash = 1/mu_dash;
    alpha_ini = 1.0;
    beta_ini = 1.0;
    

    alpha = cell(node_num,1);
    node_time = cell(node_num,1);
    for i = 1:node_num
        alpha{i} = alpha_ini;
        node_time{i} = zeros(maxIter,1);
    end

    beta = cell(cliques_num,1);
    clique_time = cell(cliques_num,1);
    for j = 1:cliques_num
        beta{j} = beta_ini;
        clique_time{j} = zeros(maxIter,1);
    end
    
    error_data = zeros(maxIter,1);
    T = zeros(maxIter,1);

    L_l = cell(cliques_num,1);
    Y_l = cell(cliques_num,1);
    A_l = cell(cliques_num,1);
    S_l = cell(cliques_num,1);

    L_l_dash = cell(cliques_num,1);

    y = cell(cliques_num, cliques_num, node_num);

    %L = double(zeros(size(A)));
    L = double(A);
    S = double(zeros(size(A)));
    N = double(zeros(size(A)));
    S_dash = double(zeros(size(A)));

    count = 0;

    for i = 1:cliques_num
        A_l{i} = Make_mat(double(A), cliques{i});
        Y_l{i} = zeros(size(A_l{i}));
        L_l{i} = Make_mat(A, cliques{i});
        %L_l{i} = zeros(size(A_l{i}));
        %S_ck{i} = Make_mat(A, cliques{i});
        S_l{i} = zeros(size(A_l{i}));
        %N_l{i} = zeros(size(A_l{i}));

    end

    for ii = 1:cliques_num
        for jj = 1:cliques_num
            for kk = 1:node_num
                y{ii,jj,kk} = zeros(size(A(:,1,:)));
            end
        end
    end

    

    while(maxIter > count)
        tic;
        count = count + 1;
        error = 0;
        fprintf('Iteration %d\n', count);

        for i = 1:cliques_num
            tStart_clique = tic;
            L_l_dash{i} = zeros(size(A_l{i}));
            %disp(size(L_l{i}));
            L_l_dash{i} = L_l{i} + mu * beta{i} * (A_l{i} - L_l{i} - S_l{i} + Invmu * Y_l{i});
            %disp(size(L_l_dash{i}));
            
            
            for j = 1:cliques_num
                tStart_node = tic;
                if i==j
                    continue;
                end
                I = intersect(cliques{i},cliques{j},'stable');
                I_size = length(I);
                for k = 1:length(I)
                    col1 = get_node_index(cliques{i},I(k));
                    col2 = get_node_index(cliques{j},I(k));
                    %fprintf('i:%d, j:%d, I(k):%d, col1:%d, col2:%d \n',i,j,I(k),col1,col2);
                    if i<j
                        L_l_dash{i}(:,col1,:) = L_l_dash{i}(:,col1,:) +  beta{i}/I_size * mu_dash * (L_l{i}(:,col1,:) - L_l{j}(:,col2,:) + Invmu_dash * y{i,j,k});
                    elseif j<i
                        L_l_dash{i}(:,col1,:) = L_l_dash{i}(:,col1,:) -  beta{i}/I_size * mu_dash * (L_l{j}(:,col2,:) - L_l{i}(:,col1,:) + Invmu_dash * y{j,i,k});
                    end
                end
            end
            

            L_l{i} = prox_trace(L_l_dash{i}, beta{i}*lambda0);
            clique_time{i}(count) = toc(tStart_clique);
        end

        for i = 1:node_num
            tStart_node = tic;
            S_dash(:,i,:) = zeros(size(S(:,i,:)));

            S_dash(:,i,:) = S_dash(:,i,:) + S(:,i,:);

            K{i} = length(node_member{i});
            %disp(K{i});

            for j = 1:length(node_member{i})
                col = get_node_index(cliques{node_member{i}(j)},i);
                %disp(col);
                S_dash(:,i,:) = S_dash(:,i,:) + mu * alpha{i}/K{i} * (A(:,i,:) - L_l{node_member{i}(j)}(:,col,:) - S(:,i,:) + Invmu * Y_l{node_member{i}(j)}(:,col,:));
            end

            S(:,i,:) = prox_l1(S_dash(:,i,:), lambda1 * alpha{i});
            node_time{i}(count) = toc(tStart_node);
        end
        %S = prox_l1(S_dash,lambda1, alpha{i});

        

        for i = 1:cliques_num
            S_l{i} = Make_mat(S, cliques{i});
            tStart_clique = tic;
            Y_l{i} = Y_l{i} + mu * (A_l{i} - L_l{i} - S_l{i});
            tEnd = toc(tStart_clique);
            clique_time{i}(count) = clique_time{i}(count) + tEnd;
        end

        
        for i = 1:cliques_num
            tStart_clique = tic;
            for j = 1:cliques_num

                if j<i
                    continue;
                end
                I = intersect(cliques{i},cliques{j},'stable');
                for k = 1:length(I)
                    col1 = get_node_index(cliques{i},I(k));
                    col2 = get_node_index(cliques{j},I(k));
                    y{i,j,k} = y{i,j,k} + mu * (L_l{i}(:,col1,:) - L_l{j}(:,col2,:));

                end
            end
            tEnd = toc(tStart_clique);
            clique_time{i}(count) = clique_time{i}(count) + tEnd;
        end
        
        for j = 1:node_num
            tStart_node = tic;
            %disp(alpha{j});
            %alpha{j} = alpha{j}/rho_dash;
            node_time{j}(count) = node_time{j}(count) + toc(tStart_node);
        end
        

        for i = 1:cliques_num
            tStart_clique = tic;
            %disp(beta{i});
            %beta{i} = beta{i}/rho_dash;
            clique_time{i}(count) = clique_time{i}(count) + toc(tStart_clique);
        end
        tStart_node = tic;
        mu = mu * rho;
        mu_dash = mu_dash * rho;
        Invmu = 1/mu;
        Invmu_dash = 1/mu_dash;
        tEnd_node = toc(tStart_node);

        for i = 1:node_num
            node_time{i}(count) = node_time{i}(count) + tEnd_node;
        end

        T(count) = toc;
        fprintf('Time:%f sec\n', T(count));

        for i = 1:cliques_num
            %L_l{i} = Make_mat(L, cliques{i});
            %S_l{i} = Make_mat(S, cliques{i});
            %N_l{i} = Make_mat(N, cliques{i});
            error = error + norm(A_l{i} - L_l{i} - S_l{i}, 'fro');
            fprintf('clique_error:%f\n',norm(A_l{i} - L_l{i} - S_l{i}, 'fro'));

        end

        fprintf('clique_error_sum:%f\n',error);
        error_data(count) = error;

        if error < tol
            break;
        end

        for i = 1:node_num
            K{i} = length(node_member{i});
            Li = zeros(size(L,1), 1, size(L,3));
            for j = 1:K{i}
                idx = node_member{i}(j);
                col = get_node_index(cliques{idx}, i);
                Li = Li + double(L_l{idx}(:, col, :));

            end
            L(:,i,:) = Li/K{i};
        end
        %{
        field_h = 600; % height of the field
        field_w = 800; % width of the field


        A_img = mat_to_img(A, field_h, field_w);
        L_img = mat_to_img(uint8(clip(L,0,255)), field_h, field_w);
        S_img = mat_to_img(uint8(clip(S,0,255)), field_h, field_w);
        %N_img = mat_to_img(uint8(clip(N,0,255)), field_h, field_w);

        for i = 1:n
            figure(i);
            title_str = sprintf('Result after %d iterations, lambda1:%f, lambda2:%f', count, lambda1, lambda2);
            sgtitle(title_str);
            subplot(1,3,1); imshow(A_img(:,:,:,i)); title('Original Image');
            subplot(1,3,2); imshow(L_img(:,:,:,i)); title('Low-Rank Image');
            subplot(1,3,3); imshow(S_img(:,:,:,i)); title('Sparse Image');
            %subplot(1,4,4); imshow(N_img(:,:,:,i)); title('Noise Image');
            drawnow;
        end
        %}

    end

    output.name = 'dis_prox_grad2';
    output.B = uint8(clip(L,0,255));
    output.E = uint8(clip(S,0,255));
    output.N = uint8(clip(N,0,255));
    output.iter = count;
    output.lambda1 = lambda1;
    output.lambda2 = lambda2;
    output.lambda0 = lambda0;
    output.error = error_data(1:count);
    output.time = T(1:count);
    output.cliques = cliques;
    output.node_time = node_time;
    output.clique_time = clique_time;

end