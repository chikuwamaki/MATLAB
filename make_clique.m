function cliques = make_clique(n, M)
    A = zeros(n);
    for i = 1:M-1
        for j = 1:n
            if j + i <= n
                A(j,j+i) = 1;
            end
        end
    end
    A = double((A + A') > 0);
    fprintf('作成された極大クリークのサイズ: %d\n', M);
    G = graph(A);
    cliques = maximalCliques(G);
    disp('極大クリーク:');
    for i = 1:length(cliques)
        disp(cliques{i});
    end
end