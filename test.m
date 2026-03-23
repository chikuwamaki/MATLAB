function output = test(n, M)
n = 50;
M = 5;  % 10 nodes なので M=12 のクリークは不可能 → M-1=11 も不可能 → fallback で K=10

[A, K] = make_clique(n, M);

fprintf('作成された極大クリークのサイズ: %d\n', K);
spy(A);

G = graph(A);
cliques = maximalCliques(G);
disp('極大クリーク:');
for i = 1:length(cliques)
    disp(cliques{i});
end

output.A = A;
output.K = K;
end