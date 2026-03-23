function cliques = maximalCliques(G)
    % Bron-Kerboschアルゴリズムによる極大クリーク列挙
    n = numnodes(G);
    adj = adjacency(G);
    R = [];
    P = 1:n;
    X = [];
    cliques = {};  % 初期化
    cliques = bronKerbosch(R, P, X, adj, cliques); % 修正: 出力を受け取る
end