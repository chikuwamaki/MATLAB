function cliques = bronKerbosch(R, P, X, adj, cliques)
    if isempty(P) && isempty(X)
        cliques{end+1} = R; % 極大クリークを追加
        return;
    end

    % コピーしてループ（MATLABの for ループ中に要素削除は危険）
    P_copy = P;
    for i = 1:length(P_copy)
        v = P_copy(i);

        % 再帰呼び出し
        Nv = find(adj(v, :));
        cliques = bronKerbosch([R, v], intersect(P, Nv), ...
                               intersect(X, Nv), adj, cliques);

        % P から v を削除し、X に追加
        P(P == v) = [];
        X = [X, v];
    end
end