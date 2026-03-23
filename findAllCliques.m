function cliques = findAllCliques(G)
% findAllCliques
% G : graph クラス（無向グラフ）
% cliques : サイズ >= 2 のクリークのみ

    n = numnodes(G);
    adj = full(adjacency(G));
    cliques = {};

    R = [];
    P = 1:n;
    X = [];

    bronKerboschAll(R, P, X);

    %------------------------
    function bronKerboschAll(R, P, X)

        % ★ サイズ1のクリークを除外
        if numel(R) >= 2
            cliques{end+1} = R; %#ok<AGROW>
        end

        Pcopy = P;
        for v = Pcopy
            Nv = find(adj(v,:) == 1);

            bronKerboschAll( ...
                [R v], ...
                intersect(P, Nv), ...
                intersect(X, Nv));

            P(P == v) = [];
            X = [X v];
        end
    end
end
