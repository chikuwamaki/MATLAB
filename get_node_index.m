function output = get_node_index(clique, node)
    % clique: a array of clique (each clique is a vector of node indices)
    % output: index of nodes in this clique
    if isempty(clique)
        output = {};
        return;
    end
    cliques_num = length(clique);

    for i = 1:cliques_num
        if clique(i) == node
            output = i;
            return;
        end
    end
    output = -1; % not found
end