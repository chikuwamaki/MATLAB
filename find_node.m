function output = find_node(cliques)
    % cliques: cell array of cliques (each clique is a vector of node indices)
    % output: cell array where each cell contains the list of cliques that include the node
    %output{node_name}[clique_name in this node]
    if isempty(cliques)
        output = {};
        return;
    end

    max_node = max(cellfun(@max, cliques));
    cliques_num = length(cliques);

    output = cell(max_node,1);
    
    for i = 1:cliques_num
        %disp(['Clique ', num2str(i), ': ', num2str(cliques{i})]);
        
        for j = 1:length(cliques{i})
            node = cliques{i}(j);
            disp(['Node ', num2str(node), ' is in clique ', num2str(i)]);
            output{node} = [output{node}, i];
        end
    end
end