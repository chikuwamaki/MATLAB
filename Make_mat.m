function output = Make_mat(F_mat, clique)
    % F_mat: input data matrix (each column is a data point)
    % clique: cell array of cliques (each clique is a vector of node indices)
    % output: cell array where each cell contains the list of cliques that include the node
    if isempty(clique)
        output = {};
        return;
    end
    clique_num = length(clique);
    f_mat = zeros(size(F_mat,1), clique_num, size(F_mat,3));
    for i = 1:clique_num
        f_mat(:,i,:) = F_mat(:,clique(i),:);
    end

    output = f_mat;
end