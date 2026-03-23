function output = nuclear_norm(M)

    output = 0;

    for c = 1:size(M,3)
        [U, S, V] = svd(M(:,:,c), 'econ');  % 特異値ベクトル
        output = output + sum(S(:));  % 核ノルム
    end
end