function output = prox_l1(S_dash, alpha)
    %S = zeros(size(L_l_dash));
    S = shrinkage_operator(S_dash, alpha);

    output = S;
end