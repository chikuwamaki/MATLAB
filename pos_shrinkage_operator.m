function out = pos_shrinkage_operator(X, tau)
    out = max(abs(X) - tau, 0);
end