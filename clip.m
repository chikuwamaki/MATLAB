function out = clip(A, low, high)
    out = min(max(A, low), high);
end