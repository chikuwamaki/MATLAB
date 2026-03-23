function output = minus_mat(mat1,mat2)
    output = uint8(clip(double(mat1) - double(mat2), 0, 255));
end