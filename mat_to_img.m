function output = mat_to_img(F_mat, field_h, field_w)
    %mat_to_img converts a 4D matrix back to images
    [~, N, img_c] = size(F_mat);
    F_img = uint8(zeros(field_h, field_w, img_c, N));
    for i = 1:N
        for j = 1:img_c
            F_img(:,:,j,i) = reshape(F_mat(:,i,j), field_h, field_w);
        end
    end
    output = F_img;
end