function output = img_to_mat(fields)
    %img_to_mat converts images to a 4D matrix
    [field_h, field_w,img_c,N] = size(fields);
    F_mat = uint8(zeros(field_h * field_w, N, img_c));
    %col = field_h * field_w, row = N, channel = img_c
    for i = 1:N
        for j = 1:img_c
            F_mat(:,i,j) = reshape(fields(:,:,j,i), field_h * field_w, 1);
        end
    end
    output = F_mat;
end