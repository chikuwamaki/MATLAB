function output = img_to_vec(field)
    [field_h, field_w, img_c] = size(field);
    F_vec = uint8(zeros(field_h * field_w, img_c));
    for i = 1:img_c
        F_vec(:,i) = reshape(field(:,:,i), field_h * field_w, 1);
    end
    output = F_vec;
end