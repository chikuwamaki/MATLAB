function output = view_mat(F_mat,field_h, field_w)
    F_img = mat_to_img(F_mat, field_h, field_w);
    for i = 1:size(F_mat,2)
        figure(i);
        imshow(F_img(:,:,:,i));
    end
end
