function output = TP(F_mat, field_h, field_w, tform)
    [P, N, img_c] = size(F_mat);
    warp_img  = uint8(zeros(field_h, field_w, img_c, N));

    F_img = mat_to_img(F_mat,field_h, field_w);
    T = tform(:);
    for i = 1:N
        
        warp_img(:,:,:,i) = imwarp(F_img(:,:,:,i),T{i},'OutputView',imref2d(size(F_img(:,:,:,1))));
    end
    output = img_to_mat(warp_img);
end