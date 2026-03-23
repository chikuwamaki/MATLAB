function output = MakeF(images, field_h, field_w)
    %MakeF creates a field of images
    [img_h, img_w, img_c, N] = size(images);
    field = uint8(zeros(field_h, field_w, img_c,N));
    for i = 1:N
        [img_h, img_w, img_c] = size(images(:,:,:,i));
        field(:,:,:,i) = padarray(images(:,:,:,i), [(field_h - img_h)/2.0, (field_w - img_w)/2.0], 0, 'both');
        
    end
    output = field;
end