clear;
close all;

N = 5; % number of images
field_h =2000; % height of the field
field_w = 2000; % width of the field
MAX_PIX = 255; % maximum pixel value
MIN_PIX = 0; % minimum pixel value
MAX_CLORD = 10; % maximum number of iterations
mid = floor(N/2) + 1;


name = 'toy_bg_';
filename = sprintf('%s1.png',name);
img = imread(filename); %% load image file

[img_h, img_w, img_c] = size(img);

images = uint8(zeros(img_h, img_w, img_c, N));
field = uint8(zeros(field_h, field_w, img_c, N));
F_img = uint8(zeros(field_h, field_w, img_c, N));

F_mat = uint8(zeros(field_h * field_w, N, img_c));
Back = uint8(zeros(field_h * field_w, N, img_c));
Front = uint8(zeros(field_h * field_w, N, img_c));


for i = 1:N
    filename = sprintf('%s%d.png',name,i);
    img = imread(filename);
    [img_h, img_w, img_c] = size(img);
    images(:, :, :, i) = img;
end

field = MakeF(images, field_h, field_w);
tform = match(images, img_h, img_w, 50);

for i = 1:N
    figure(i);
    F_img(:,:,:,i) = imwarp(field(:,:,:,i),tform{i},'OutputView',imref2d(size(field(:,:,:,1))));
    imshow(F_img(:,:,:,i));
end

F_mat = img_to_mat(F_img);
[tform_b, tform_b_Inv] = MakeT(F_img, F_img(:,:,:,mid), field_h, field_w, []);

Fb = TP(F_mat, field_h, field_w, tform_b);

bg_ini = zeros(size(Fb,1), img_c);

for i = 1:size(Fb,1)
    for j = 1:img_c
        bg_ini(i,j) = min(Fb(i,:,j));
    end
end

for i = 1:N
    Back(:,i,:) = bg_ini(:, :);
end

Back_dash = TP(Back, field_h, field_w, tform_b_Inv);

Front_dash = minus_mat(F_mat,Back_dash);

Front_dash_img = mat_to_img(Front_dash, field_h, field_w);

[tform_r, tform_r_Inv] = MakeT(Front_dash_img, Front_dash_img(:,:,:,mid), field_h, field_w, tform_b);

Fr = TP(Front_dash, field_h, field_w, tform_r_Inv);

fr_ini = zeros(size(Fr,1), img_c);

for i = 1:size(Fr,1)
    for j = 1:img_c
        fr_ini(i,j) = max(Fr(i,:,j));
    end
end

for i = 1:N
    Front(:,i,:) = fr_ini(:, :);
end




count = 0;

while count < MAX_CLORD
    count = count + 1;
    disp(['CLORD_Iteration: ', num2str(count)]);
    
    Fb = minus_mat(TP(F_mat, field_h, field_w, tform_b), TP(TP(Front, field_h, field_w, tform_r_Inv), field_h, field_w, tform_b));
    output = optimize_new(Fb);
    Back = output.B;
    Eb = output.E;

    Front_dash = minus_mat(Front_dash, TP(Back, field_h, field_w, tform_b_Inv));
    Front_dash_img = mat_to_img(Front_dash, field_h, field_w);
    [tform_r, tform_r_Inv] = MakeT(Front_dash_img, Front_dash_img(:,:,:,mid), field_h, field_w, tform_b);

    Fr = minus_mat(TP(F_mat, field_h, field_w, tform_r), TP(TP(Back, field_h, field_w, tform_b_Inv), field_h, field_w, tform_r));
    output = optimize_new(Fr);
    Front = output.B;
    Ef = output.E;

    Back_dash = minus_mat(F_mat, TP(Front, field_h, field_w, tform_r_Inv));
    Back_dash_img = mat_to_img(Back_dash, field_h, field_w);
    [tform_b, tform_b_Inv] = MakeT(Back_dash_img, Back_dash_img(:,:,:,mid), field_h, field_w, tform_r);
    
end

Back_img = mat_to_img(Back, field_h, field_w);
Front_img = mat_to_img(Front, field_h, field_w);
Eb_img = mat_to_img(Eb, field_h, field_w);
Ef_img = mat_to_img(Ef, field_h, field_w);
for i = 1:N
    figure(i+N);
    title_str = sprintf('Result after %d iterations', count);
    sgtitle(title_str);
    subplot(2,2,1); imshow(F_img(:,:,:,i)); title('Original Image');
    subplot(2,2,2); imshow(Back_img(:,:,:,i)); title('Low-Rank Background Image');
    subplot(2,2,3); imshow(Front_img(:,:,:,i)); title('Low-Rank Foreground Image');
    subplot(2,2,4); imshow(Ef_img(:,:,:,i)); title('Sparse Background Image');
    subplot(2,2,5); imshow(Eb_img(:,:,:,i)); title('Sparse Front Image');
end