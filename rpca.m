clear
close all
tStart = tic;

N = 50; % number of images
field_h = 600; % height of the field
field_w = 800; % width of the field

%img = imread('moving_1.png'); %% load image file
img = imread('00000001.jpg');
%img = imread('example_1.jpg');
%imageViewer(img);
[img_h, img_w, img_c] = size(img);

%test
%field_h = img_h;
%field_w = img_w;

images = uint8(zeros(img_h, img_w, img_c, N));
field = uint8(zeros(field_h, field_w, img_c, N));
F_img = uint8(zeros(field_h, field_w, img_c, N));

F_mat = uint8(zeros(field_h * field_w, N, img_c));

for i = 1:N
    filename = sprintf('%08i.jpg',i+100);
    %filename = sprintf('moving_%d.png',i);
    %filename = sprintf('example_%d.jpg',i);
    img = imread(filename);
    [img_h, img_w, img_c] = size(img);
    disp(size(img));
    images(:, :, :, i) = img;
    %imageViewer(images(:, :, :, i));
end


field = MakeF(images, field_h, field_w); %make field of images
%SIFT(field, img_h, img_w, 20);
%tform = match(images, img_h, img_w, 50);


%for i = 1:N
%   %figure(i);
%    F_img(:,:,:,i) = imwarp(field(:,:,:,i),tform{i},'OutputView',imref2d(size(field(:,:,:,1))));
%    imshow(F_img(:,:,:,i));
%end

F_img = field; %testing without alignment

F_mat = img_to_mat(F_img);
disp(size(F_mat));

%output = optimize(F_mat);
output = optimize_new(F_mat);
B = output.B;
E = output.E;
iter = output.iter;
fprintf('Number of iterations: %d\n', iter);
lambda1 = output.lambda1;
lambda2 = output.lambda2;
lambda0 = output.lambda0;
method_name = output.name;
error = output.error;
value = output.value;
nuclear_value = output.nuclear_value;
l1_value = output.l1_value;
time = output.time;


tEnd = toc(tStart);

file_data = sprintf('%s_data.mat', method_name);
save(file_data,'error','value','nuclear_value','l1_value','iter','method_name','lambda0','lambda1','lambda2','tEnd','time');

B_img = mat_to_img(B, field_h, field_w);
E_img = mat_to_img(E, field_h, field_w);
for i = 1:N
    figure(i+N);
    title_str = sprintf('Result after %d iterations, lambda1:%d, lambda2:%d', iter, lambda1, lambda2);
    sgtitle(title_str);
    subplot(1,3,1); imshow(F_img(:,:,:,i)); title('Original Image');
    subplot(1,3,2); imshow(B_img(:,:,:,i)); title('Low-Rank Image');
    subplot(1,3,3); imshow(E_img(:,:,:,i)); title('Sparse Image');
    image_name = sprintf('Low-Rank_image_result %d.png',i);
    imwrite(B_img(:,:,:,i),image_name);
    image_name = sprintf('Sparse_image_result %d.png',i);
    imwrite(E_img(:,:,:,i),image_name);
end


%SURF(field, img_h, img_w, 20);
%for i = 1:N
%    imageViewer(field(:,:,:,i));
%end

