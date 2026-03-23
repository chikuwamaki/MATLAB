clear
close all;

tStart = tic;

n = 50; % number of images
field_h = 600; % height of the field
field_w = 800; % width of the field

%img = imread('moving_1.png'); %% load image file
%img = imread('example_1.jpg'); %% load image file
img = imread('00000001.jpg');
[img_h, img_w, img_c] = size(img); % image size input

images = uint8(zeros(img_h, img_w, img_c, n));
%fields = uint8(zeros(field_h, field_w, img_c, n));

for i = 1:n
    %filename = sprintf('moving_%d.png',i);
    %filename = sprintf('example_%d.jpg',i);
    filename = sprintf('%08i.jpg',i+100);
    img = imread(filename);
    [img_h, img_w, img_c] = size(img);
    disp(size(img));
    images(:, :, :, i) = img;
end

fields = MakeF(images, field_h, field_w); %make field of images
F_mat = img_to_mat(fields);

%{
a = [0,1,1,1,0,0,1,0,0,0;
     1,0,1,1,0,0,0,1,0,0;
     1,1,0,1,0,1,0,1,0,0;
     1,1,1,0,1,1,1,1,1,1;
     0,0,0,1,0,1,0,1,0,0;
     0,0,1,1,1,0,1,1,1,1;
     1,0,0,1,0,1,0,0,1,1;
     0,1,1,1,1,1,0,0,0,0;
     0,0,0,1,0,1,1,0,0,1;
     0,0,0,1,0,1,1,0,1,0];
%}

%{
a = [0,1,1,1,1,0,0,0,0,0;
     1,0,1,1,1,1,0,0,0,0;
     1,1,0,1,1,1,1,0,0,0;
     1,1,1,0,1,1,1,1,0,0;
     1,1,1,1,0,1,1,1,1,0;
     0,1,1,1,1,0,1,1,1,1;
     0,0,1,1,1,1,0,1,1,1;
     0,0,0,1,1,1,1,0,1,1;
     0,0,0,0,1,1,1,1,0,1;
     0,0,0,0,0,1,1,1,1,0];
%}

a = ones(n) - eye(n);

G = graph(a);

%cliques = maximalCliques(G);

cliques = cell(1,1);
for i = 1:n
    cliques{1} = [cliques{1},i];
end

disp('極大クリーク:');
for i = 1:length(cliques)
    disp(cliques{i});
end

cliques_num = length(cliques);

output = distributed_optimize(F_mat, G);
B = output.B;
E = output.E;
N = output.N;
lambda1 = output.lambda1;
lambda2 = output.lambda2;
lambda0 = output.lambda0;
iter = output.iter;
error = output.error;
value = output.value;
nuclear_value = output.nuclear_value;
l1_value = output.l1_value;
time = output.time;
node_time = output.node_time;
clique_time = output.clique_time;

fprintf('Number of iterations: %d\n', iter);

B_img = mat_to_img(B, field_h, field_w);
E_img = mat_to_img(E, field_h, field_w);

method_name = output.name;

tEnd = toc(tStart);

file_data = sprintf('%s_data.mat', method_name);
save(file_data,'error','value','nuclear_value','l1_value','iter','method_name','lambda0','lambda1','lambda2','tEnd','time','node_time','clique_time');

fprintf('updating images...\n');

for i = 1:n
    figure(i);
    title_str = sprintf('Result after %d iterations, lambda1:%d, lambda2:%d, lambda0:%d', iter, lambda1, lambda2, lambda0);
    sgtitle(title_str);
    subplot(1,3,1); imshow(images(:,:,:,i)); title('Original Image');
    subplot(1,3,2); imshow(B_img(:,:,:,i)); title('Low-Rank Image');
    subplot(1,3,3); imshow(E_img(:,:,:,i)); title('Sparse Image');
    image_name = sprintf('Low-Rank_image_result %d.png',i);
    imwrite(B_img(:,:,:,i),image_name);
    image_name = sprintf('Sparse_image_result %d.png',i);
    imwrite(E_img(:,:,:,i),image_name);
end

figure(n+1);
plot(error(1:iter),'-','Color','g');


fprintf('simulation end\n')
