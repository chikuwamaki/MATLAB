
%str = sprintf('Low-Rank');
str = sprintf('Sparse');


video_name = sprintf('%s_result.avi',str);
outputVideo = VideoWriter(video_name, 'Motion JPEG AVI');
%outputVideo = VideoWriter('Sparse_result.avi', 'Motion JPEG AVI');
outputVideo.FrameRate = 10;  % 1秒あたり10フレーム
open(outputVideo);

% ファイルを取得してソート
frame_name = sprintf('%s_image_result *.png',str);
%frame_name = sprintf('%s_image_result_*_bright.png', str);
imageFiles = dir(frame_name);
[~, idx] = sort({imageFiles.name});
imageFiles = imageFiles(idx);

% 画像を動画に書き込む
for i = 1:length(imageFiles)
    img = imread(imageFiles(i).name);
    writeVideo(outputVideo, img);
end

close(outputVideo);



%{
% 画像フォルダ
imgFolder = 'C:\Users\admin\Documents\実験結果\input';

% 読み込む画像の枚数
numFrames = 50;

% fps
fps = 10;

% 動画ファイル作成
outputVideo = VideoWriter('output.mp4', 'MPEG-4');
outputVideo.FrameRate = fps;
open(outputVideo);

for i = 1:numFrames
    % 連番ファイル名を生成 (例: img001.png)
    filename = sprintf('%08i.jpg',i+100);
    imgPath = fullfile(imgFolder, filename);
    
    % 画像読み込み
    img = imread(imgPath);
    
    % 動画に書き込み
    writeVideo(outputVideo, img);
end

close(outputVideo);
disp('動画を作成しました');

%}