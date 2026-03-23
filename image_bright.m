


str = sprintf('Sparse');

for i = 1:50
    % 元画像のファイル名
    image_name = sprintf('%s_image_result %d.png', str, i);

    % 画像読み込み
    img = imread(image_name);

    % 明るさ +100（uint8 のまま処理）
    img_bright = 2 * img; 
    img_bright(img_bright > 255) = 255;   % 255 を超えたらクリップ

    % 出力ファイル名
    out_name = sprintf('%s_image_result_%d_bright.png', str, i);

    % 保存
    imwrite(img_bright, out_name);
end