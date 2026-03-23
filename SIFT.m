function output = SIFT(field,img_h,img_w,PointNum)
    %field use SIFT to find keypoints and descriptors
    [field_h, field_w, img_c, N] = size(field);
    keypoints = cell(N,1);
    descriptors = cell(N,1);
    for i = 1:N
        grayImage = rgb2gray(field(:,:,:,i));
        points = detectSIFTFeatures(grayImage);
        [features, valid_points] = extractFeatures(grayImage, points);
        keypoints{i} = valid_points;
        descriptors{i} = features;

        figure(i);
        imshow(field(:,:,:,i)); hold on;
        plot(valid_points.selectStrongest(PointNum),'showOrientation',true);
    end
end