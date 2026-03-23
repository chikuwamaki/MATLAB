function output = match(field,img_h,img_w,PointNum)
    %field use SIFT to find keypoints and descriptors
    [field_h, field_w, img_c, N] = size(field);
    out = cell(N,1);

    %middle image as reference
    mid = floor(N/2) + 1;
    field0 = field(:,:,:,mid);
    grayImage = rgb2gray(field0);

    %middle image SUFT
    points = detectSIFTFeatures(grayImage);
    [features, valid_points] = extractFeatures(grayImage, points);
    sift0_kp = valid_points;
    sift0_des = features;

    %middle image SURF
    points = detectSURFFeatures(grayImage);
    [features, valid_points] = extractFeatures(grayImage, points);
    surf0_kp = valid_points;
    surf0_des = features;

    %image matching

    sift_kp = cell(N,1);
    sift_des = cell(N,1);
    surf_kp = cell(N,1);
    surf_des = cell(N,1);
    sift_knnmatch = cell(N,1);
    surf_knnmatch = cell(N,1);
    tform = cell(N,1);
    
    for i = 1:N
        grayImage = rgb2gray(field(:,:,:,i));
        
        points = detectSIFTFeatures(grayImage);
        [features, valid_points] = extractFeatures(grayImage, points);
        sift_kp{i} = valid_points;
        sift_des{i} = features;

        points = detectSURFFeatures(grayImage);
        [features, valid_points] = extractFeatures(grayImage, points);
        surf_kp{i} = valid_points;
        surf_des{i} = features;

        sift_knnmatch{i} = matchFeatures(sift0_des, sift_des{i}, 'MatchThreshold', 100, 'MaxRatio', 0.6);
        surf_knnmatch{i} = matchFeatures(surf0_des, surf_des{i}, 'MatchThreshold', 100, 'MaxRatio', 0.6);

        mpt0_sift = sift0_kp(sift_knnmatch{i}(:,1));
        mpt1_sift = sift_kp{i}(sift_knnmatch{i}(:,2));

        mpt0_surf = surf0_kp(surf_knnmatch{i}(:,1));
        mpt1_surf = surf_kp{i}(surf_knnmatch{i}(:,2));

        mpt0 = [mpt0_sift.Location; mpt0_surf.Location];
        mpt1 = [mpt1_sift.Location; mpt1_surf.Location];
        

        if i == mid || size(mpt0,1) < 4
            tform{i} = affine2d(eye(3));
            out{i} = tform{i};
            continue;
        end
        [tform{i},inlierIdx] = estgeotform2d(mpt1,mpt0,"projective","MaxNumTrials",5000,"Confidence",99,"MaxDistance",10);

        good_mpt0 = mpt0(inlierIdx,:);
        good_mpt1 = mpt1(inlierIdx,:);

        if size(good_mpt0,1) < 4
            warning('Not enough matched points');
        else
            figure(i);
            showMatchedFeatures(field(:,:,:,i), field0, good_mpt1, good_mpt0, 'montage');
            title(sprintf('SIFT + SURF Matches: Image %d', i));
        end

        out{i} = tform {i};
    end
    output = out;
    




end