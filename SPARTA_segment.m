function bw = SPARTA_segment(im)

    % Step 1: Adaptive Thresholding
    %T = adaptthresh(im, 0.5);  % Adjust sensitivity as needed
    %bw = imbinarize(im, T);
    bw = imbinarize(im);
    % Step 2: Edge Detection (LoG)
    %edges = edge(im, 'log', 0.01, 10);  % Adjust threshold and sigma

    % Step 3: Morphological Processing
    %bw = bw | edges;  % Combine binary mask and edges
    bw = imfill(bw, 'holes');  % Fill holes inside nuclei
    se = strel('disk', 5);  % Morphological smoothing
    bw = imopen(bw, se);  % Remove small noise
    bw = imdilate(bw, se);
    
    % % % 
    % % % % Step 4: Area Filtering (to remove artifacts)
    % % % min_size = 100;  % Adjust dynamically if needed
    % % % max_size = 5000;  % Adjust based on expected nucleus size
    % % % bw = bwareafilt(bw, [min_size, max_size]);
    % % % 
    % % % % Step 5: Active Contour Refinement
    % % % %bw = activecontour(im, bw, 50, 'Chan-Vese');  % 50 iterations for refinement
    % % % 
    % Step 6: Watershedding for separation
    D = bwdist(~bw);
    hmin_value = max(1, std(D(:)) * 0.1);  % Adaptive suppression of minima
    J = imhmin(-D, hmin_value);
    %J = imhmin(-D,1);
    L = watershed(J);
    L(~bw) = 0;  % Keep only regions within the original mask

    % Convert to logical mask
    bw = L > 0;

    bw = imclearborder(bw); 

    end