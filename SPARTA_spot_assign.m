XYZ(max(find(XYZ(:,12)==stop))+1:end,:)=[]; XYZ(1:min(find(XYZ(:,12)==start))-1,:) = [];
XYZ(:,12) = XYZ(:,12)-start+1;
imgSize = [512, 512];  % Replace with your actual image dimensions
spotMatrix = XYZ;
nSpots = size(spotMatrix, 1);
spot_to_nucleus = zeros(nSpots, 1);  % Will hold the track index or 0

for i = 1:nSpots
    x = floor(spotMatrix(i, 1));
    y = floor(spotMatrix(i, 2));
    t = spotMatrix(i, 12);  % Frame number

    % Skip spots out of image bounds
    if x <= 0 || y <= 0 || x > imgSize(2) || y > imgSize(1)
        continue;
    end

    % Check all nuclei in frame t
    found = false;
    for j = 1:numel(tracks)
        k = find(tracks(j).frames == t);
        if isempty(k), continue; end

        

        mask_xy = tracks(j).MRB{k}; 

        if ismember([x y], mask_xy, 'rows')
            spot_to_nucleus(i) = j;
            found = true;
            break;
        else
            distances = pdist2([x y], mask_xy); 
            tolerance = 2;  % pixels
                if any(distances <= tolerance)
                    spot_to_nucleus(i) = j;
                    found = true;
                    break;
                end
        end
    end

end

spotMatrix_with_nucleus = [spotMatrix, spot_to_nucleus];
fprintf('Assigned %d of %d spots to nuclei.\n', ...
    sum(spot_to_nucleus > 0), nSpots);

nNuclei = numel(tracks);  
spots_per_nucleus = cell(nNuclei, 1); 

for i = 1:nNuclei
    % Get all rows (spots) assigned to nucleus i
    idx = spotMatrix_with_nucleus(:,17) == i;
    spots_per_nucleus{i} = spotMatrix_with_nucleus(idx, 1:16);
end
clearvars data7 im7 im data XYZ
 save(S, '-v7'); 
clearvars -except S
load(S, 'start', 'stop', 'spots_per_nucleus', 'tracks', 'ana', 'nc_end')