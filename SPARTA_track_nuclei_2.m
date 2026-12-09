% for i=2:3099
% data.centers{i,1} = data.centers{1,1};
% data.nuc_coord{i,1} = data.nuc_coord{1,1};
% data.BMsk{i,1} = data.BMsk{1,1};
% data.BMfit{i,1} = data.BMfit{1,1};
% data.BMfres{i,1} = data.BMfres{1406,1};
% data.CellInta{i,1} = data.CellInta{1,1};
% end
S = 'mv4_14_nf.mat';
im = im4; data = data4;
% === LOAD DATA ===
centers = data.centers;
happy = 0;
pixel_size_um = data.pixel_length(1);   % <-- SET THIS to your microscope calibration
dist_thresh_um = 25;
dist_thresh_px = dist_thresh_um / pixel_size_um;

% Plot number of detections per frame
% for i = 1:length(centers)
%    A=[];
%     for j = 1:1: size(data.BMfres{i},1)
%         A(j)= data.BMfres{i}{j,1}(1)./data.BMfres{i}{j,1}(2);
%     end
%     plot(i,mean(A(j)),'-o'); hold on;
% end
% title('Number of Detected Nuclei per Frame');
% xlabel('Frame'); ylabel('Count');

% Select start/stop frame range
disp('Record Anaphase:');
ana = input('anaphase = ');
nc_end = input('nc_end = ');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
gas_det = input('gastrulation_frame = ');
while happy ==0
img = im.raw_image(:,:,1,gas_det);   % Load image
imshow(img, []);
h = drawline;   % Interactively draw line with mouse
pos = h.Position;   % Get endpoints [x1 y1; x2 y2]
nSamples = 2000;
[fur_x, fur_y, c] = improfile(img, pos(:,1), pos(:,2), nSamples);

disp('happy with line')
happy = input('1 or 0 :' );
if happy == 1
break;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

disp('Select the start and end of nuclear cycle:');
start = input('start = ');
stop = input('stop = ');

% Trim data to selected range
centers = centers(start:stop);
maskPx = data.BMsk(start:stop);
maskFit = data.BMfit(start:stop);
maskRes = data.BMfres(start:stop);
Int = data.CellInta(start:stop);
MRB = data.nuc_coord(start:stop);

% === PARAMETERS ===
max_dist = 20;            % Max distance allowed between detections
max_frame_skip = 20;       % Max allowed gap (frame skipping)
num_frames = length(centers);

% === INITIALIZE TRACKS from first frame ===
tracks = struct('positions', {}, 'frames', {}, 'last_frame', {}, ...
                'Int', {}, 'maskPx', {}, 'maskFit', {}, 'maskRes', {}, 'MRB', {});
for i = 1:size(centers{1}, 1)
    tracks(i).positions = centers{1}(i, :);
    tracks(i).frames = 1;
    tracks(i).Int = Int{1}(i);
    tracks(i).maskPx = maskPx{1}(i);
    tracks(i).maskFit = maskFit{1}(i);
    tracks(i).maskRes = maskRes{1}(i);
    tracks(i).MRB = MRB{1}(i);
    tracks(i).last_frame = 1;
end

% === MAIN TRACKING LOOP ===
for t = 2:num_frames
    curr_centers = centers{t};
    curr_Int = Int{t};
    curr_maskPx = maskPx{t};
    curr_maskFit = maskFit{t};
    curr_maskRes = maskRes{t};
    curr_MRB = MRB{t};
    % Gather candidate tracks from previous max_frame_skip frames
    candidate_idx = find([tracks.last_frame] >= t - max_frame_skip);
    if isempty(candidate_idx)
        D = [];
    else
        prev_centers = arrayfun(@(i) tracks(i).positions(end,:), candidate_idx, 'UniformOutput', false);
        prev_centers = cat(1, prev_centers{:});
        D = pdist2(prev_centers, curr_centers);
    end

    % Match detections to candidate tracks
    [assigned_rows, assigned_cols] = assignDetectionsToTracks(D, max_dist);
    matched_curr = false(size(curr_centers,1),1);

    % Update matched tracks
    for i = 1:length(assigned_rows)
        track_id = candidate_idx(assigned_rows(i));
        det_id = assigned_cols(i);
        tracks(track_id).positions(end+1,:) = curr_centers(det_id,:);
        tracks(track_id).frames(end+1) = t;
        tracks(track_id).Int(end+1) = curr_Int(det_id);
        tracks(track_id).maskPx(end+1) = curr_maskPx(det_id);
        tracks(track_id).maskFit(end+1) = curr_maskFit(det_id);
        tracks(track_id).maskRes(end+1) = curr_maskRes(det_id);
        tracks(track_id).MRB(end+1) = curr_MRB(det_id);
        tracks(track_id).last_frame = t;
        matched_curr(det_id) = true;
    end

    % Start new tracks for unmatched detections
    unmatched = find(~matched_curr);
    for i = 1:length(unmatched)
        idx = unmatched(i);
        new_idx = length(tracks) + 1;
        tracks(new_idx).positions = curr_centers(idx, :);
        tracks(new_idx).frames = t;
        tracks(new_idx).Int = curr_Int(idx);
        tracks(new_idx).maskPx = curr_maskPx(idx);
        tracks(new_idx).maskFit = curr_maskFit(idx);
        tracks(new_idx).maskRes = curr_maskRes(idx);
        tracks(new_idx).MRB = curr_MRB(idx);
        tracks(new_idx).last_frame = t;
    end
end
% === REMOVE SHORT TRACKS ===
min_track_length = stop-start+1;  % <-- Set your minimum required frames here
track_lengths = arrayfun(@(t) length(t.frames), tracks);
tracks = tracks(track_lengths >= min_track_length);
fprintf('Retained %d tracks (out of %d) with ≥ %d frames.\n', ...
    numel(tracks), numel(track_lengths), min_track_length);

% === REMOVE OVERLAPPING FINAL LOCATIONS ===
overlap_dist = 1;  % Max distance to consider tracks overlapping
to_remove = false(1, numel(tracks));

for i = 1:numel(tracks)
    if to_remove(i), continue; end
    pos_i = tracks(i).positions(end,:);

    for j = i+1:numel(tracks)
        if to_remove(j), continue; end
        pos_j = tracks(j).positions(end,:);

        dist = norm(pos_i - pos_j);
        if dist < overlap_dist
            % Keep the longer track
            if length(tracks(i).frames) >= length(tracks(j).frames)
                to_remove(j) = true;
            else
                to_remove(i) = true;
                break;  % i is being removed, skip checking further
            end
        end
    end
end

tracks = tracks(~to_remove);
fprintf('Removed %d overlapping tracks based on final positions.\n', sum(to_remove));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
to_keep = true(1, numel(tracks));

for i = 1:numel(tracks)

    % === LAST FRAME POSITION ===
    posTrack = tracks(i).positions;
    nucleus_xy = posTrack(end,:);   % [x y]

    % Compute distance to every point on line
    D = sqrt( (fur_x(:,1) - nucleus_xy(1)).^2 + ...
              (fur_y(:,1) - nucleus_xy(2)).^2 );

    minDist = min(D);
    tracks(i).dist = minDist;
    if minDist > dist_thresh_px
        to_keep(i) = false;
    end
end

fprintf('Removed %d nuclei beyond %.1f µm from line.\n', ...
        sum(~to_keep), dist_thresh_um);

tracks = tracks(to_keep);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% === PLOT RESULTS ===
figure; hold on;
colors = lines(length(tracks));
for i = 1:length(tracks)
    pos = tracks(i).positions;
    plot(pos(:,1), pos(:,2), '-o', ...
        'Color', colors(mod(i-1, size(colors,1))+1,:), ...
        'DisplayName', sprintf('Track %d', i));

    % Label with track number at final position
    text(pos(end,1), pos(end,2), sprintf('%d', i), ...
        'Color', 'k', 'FontSize', 10, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
    % for jj =1:1:min_track_length
         mask_xy = tracks(i).maskPx{end};
    %         hold on;
            plot(mask_xy(:,2), mask_xy(:,1), '.', 'Color', colors(mod(i-1, size(colors,1))+1,:), 'MarkerSize', 1);
    % end
end
xlabel('X'); ylabel('Y'); title('Nucleus Tracks with IDs');
legend off;
hold on; plot(fur_x, fur_y,'k-')

% === HELPER FUNCTION: Assignment with distance threshold ===
function [rowIdx, colIdx] = assignDetectionsToTracks(D, maxDist)
    rowIdx = [];
    colIdx = [];
    [m, n] = size(D);
    used_rows = false(m,1);
    used_cols = false(n,1);

    while true
        D_masked = D;
        D_masked(used_rows,:) = inf;
        D_masked(:,used_cols) = inf;
        [minVal, idx] = min(D_masked(:));
        if isinf(minVal) || minVal > maxDist
            break;
        end
        [r, c] = ind2sub(size(D), idx);
        rowIdx(end+1) = r;
        colIdx(end+1) = c;
        used_rows(r) = true;
        used_cols(c) = true;
    end
end
