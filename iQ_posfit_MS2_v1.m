function [ DFT,DFT_dr,DFT_drave,XYZ] = iQ_posfit_MS2_v1(im,ch,threshold,mask_sz,data,Z_cal_curve,showfit ) 
warning off
% 

%% Top of the routine
%% load the mv file
tic
for i = 1:size(im.raw_image,4)
imgStack(:,:,:,i) = im.raw_image(:,:,:,i,ch);
end
toc
TotalFrame = size(im.raw_image,4);
% TotalFrame = 300-330;
IM_info = data.pixel_length;
%%  loop through the mv and do 2D Gaussian fittings for spots
DFT = cell(TotalFrame,1);
DFT_dr = cell(TotalFrame,1);
DFT_drave = cell(TotalFrame,1);
XYZ = cell(TotalFrame,1);
BKinfo = cell(TotalFrame,1);
MRG = [];
for i = 1: TotalFrame 
% for i = 300: 330
    %% prepare the MRG
    MRB = im.mask(:,:,:,i);
    % get the coordinate of every point of the mask grid
    [rMRG, cMRG] = find(MRB>0);
    MRG = [cMRG rMRG];

    im1 = (imgStack(:,:,:,i));  % load frames 2nd channel
    [im_bk,peak_fnd,~,bkinfo]=iQ_pkfnd(im1,threshold,mask_sz);   % find out the local maximum position in the current frame
    BKinfo{i,1} = bkinfo;
    
    %======================================================================
    % get the drift correction infomation w/ gold nps
    %----------------------------------------------------------------------
    if nargin < 10; % no drift correction excution
        DFT = [];
        DFT_dr = [];
        DFT_drave = [0 0 0 0 0];
        DftSptDrAve = [0 0 0 0 0];
    else % with drift correction excution
        if ~isempty(peak_fnd)
            DftSpt = cell2mat(iQ_nearestPoints(refcoor,peak_fnd));
        else
            if i == 1
                DftSpt = round(refcoor);
            end
        end
        
        if ~isempty(Z_cal_curve); % 3D case
            DftSptCoor = iQ_Gaussian2DFit( DftSpt,im_bk,mask_sz,i,IM_info,Z_cal_curve )';
        else % 2D case
            DftSptCoor = iQ_Gaussian2DFit( DftSpt,im_bk,mask_sz,i,IM_info)';
        end
        if i == 1
       
            DftsptCoor1 = DftSptCoor;
        end
        
        DftSptDr = cellfun(@(x,y) x(1,1:5)-y(1,1:5),DftSptCoor,DftsptCoor1,'uni',false);
        DftSptDrAve = mean(cell2mat(DftSptDr'),1);
        % if the drift is larger than 3 pixel, probably the marker is not
        % good, the fitting give incorrect values, if this happens, the
        % drift correction will be deactived for this particular frame.
        if DftSptDrAve(1) > 3||DftSptDrAve(2) > 3
            DftSptDr = DFT_dr{i-1,1};
            DftSptDrAve = DFT_drave{i-1,1};
        end
        DFT{i,1} = DftSptCoor;
        DFT_dr{i,1} = DftSptDr;
        DFT_drave{i,1} = DftSptDrAve;
        
    end
    
    %======================================================================
    % get the spot fitting results
    %----------------------------------------------------------------------
    if ~isempty(peak_fnd)
        % since MRG is determined by the first frame, any peaks found
        % in the following frames need to drift corrected first then be judged
        % the peak is keeped/discarded(inside/outside the mask).
        DFTxy = round(DftSptDrAve(ones(size(peak_fnd,1),1),:)); % this makes drift vector a matrix that has the same dimension as peak_fnd.
        DFTxy = DFTxy(:,1:2);
        peak_fnddc = peak_fnd-DFTxy; % drift correct the peak first
        
        tol = 3;
        distances = pdist2(peak_fnddc, MRG);
        idx = any(distances <= tol, 2);
        IntSpt = peak_fnddc(idx, :);

        %IntSpt = intersect(peak_fnddc,MRG,'rows'); % pick up only those peaks are inside the cell.
        DFTxy = DFTxy(1:size(IntSpt,1),:);
        IntSpt = IntSpt+DFTxy; % get back to the original peak position to start the fitting
    else
        IntSpt=[];
    end
    if isempty(IntSpt)
        XYZ{i,1}=[0 0 0 0 0 0 0 0 0 0 0 i 0 0 0 0 ];
        display(['Frame no. ',int2str(i),'   Sptos fitted: ',' nothing inside the cell'])
    else
        if ~isempty(Z_cal_curve);
            IntSptCoor = iQ_Gaussian2DFit( IntSpt,im_bk,mask_sz,i,IM_info,Z_cal_curve );   % 3D Gaussian fit all spots inside the cell
        else
            IntSptCoor = iQ_Gaussian2DFit( IntSpt,im_bk,mask_sz,i,IM_info);
        end
        IntSptCoor = cell2mat(IntSptCoor);
        IntSptCoor(:,1:5) = IntSptCoor(:,1:5)-DftSptDrAve(ones(size(IntSptCoor(:,1:5),1),1),:);
        XYZ{i,1} = IntSptCoor;
        display(['Frame no. ',int2str(i),'   Sptos fitted: ',int2str(size(IntSpt,1)), '  spots'])
    end
    %======================================================================
    % indicate the fitted spots with white box
    %----------------------------------------------------------------------
    % if showfit == 1
    %     for ii = 1:size(XYZ{i,1},1)
    %         curr_x = round(XYZ{i,1}(ii,1));
    %         curr_y = round(XYZ{i,1}(ii,2));
    %         if curr_x <= 4
    %             curr_x = 5;
    %         elseif curr_x > size(im1,2)-4
    %             curr_x = size(im1,2);
    %         end
    % 
    %         if curr_y <= 4
    %             curr_y = 5;
    %         elseif curr_y > size(im1,1)-4
    %             curr_y = size(im1,1);
    %         end
    %         im1(curr_y-4,curr_x-4:curr_x+4) = max(max(im1));
    %         im1(curr_y+4,curr_x-4:curr_x+4) = max(max(im1));
    %         im1(curr_y-4:curr_y+4,curr_x-4) = max(max(im1));
    %         im1(curr_y-4:curr_y+4,curr_x+4) = max(max(im1));
    %     end
    %     imshow(im1,[]);
    %      pause();
    % 
    % end
            
end

BKinfo = cell2mat(BKinfo);
XYZ = cell2mat(XYZ);
% DFT_dr = cell2mat(vertcat(DFT_dr{:}));
% DFT_drave = cell2mat(DFT_drave);
XYZ(XYZ(:,1)==0,:)=[];

end

