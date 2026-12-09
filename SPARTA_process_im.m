function [mask, centers, nuc_coord, BMsk, BMfit, BMfres,CellInta] = SPARTA_process_im(im, ch)
%SEGMENT_NUCLEI Segments nuclei based on MCP-GFP/RFP background 
%   The function
    
    % Initialize variables
    mask = false(size(im(:,:,:,:,ch)));
    centers = cell(size(im, 4), 1);
    nuc_coord = cell(size(im, 4), 1);
    BMsk = cell(size(im, 4), 1);
    BMfit = cell(size(im, 4), 1);
    BMfres = cell(size(im, 4), 1);
    CellInta = cell(size(im, 4), 1);
    
    % For each time point
   for t = 1:size(im,4)
   % for t = 1:757

        bw = SPARTA_segment(im(:,:,1,t,ch));
        
        mask(:,:,1,t) = bw;
        BMsk{t} = bwboundaries(bw,'noholes');
        CC = bwconncomp(bw);
        L = labelmatrix(CC);

        props = regionprops(L, im(:,:,1,t,2),...
                'Centroid', 'PixelValues', 'PixelList');
        
        t
        for i = 1:length(BMsk{t})
            coord = BMsk{t}{i};
            [c,a, b,angle] = fitellipse([coord(:,2), coord(:,1)]);  
            theta = linspace(0, 2*pi, 100); 
            % Calculate ellipse coordinates in its own coordinate system
            xfit = (a * cos(theta))';
            yfit = (b * sin(theta))';
            xfit1 = c(1) + xfit * cos(angle) - yfit * sin(angle);
            yfit1 = c(2) + xfit * sin(angle) + yfit * cos(angle);
            BMfit{t}{i,:} = [yfit1, xfit1];
            BMfres{t}{i,:} = [a,b,angle];
        end     

        % Save the mean intensities

        % Save centers of nuclei
        centers{t} = cat(1, props.Centroid);

        % Save list of pixels

        nuc_coord{t} = {props.PixelList};
        
        % Save the pixel intensities
        
        CellInta{t} = {props.PixelValues}';
       
        
    end
end