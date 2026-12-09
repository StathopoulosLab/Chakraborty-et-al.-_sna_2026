function [im, data] = SPARTAv1(varargin);
warning off
tic
%UNTITLED5 Summary of this function goes here
%   Detailed explanation goes here

    % If first input is a structure
    if isstruct(varargin{1})
        % n is size of structure, first input is the image data, second is 
        % the data structure
        n = size(varargin{1}, 2);
        im = varargin{1};
        data = varargin{2};
    else
        % n is first input and make the data structures for output
        n = varargin{1};

        if size(varargin,1) >=2 && ~isempty(varargin{2})
            specify_z = varargin{2};
        else
            specify_z = [];
        end

        im = struct('folder', cell(1,n),...
                    'name', [],...
                    'condition', [],...
                    'signal_channels', 1,...                 
                    'raw_image', [],...                    
                    'mask', []);
    
        data = struct('folder', cell(1,n),...
                    'name', [],...                    
                    'pixel_length', [],...
                    'time', [],...
                    'raw_time', [],...                  
                    'centers', NaN,...
                    'nuc_coord', [],...
                    'BMsk', [],...
                    'BMfit', [],...
                    'BMfres', [],...
                    'CellInta',[]);

        name = cell(n,1);
        folder = cell(n,1);
        for i = 1:n
            % Use menu to select file
            [name{i},folder{i}] = uigetfile({'*.*', 'tif files (*.*)'},...
                'Select the microscope images', 'MultiSelect', 'off');
        end
    end

    % For each data set
    for i = 1:n
        % If a structure was not the first input
        if ~isstruct(varargin{1})
            % Open image/movie
            [im(i).folder, im(i).name, im(i).raw_image,...
                data(i).pixel_length, data(i).time,...
                data(i).raw_time] = SPARTA_open_img('2D', name{i}, folder{i}, specify_z);
    
            % Copy folder and filename to data structure
            data(i).folder = im(i).folder;
            data(i).name = im(i).name;
        end

        % Segment nuclei using background fluorescence
        [im(i).mask, data(i).centers,...
            data(i).nuc_coord,data(i).BMsk,data(i).BMfit,data(i).BMfres,data(i).CellInta] =...
            SPARTA_process_im(im(i).raw_image, im(i).signal_channels);
    end

    
    %%% single molecule assignment ismember
    save Matlabfile_photobleaching.mat im data '-v7.3'
% for single molecule tracking
% [DFT,DFT_dr,DFT_drave,XYZ ] = iQ_posfit_MS2(im6,2,4.5,13,data6,[],0);
toc
end