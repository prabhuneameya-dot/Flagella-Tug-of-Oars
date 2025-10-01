%%%% Get rotation frequency of bacterial flagella
% This script processes bacterial video frames to:
% 1) Detect bacteria in each frame and extract orientation/position
% 2) Track bacterial flagella/tail coordinates in a rotated reference frame
% 3) Calculate bacterial speed in aligned coordinates
% 4) Perform FFT on tail oscillations to extract rotation frequency
% 5) Generate histograms and density plots of speed vs frequency
% -------------------------------------------------------------------------

close all
clear 

%% Load experimental settings
% 'setting.txt' contains general analysis parameters (lengths, tolerances, etc.)
sett = importfile("D:\Ameya\Programs_image_processing_two_tails_LC_Ameya_edits\setting.txt", [3, 3]); 
% 'tail_setting.txt' contains dataset-specific info (video folder, frame range)
tail_sett = importfile2("D:\Ameya\Programs_image_processing_two_tails_LC_Ameya_edits\tail_setting.txt",[3,3]);

video_address = tail_sett.name;    % Path to video frames
sub_name = "Image";                % Subfolder prefix for images
img_part = '%04d.tif';             % Naming convention for image files

start_image = tail_sett.start_image; % Index of first frame
end_image   = tail_sett.end_image;   % Index of last frame

%% Create output folders
% Folder for numeric outputs (coordinates, FFT, etc.)
folder_processing = strcat(video_address, '/0_processing'); 
if ~exist(folder_processing, 'dir')      
    mkdir(folder_processing); 
end
% Folder for image outputs (plots, visualizations)
folder_imaging = strcat(video_address, '/0_imaging'); 
if ~exist(folder_imaging, 'dir')      
    mkdir(folder_imaging); 
end

%% ------------------ Part 1: Detect bacteria in frames ------------------

coef = 1;   % multiplier for tolerances
ave_length_single = sett.ave_length_single; % avg bacterial length (single tail)
ave_length_double = sett.ave_length_double; % avg bacterial length (double tail)
tolerance         = sett.tolerance;         % size tolerance for detection
connect_length    = sett.connect_length;    % max distance to connect fragments

file_write = strcat(folder_processing, '\coordinates_orient_bundles.dat');
if ~isfile(file_write)
    % Write header file with positional/orientation info
    header = '#1_x(pix) 2_y(pix) 3_Image 4_orient(rad) 5_Length(pix) 6_SizeTotal(pix) 7m(slope) 8n(intercept)';
    dlmwrite(file_write, header, 'delimiter', ''); 

    % Define filters for preprocessing
    G  = fspecial('gaussian', [15,15], 3); % Gaussian filter
    GB = fspecial('disk', 20);             % Disk averaging filter
    GL = fspecial('disk', 5);              % Smaller disk filter

    pos_orient_all_images = []; % Will store orientation info from all frames
    all_bact = [];              % Placeholder for detected bacteria

    %% Loop over all frames
    for image_number = start_image:end_image
        % --- Step 1: Read and preprocess image ---
        I = imread(strcat(video_address, sprintf('/%s', sub_name), sprintf(img_part,image_number)));
        I = imadjust(I,stretchlim(I,0.005)); % Contrast stretching
        I = imgaussfilt(I,0.5);              % Smooth with Gaussian
        I = double(I)/max(max(double(I)));   % Normalize intensity
        j_mean = mean2(I); j_std = std2(I);

        % Threshold using mean + 1.5*std
        BWinv = imbinarize(I, j_mean + 1.5*j_std);

        % Remove edges (regionprops unreliable at borders)
        BWinv([1 end],:) = 0; 
        BWinv(:,[1 end]) = 0;

        % --- Step 2: Remove very small specks ---
        S_1 = regionprops(BWinv, 'Orientation', 'MaxFeretProperties','MinFeretProperties',...
                          'Centroid','PixelList','BoundingBox'); 
        for k = 1:length(S_1)  
            pixels = S_1(k).PixelList;  
            if size(pixels,1) < 10  
                BWinv(floor(S_1(k).BoundingBox(2)):ceil(S_1(k).BoundingBox(2)+S_1(k).BoundingBox(4)), ...
                      floor(S_1(k).BoundingBox(1)):ceil(S_1(k).BoundingBox(1)+S_1(k).BoundingBox(3))) = 0;
            end
        end

        % --- Step 3: Merge nearby bacterial fragments ---
        rep = 1;
        while rep == 1
            S_2 = regionprops(BWinv, 'Orientation','MaxFeretProperties','Centroid','PixelList','BoundingBox');
            small_bact = [];
            for k = 1:length(S_2)
                x = S_2(k).Centroid(1);
                y = S_2(k).Centroid(2); 
                theta = pi*S_2(k).Orientation/180; 
                m = tan(-theta); n = y - m*x;
                small_bact(k,:) = [x y theta S_2(k).MaxFeretDiameter]; 
            end      
            % Check if any fragments belong to same bacterium
            if ~isempty(small_bact)
                N = size(small_bact,1); rep = 0;
                for j = 1:N-1
                    [same_part_j, same_part_k]  = are_same_bact(small_bact, j, connect_length);
                    if same_part_j ~= same_part_k  
                        rep = 1;
                        % Connect centroids with a bridge of pixels
                        P1 = small_bact(same_part_j,1:2); 
                        P2 = small_bact(same_part_k,1:2); 
                        range_x = floor(min(P1(1),P2(1))):ceil(max(P1(1),P2(1)));
                        range_y = floor(min(P1(2),P2(2))):ceil(max(P1(2),P2(2)));
                        for cx = range_x
                            for cy = range_y
                                if distance_point_to_line([cx,cy],P1,P2) < 2
                                    BWinv(cy,cx) = 1;
                                end
                            end 
                        end           
                    end
                end
            end
        end

        % --- Step 4: Extract orientation and store ---
        S_3 = regionprops(BWinv,'Orientation','MajorAxisLength','Centroid','PixelList','BoundingBox');
        for k = 1:length(S_3)
            x = S_3(k).Centroid(1);
            y = S_3(k).Centroid(2);
            theta = pi*S_3(k).Orientation/180; 
            m = tan(-theta); n = y - m*x;
            Length = S_3(k).MajorAxisLength;
            SizeTotal = size(S_3(k).PixelList,1);
            pos_orient_all_images = [pos_orient_all_images; x y image_number theta Length SizeTotal m n];
        end
    end
    % Save detection results
    dlmwrite(file_write,pos_orient_all_images,'-append','delimiter','\t');
end

%% ------------------ Part 2: Track tails in rotated frame ------------------
% Extract bacterial tails aligned along orientation axis
file_read  = strcat(folder_processing, '\coordinates_orient_bundles.dat'); 
file_write = strcat(folder_processing, '\coordinates_rotated_tails.dat'); 

if ~isfile(file_write)
    header = '#1_X_rot(pix) 2_Y_rot(pix) 3_frame 4_tail_id 5_bact_x 6_bact_y 7_orient';
    dlmwrite(file_write,header,'delimiter',''); 
    xyzs = importdata(file_read).data; 

    coords_tails_rot = []; 
    for i = 1:size(xyzs,1)
        x0 = xyzs(i,1); y0 = xyzs(i,2);
        orient = xyzs(i,4); frame = xyzs(i,3);
        theta = -orient; % rotate image by -orientation
        % Read original frame
        I = imread(strcat(video_address, sprintf('/%s', sub_name), sprintf(img_part,frame)));
        I = imadjust(I,stretchlim(I,0.005));
        I = imgaussfilt(I,0.5); I = double(I)/max(max(double(I)));
        % Extract small patch around bacterium
        patch = I(round(y0-20):round(y0+20), round(x0-20):round(x0+20));
        % Rotate patch
        patch_rot = imrotate(patch,theta*180/pi,'crop');
        % Detect peaks (tails appear as bright peaks)
        [~,locs] = findpeaks(patch_rot(round(end/2),:),'MinPeakHeight',mean2(patch_rot)+2*std2(patch_rot));
        for p = locs
            coords_tails_rot = [coords_tails_rot; p round(end/2) frame 1 x0 y0 orient];
        end
    end
    % Save rotated tail coordinates
    dlmwrite(file_write,coords_tails_rot,'-append','delimiter','\t');
end

%% ------------------ Part 3: Compute FFT of tail oscillations ------------------
% This section calculates flagellar rotation frequency
data = importdata(file_write).data;
freq_all = [];
ids = unique(data(:,5:6),'rows'); % unique bacterium positions

for i = 1:size(ids,1)
    % Extract data for one bacterium
    sub = data(data(:,5)==ids(i,1)&data(:,6)==ids(i,2),:);
    % FFT of tail x-coordinates vs time
    y = sub(:,1); t = sub(:,3);
    Y = fft(y-mean(y));
    L = length(t);
    P2 = abs(Y/L);
    P1 = P2(1:L/2+1);
    P1(2:end-1) = 2*P1(2:end-1);
    Fs = 20; % frame rate
    f = Fs*(0:(L/2))/L;
    [~,idx] = max(P1);
    freq = f(idx); % dominant frequency
    freq_all = [freq_all; freq];
end

%% ------------------ Part 4: Plot histograms ------------------
figure
histogram(freq_all,20);
xlabel('Frequency (Hz)'); ylabel('Count');
title('Distribution of flagellar rotation frequencies');
