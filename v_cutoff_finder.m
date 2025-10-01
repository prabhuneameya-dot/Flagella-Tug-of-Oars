%%%%% This code determines a cutoff speed to classify bacterial motion
%%%%% Below cutoff speed  → classified as a TUMBLE
%%%%% Above cutoff speed  → classified as a RUN

close all
clear 

%% -----------------------------
% USER SETTINGS: video directories & frame rates
% Uncomment and modify based on your dataset.
% Each entry in video_address corresponds to a dataset folder,
% fps_vids should list the frames per second (fps) for each dataset.
% -----------------------------

% Example datasets (commented out, kept for reference)
% video_address = {'C:\2023-01-19_11h41m45s'};
% fps_vids = [20];
% video_address = {'D:\Ameya\long_videos_flipping\dscg_12pt5%_long_video_data'};
% fps_vids = [20];

% video_address = {...}; % multiple datasets
% fps_vids = [...];     % corresponding fps values

% ACTIVE DATASET (currently used)
video_address = {'D:\Ameya\Instec_cells\data_08_25_22\2022-08-25_14h31m40s_DS_MB'};
fps_vids = [30];

%% -----------------------------
% PROCESS EACH DATASET
% -----------------------------
for q = 1:size(video_address(:),1)

    % Load bacterial trajectory data
    analysis = strcat(video_address{q}, '\plotted_data.dat'); 
    % Alternatively: analysis = strcat(video_address{q},'\trajectories_mod.csv');

    abc = importdata(analysis);
    xyzs = abc.data; % Extract numeric data from file

    % Column indices (based on your trajectory file format)
    v_col    = 9;  % total velocity
    v_x_col  = 10; % x-component of velocity
    v_y_col  = 11; % y-component of velocity
    time_col = 7;  % time (in frames)
    id_col   = 8;  % trajectory ID
    fps      = fps_vids(q);

    %% Convert units
    xyzs(:,[1,2])    = xyzs(:,[1,2]) * 0.6504; % pixels → microns
    xyzs(:,time_col) = xyzs(:,time_col) / fps; % frames → seconds
    xyzs(:,v_col)    = xyzs(:,v_col) * 0.6504 * fps; % px/frame → µm/s

    %% Create analysis folder
    folder_analysis_tumble_flips = strcat(video_address{q},'\0_analysis'); 
    if ~exist(folder_analysis_tumble_flips, 'dir')      
        mkdir(folder_analysis_tumble_flips); % Make the folder if it doesn’t exist
    end

    %% Loop over all unique bacterial IDs
    list_ids   = unique(xyzs(:,id_col));
    all_info   = []; % store cutoff info for each bacterium
    all_info_2 = []; % (optional placeholder)

    for i = 1:size(list_ids,1)
        id    = list_ids(i);
        sub_p = xyzs(xyzs(:,id_col)==id,:); % isolate trajectory for this bacterium

        %% Basic statistics for trajectory
        std1      = std(sub_p(:,v_col));    % velocity spread
        max_speed = max(sub_p(:,v_col));    % maximum velocity observed

        hist_lim_1 = floor(median(sub_p(:,v_col))); % histogram lower bound
        hist_lim_2 = ceil(max_speed);               % histogram upper bound

        %%%%% Rough cutoff estimate
        % Start with median velocity as a baseline
        v_cutoff_rough = hist_lim_1;

        %% Build histogram of speeds to estimate cutoff
        % Filter speeds above half the rough cutoff
        sub_p_new = sub_p(sub_p(:,v_col) > 0.5*floor(v_cutoff_rough/0.5), :);

        try
            % Histogram of speeds (bin width = 0.5 µm/s)
            h = histogram(sub_p_new(:,v_col),...
                'BinEdges',0.5*floor(v_cutoff_rough/0.5):0.5:hist_lim_2,...
                'Visible','off');
            a = h.Values; % counts per bin
            [maxcount, whichbin] = max(a); % identify peak bin
            b = h.BinEdges;
            b = b(2:end) - 0.25; % bin centers
            close all;

            %% Fit histogram with a Gaussian
            f1 = figure('Visible','off');
            h = histogram(sub_p(:,v_col),'BinEdges',0:0.5:hist_lim_2);
            hold on;
            f = fit(b.',a.','gauss1'); % fit speeds to single Gaussian
            plot(f,b.',a.');           % plot fit

            % Define upper bound for cutoff
            v_cutoff_plus = f.b1 + f.c1;
            xline(v_cutoff_plus);

            % Define cutoff speed as mean - 1*std (adjustable factor)
            v_cutoff = f.b1 - 1*f.c1;
            xline(v_cutoff);

            % Annotate cutoff value
            txt = strcat('Cutoff speed = ', num2str(v_cutoff));
            text(v_cutoff,1.05*maxcount,txt);

            % Save histogram + fit figure
            fullFileName = fullfile(folder_analysis_tumble_flips, ...
                sprintf('/Histogram_and_v-cutoff_%05g.tif',id));
            saveas(f1,fullFileName);

            %% Plot speed vs time with cutoff line
            f2 = figure('Visible','off');  
            plot(sub_p(:,time_col),sub_p(:,v_col));
            yline(v_cutoff);
            fullFileName = fullfile(folder_analysis_tumble_flips, ...
                sprintf('/speed_Vs_time_%05g.tif',id));
            saveas(f2,fullFileName);

            %% Compute tumble ratio
            % Ratio = (#frames below cutoff) / (#frames above cutoff)
            tumb_ratio = size(sub_p(sub_p(:,v_col)<v_cutoff,:),1) / ...
                        (size(sub_p,1) - size(sub_p(sub_p(:,v_col)<v_cutoff,:),1));

            % Store cutoff info if bacterium has a valid tumble ratio
            if tumb_ratio > 0.00 
                all_info = [all_info; id, v_cutoff];
            end

        end % end of try block
    end % loop over bacteria

    %% Save results to ASCII file
    file_write = strcat(video_address{q}, '\v_cutoff_info_upper.dat');
    header = '#1_id 2_v_cutoff(um/s)';
    dlmwrite(file_write, header, 'delimiter', '');
    dlmwrite(file_write, all_info, '-append','delimiter', '\t', 'precision', '%.5f');

    %% Save copy of script to dataset folder
    copyfile(strcat(mfilename('fullpath'),'.m'), video_address{q});

    % Clear variables before moving to next dataset
    clearvars -except q video_address fps_vids
end
