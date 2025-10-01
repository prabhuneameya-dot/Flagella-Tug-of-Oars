%%% Measure which tumbles resulted in a flip. Divide the video in 3 parts,
%%% measure statistics of flip and tumble in each video, and plot
%%% the deviation between the three as error bars. 

close all
clear

% -------------------- SETUP --------------------

% Different possible datasets (commented out). 
% These specify the folder paths containing processed bacterial tracking data 
% and the corresponding frame rates (fps) for each video.
% Only one set is active at a time.

video_address = {'C:\LC_two_tails\12.50% - Copy - Copy\2023-02-09_11h38m07s\Processing',...
                 'C:\LC_two_tails\13.75% - Copy - Copy\2023-01-30_18h24m34s\Processing',...
                 'C:\LC_two_tails\15% - Copy - Copy\2023-02-09_12h41m17s\Processing',...
                 'C:\LC_two_tails\16.25% - Copy - Copy\2023-02-09_14h14m17s\Processing',...
                 'D:\Ameya\data_07_11_23_PVP_in_Xi_cells_compressed\2023-07-11_16h48m46s\Processing',...
                 'C:\LC_two_tails\18.75% - Copy - Copy\2023-02-07_14h03m45s\Processing'}; 
fps_vids = [20, 20, 20, 20, 20, 20]; % fps for each video

% Arrays to store results
flip_freq = [];       % frequency of flips (per sec)
flip_eff_conc = [];   % efficiency of flips (fraction of tumbles that flip)
tumb_freq = [];       % frequency of tumbles (per sec)

% -------------------- MAIN LOOP OVER VIDEOS --------------------
for q = 1:size(video_address(:),1)

    % processed trajectory data file
    analysis = strcat(video_address{q}, '\plotted_data.dat'); 
    % velocity cutoff information file (used to define tumble vs run)
    v_cutoff_info = importdata(strcat(video_address{q}, '\v_cutoff_info.dat')).data; 

    % Load bacterial trajectory data
    abc = importdata(analysis);
    xyzs = abc.data;

    % Define column indices in the .dat file
    v_col = 9;      % speed
    v_x_col = 10;   % x-component of velocity
    v_y_col = 11;   % y-component of velocity
    time_col = 7;   % time (in frames initially)
    id_col = 8;     % trajectory ID

    fps = fps_vids(q); % fps of current video

    % Convert units:
    % pixels -> microns, frames -> seconds, velocity -> μm/s
    xyzs(:,[1,2]) = xyzs(:,[1,2])*0.6504; 
    xyzs(:,time_col) = xyzs(:,time_col)/fps; 
    xyzs(:,[v_col,v_x_col,v_y_col]) = xyzs(:,[v_col,v_x_col,v_y_col])*0.6504*fps; 

    % -------------------- PARTITION TRAJECTORIES --------------------
    % Divide trajectories into 3 groups (roughly equal thirds of dataset)
    list_ids = unique(v_cutoff_info(:,1));
    list_size = size(list_ids,1);
    idx_array = 1:list_size;

    list_ids_data{1} = list_ids(mod(idx_array,3)==0,:);
    list_ids_data{2} = list_ids(mod(idx_array,3)==1,:);
    list_ids_data{3} = list_ids(mod(idx_array,3)==2,:);

    % For storing results across 3 partitions
    flip_all_interval = cell(1,3); 
    flip_all_eff = cell(1,3);
    tumb_all_interval = cell(1,3);

    % -------------------- LOOP OVER PARTITIONS --------------------
    for k = 1:3
        for i = 1:size(list_ids_data{k},1) % Loop over bacteria in this partition

            id = list_ids_data{k}(i); % current trajectory ID
            sub_p = xyzs(xyzs(:,id_col)==id,:); % extract trajectory of that ID

            % velocity cutoff for defining tumbles
            v_cutoff = v_cutoff_info(v_cutoff_info(:,1)==id,2);  

            % arrays to record tumble start/end and flip start/end
            tumb_start = [];
            tumb_end = [];
            flip_start = [];
            flip_end = [];

            % -------------------- FIND TUMBLES --------------------
            % Detect where velocity crosses cutoff up/down
            for j = 1:size(sub_p,1)-1
                if sub_p(j,v_col) < v_cutoff && sub_p(j+1,v_col) > v_cutoff
                    % velocity goes from low → high = tumble ends
                    tumb_end = [tumb_end; sub_p(j,time_col), sub_p(j,1), sub_p(j,2), sub_p(j,v_col + 2)];
                elseif sub_p(j,v_col) > v_cutoff && sub_p(j+1,v_col) < v_cutoff
                    % velocity goes from high → low = tumble starts
                    tumb_start = [tumb_start; sub_p(j,time_col), sub_p(j,1), sub_p(j,2), sub_p(j,v_col + 2)];
                end
            end

            % -------------------- CLEAN UP START/END PAIRS --------------------
            % Ensure tumble start/end pairs align correctly

            % If trajectory begins with a tumble end before a start, remove it
            if ~isempty(tumb_end) && ~isempty(tumb_start)
                if tumb_start(1,1) > tumb_end(1,1)
                    tumb_end(1,:) = [];
                end
            else
                tumb_end = [];
                tumb_start = [];
            end

            % If trajectory ends with an unmatched start, remove it
            if ~isempty(tumb_end) && ~isempty(tumb_start)
                if tumb_start(end,1) > tumb_end(end,1)
                    tumb_start(end,:) = [];
                end
            else
                tumb_end = [];
                tumb_start = [];
            end

            % -------------------- CLASSIFY FLIPS --------------------
            if ~isempty(tumb_start)
                % Compare directions at tumble start/end to see if cell flipped
                flip_value = abs(tumb_end(:,4).*tumb_start(:,4))./(tumb_end(:,4).*tumb_start(:,4));

                % Append flip labels to data
                tumb_end = [tumb_end, flip_value];
                tumb_start = [tumb_start, flip_value];

                % Extract flips (where direction changes sign)
                flip_end = tumb_end(tumb_end(:,end) == -1, :);
                flip_start = tumb_start(tumb_start(:,end) == -1, :);

                % -------------------- STORE RESULTS --------------------
                % flip_all_interval: stores total flip duration / trajectory duration
                flip_all_interval{k} = [flip_all_interval{k}; ...
                    sum(flip_end(:,1) - flip_start(:,1)), (sub_p(end,time_col) - sub_p(1,time_col))];

                % flip_all_eff: efficiency = (#flips / #tumbles)
                flip_all_eff{k} = [flip_all_eff{k}; ...
                    size(flip_start,1)/size(tumb_start,1), (sub_p(end,time_col) - sub_p(1,time_col))];

                % tumble_all_interval: total tumble duration / trajectory duration
                tumb_all_interval{k} = [tumb_all_interval{k}; ...
                    sum(tumb_end(:,1) - tumb_start(:,1)), (sub_p(end,time_col) - sub_p(1,time_col))];
            end
        end
    end

    % -------------------- AVERAGE RESULTS ACROSS PARTITIONS --------------------
    % Frequency of flips (mean ± std)
    flip_freq = [flip_freq; ...
        mean([sum(flip_all_interval{1}(:,1))/sum(flip_all_interval{1}(:,2)), ...
              sum(flip_all_interval{2}(:,1))/sum(flip_all_interval{2}(:,2)), ...
              sum(flip_all_interval{3}(:,1))/sum(flip_all_interval{3}(:,2))]), ...
        std([sum(flip_all_interval{1}(:,1))/sum(flip_all_interval{1}(:,2)), ...
             sum(flip_all_interval{2}(:,1))/sum(flip_all_interval{2}(:,2)), ...
             sum(flip_all_interval{3}(:,1))/sum(flip_all_interval{3}(:,2))])/sqrt(k)];

    % Efficiency of flips (weighted average over time)
    flip_eff_conc = [flip_eff_conc; ...
        mean([sum(flip_all_eff{1}(:,1).*flip_all_eff{1}(:,2))/sum(flip_all_eff{1}(:,2)), ...
              sum(flip_all_eff{2}(:,1).*flip_all_eff{2}(:,2))/sum(flip_all_eff{2}(:,2)), ...
              sum(flip_all_eff{3}(:,1).*flip_all_eff{3}(:,2))/sum(flip_all_eff{3}(:,2))]), ...
        std([sum(flip_all_eff{1}(:,1).*flip_all_eff{1}(:,2))/sum(flip_all_eff{1}(:,2)), ...
             sum(flip_all_eff{2}(:,1).*flip_all_eff{2}(:,2))/sum(flip_all_eff{2}(:,2)), ...
             sum(flip_all_eff{3}(:,1).*flip_all_eff{3}(:,2))/sum(flip_all_eff{3}(:,2))])/sqrt(k)];

    % Frequency of tumbles (mean ± std)
    tumb_freq = [tumb_freq; ...
        mean([sum(tumb_all_interval{1}(:,1))/sum(tumb_all_interval{1}(:,2)), ...
              sum(tumb_all_interval{2}(:,1))/sum(tumb_all_interval{2}(:,2)), ...
              sum(tumb_all_interval{3}(:,1))/sum(tumb_all_interval{3}(:,2))]), ...
        std([sum(tumb_all_interval{1}(:,1))/sum(tumb_all_interval{1}(:,2)), ...
             sum(tumb_all_interval{2}(:,1))/sum(tumb_all_interval{2}(:,2)), ...
             sum(tumb_all_interval{3}(:,1))/sum(tumb_all_interval{3}(:,2))])/sqrt(k)];
end

% -------------------- APPEND CONCENTRATIONS --------------------
flip_freq(:,3) = [12.5; 13.75; 15; 16.25; 17.5; 18.75];
flip_eff_conc(:,3) = [12.5; 13.75; 15; 16.25; 17.5; 18.75];

% -------------------- PLOTS --------------------
figure
scatter(flip_freq(:,3), flip_freq(:,1));
title('Effective Unbundling Fraction')

figure
scatter(flip_eff_conc(:,3), flip_eff_conc(:,1));
title('Unbundling Efficiency'),
ylim([0 0.25])