
% *************************************************************************
% Version note: This script was edited by Kianoosh Hosseini for the MFE-Feedback
% dataset. Kia has made a lot of changes to this script to facilitate running
% multiple instances of this script on FIU HPC uninterrupted. Last updated 
% by Kia on February 2026.
%
% Further edits have been made by Ana García Morazzani for the STIM
% dataset in September 2026. Ana's changes are labeled and described as "Edited 
% by Ana: [...]"
% *************************************************************************

% *************************************************************************
% The Maryland Analysis of Developmental EEG (MADE) Pipeline
% Version 1.0
% Developed at the Child Development Lab, University of Maryland, College Park

% Contributors to MADE pipeline:
% Ranjan Debnath (rdebnath@umd.edu)
% George A. Buzzell (gbuzzell@umd.edu)
% Santiago Morales Pamplona (moraless@umd.edu)
% Stephanie Leach (sleach12@umd.edu)
% Maureen Elizabeth Bowers (mbowers1@umd.edu)
% Nathan A. Fox (fox@umd.edu)

% MADE uses EEGLAB toolbox and some of its plugins. Before running the pipeline, you have to install the following:
% EEGLab:  https://sccn.ucsd.edu/eeglab/downloadtoolbox.php/download.php

% You also need to download the following plugins/extensions from here: https://sccn.ucsd.edu/wiki/EEGLAB_Extensions
% Specifically, download:
% MFFMatlabIO: https://github.com/arnodelorme/mffmatlabio/blob/master/README.txt
% FASTER: https://sourceforge.net/projects/faster/
% ADJUST:  https://www.nitrc.org/projects/adjust/ [Maybe we will replace this with our own GitHub link?]

% After downloading these plugins (as zip files), you need to place it in the eeglab/plugins folder.
% For instance, for FASTER, you uncompress the downloaded extension file (e.g., 'FASTER.zip') and place it in the main EEGLAB "plugins" sub-directory/sub-folder.
% After placing all the required plugins, add the EEGLAB folder to your path by using the following code:

% addpath(genpath(('...')) % Enter the path of the EEGLAB folder in this line
% Please cite the following references for in any manuscripts produced utilizing MADE pipeline:

% EEGLAB: A Delorme & Sm Makeig (2004) EEGLAB: an open source toolbox for
% analysis of single-trial EEG dynamics. Journal of Neuroscience Methods, 134, 9?21.

% firfilt (filter plugin): developed by Andreas Widmann (https://home.uni-leipzig.de/biocog/content/de/mitarbeiter/widmann/eeglab-plugins/)

% FASTER: Nolan, H., Whelan, R., Reilly, R.B., 2010. FASTER: Fully Automated Statistical
% Thresholding for EEG artifact Rejection. Journal of Neuroscience Methods, 192, 152?162.

% ADJUST: Mognon, A., Jovicich, J., Bruzzone, L., Buiatti, M., 2011. ADJUST: An automatic EEG
% artifact detector based on the joint use of spatial and temporal features. Psychophysiology, 48, 229?240.
% Our group has modified ADJUST plugin to improve selection of ICA components containing artifacts

% This pipeline is released under the GNU General Public License version 3.
% *************************************************************************

clear % clear matlab workspace
clc % clear matlab command window

% Edited by Ana: Added a switch so the same script can run on my Mac (one or two
% subjects, no parallel pool) or on the HPC. Sits after "clear" so it doesn't get
% wiped. num_workers = 0 makes parfor run serially, which means I get real error
% messages and can use breakpoints while developing.

run_local = 0; % 1 = running locally; 0 = running on the HPC

% *************************************************************************
% ******** IF RUN_LOCAL = 1, SUB IDS NEED TO BE LISTED IN LINE 297 ********
% *************************************************************************

if run_local
    num_workers = 0;
else
    cluster = parcluster('local');
    parpool(cluster, str2num(getenv('SLURM_CPUS_PER_TASK')));
    num_workers = str2double(getenv('SLURM_CPUS_PER_TASK'));
end

% Edited by Ana: Pointed at stim-dataset, with a local path for development. This
% assumes my local folders mirror the HPC layout, otherwise everything below breaks.
if run_local
    main_dir = '/Users/cknowlto/Documents/stim-dataset';
else
    main_dir = '/home/data/NDClab/datasets/stim-dataset';
end

%% Setting up other things

%Location of MADE and ADJUSTED-ADJUST scripts
addpath(genpath([main_dir filesep 'code' filesep 'eeg' filesep 'preprocessing' filesep 'MADE-EEG-preprocessing-pipeline']));% enter the path of the folder in this line

%Location of EEGlab
addpath(genpath([main_dir filesep 'code' filesep 'eeg' filesep 'preprocessing' filesep 'eeglab2026.1.0']));% enter the path of the EEGLAB folder in this line

%remove path to octave functions inside matlab to prevent errors when
rmpath([main_dir filesep 'code' filesep 'eeg' filesep 'preprocessing' filesep 'eeglab2026.1.0' filesep 'functions' filesep 'octavefunc' filesep 'signal']);

% 1. Enter the path of the folder that has the raw data to be analyzed
rawdata_location = [main_dir filesep 'sourcedata' filesep 'raw' filesep 's1_r1' filesep 'eeg'];

% 2. Enter the path of the folder where you want to save the processed data
output_location = [main_dir filesep 'derivatives' filesep 'eeg' filesep 'preprocessed' ];

% 3. Enter the path of the channel location file
% Edited by Ana: Swapped in the STIM 32-channel montage. I generated this file 
% by exporting channel locations as .xyz using EEGLAB and then converting to .bvef.
% Then, I had to add GND and Cz to the top of the .bvef by hand, because the script
% strips the first entry as ground and expects the online reference to be second.
channel_locations = [main_dir filesep 'code' filesep 'eeg' filesep 'preprocessing' filesep 'MADE-EEG-preprocessing-pipeline' filesep 'chan_locs_files' filesep 'stim_32channels.bvef'];

% Edited by Ana: Fail loudly here instead of deep inside the loop if the file moves.
if ~exist(channel_locations, 'file')
    error('Channel location file not found: %s', channel_locations);
end


% Edited by Ana: These replace the MFE task marker lists. Each row is one resting
% period: its name, the marker where rest starts, the marker where it ends, and
% the dummy marker code used for epochs inside that period.
rest_windows = { 'baseline',       'S 18', 'S 19', '111'; ...
                 'afterflanker6',  'S 28', 'S 29', '222'; ...
                 'afterflanker9',  'S 38', 'S 39', '333'; ...
                 'afterflanker12', 'S 48', 'S 49', '444' };

run_tags = rest_windows(:,1)';   % also used for matching filenames

% Edited by Ana: MADE's own resting-state variables. 3 s epochs, 50% overlap.
rest_epoch_length = 3;   % epoch length in seconds
overlap_epoch     = 1;   % 0 = no overlap, 1 = 50% overlap

% 4. Does your data need correction for stim/response time offset?
% Edited by Ana: Turned off. Those offsets corrected for the delay between sending
% a marker and the stimulus actually appearing. Our epochs are placed relative to
% S 18/S 19, which are software markers too, so shifting both by the same few
% milliseconds changes nothing.
adjust_time_offset = 0; % 0 = NO (no correction), 1 = YES (correct time offset)

% 5. Do you want to down sample the data?
% Edited by Ana: Confirmed from the .vhdr (SamplingInterval=1000 us) that we
% recorded at 1000 Hz, so this is a no-op. Left on in case other subjects differ.
down_sample = 1; % 0 = NO (no down sampling), 1 = YES (down sampling)
sampling_rate = 1000; % set sampling rate (in Hz), if you want to down sample

% 6. Do you want to delete the outer layer of the channels? (Rationale has been described in MADE manuscript)
%    This function can also be used to down sample electrodes. For example, if EEG was recorded with 128 channels but you would
%    like to analyse only 64 channels, you can assign the list of channnels to be excluded in the 'outerlayer_channel' variable.
%    Can also use this to remove ocular channels if they are in non-standard
%    locations
delete_outerlayer = 0; % 0 = NO (do not delete outer layer), 1 = YES (delete outerlayer);
outerlayer_channel = {}; % list of channels

% 7. Initialize the filters
highpass = .1; % High-pass frequency
lowpass  = 49; % Low-pass frequency. We recommend low-pass filter at/below line noise frequency (see manuscript for detail)

% 8. Are you processing task-related or resting-state EEG data?
% Edited by Ana: Switched to the resting-state path. It lays dummy markers across
% the whole recording (task included) which is what we want, since ICA and
% artifact rejection should see everything. We tag the resting ones afterwards.
task_eeg = 0; % 0 = resting, 1 = task
% Edited by Ana: Not used now, but parfor needs it to exist since it's named in the
% task branch below.
task_event_markers = {'999'};

% 9. Do you want to epoch/segment your data?
epoch_data = 1; % 0 = NO (do not epoch), 1 = YES (epoch data)
% Edited by Ana: Unused on the resting path, kept defined for parfor.
task_epoch_length = [0 3]; % epoch length in second
dummy_events ={'999'}; % enter dummy events name
% Edited by Ana: Markers inside a resting period get that period's own code
% (column 4 of rest_windows); '999' is left on the ones outside the windows.
% pop_epoch has to be given all five or it would only cut the leftovers.
epoch_markers = [dummy_events, rest_windows(:,4)'];

% 10. Do you want to remove/correct baseline?
remove_baseline = 1; % 0 = NO (no baseline correction), 1 = YES (baseline correction)
baseline_window = []; % baseline period in milliseconds (MS) [] = entire epoch

% 11. Do you want to remove artifact laden epoch based on voltage threshold?
voltthres_rejection = 1; % 0 = NO, 1 = YES
volt_threshold = [-100 100]; % lower and upper threshold (in ?V)

% 12. Do you want to perform epoch level channel interpolation for artifact laden epoch? (see manuscript for detail)
interp_epoch = 1; % 0 = NO, 1 = YES.
% Edited by Ana: The old list had channels listed by numbers, which would not match the 
% current chanlocs file as they are listed by name.
frontal_channels = {'Fp1','Fp2','F7','F3','Fz','F4','F8'};

%13. Do you want to interpolate the bad channels that were removed from data?
interp_channels = 1; % 0 = NO (Do not interpolate), 1 = YES (interpolate missing channels)

% 14. Do you want to rereference your data?
rerefer_data = 1; % 0 = NO, 1 = YES
reref=[]; % Enter electrode name/s or number/s to be used for rereferencing
% For channel name/s enter, reref = {'channel_name', 'channel_name'};
% For channel number/s enter, reref = [channel_number, channel_number];
% For average rereference enter, reref = []; default is average rereference

% 15. Do you want to save interim results?
save_interim_result = 1; % 0 = NO (Do not save) 1 = YES (save interim results)

% 16. How do you want to save your data? .set or .mat
output_format = 1; % 1 = .set (EEGLAB data structure), 2 = .mat (Matlab data structure)

% ********* no need to edit beyond this point for EGI .mff data **********
% ********* for non-.mff data format edit data import function ***********
% ********* below using relevant data import plugin from EEGLAB **********

%% Read files to analyses
% Use fullfile with '**' to search recursively through all subfolders for .vhdr files
datafile_struct = dir(fullfile(rawdata_location, '**', '*.vhdr'));

% Filter out directories (precautionary) and system files
datafile_struct = datafile_struct(~[datafile_struct.isdir]);
datafile_struct = datafile_struct(~ismember({datafile_struct.name}, {'.', '..', '.DS_Store'}));

% construct the FULL PATH (Folder + Name) for each file
all_vhdr = fullfile({datafile_struct.folder}, {datafile_struct.name});

% Edited by Ana: MFE had one file per subject. We have four resting recordings per
% subject that get concatenated, so the rest of the script works on subjects, not
% files. This builds one entry per person with the 4 runs in a fixed order.
ids = cell(size(all_vhdr));
for i = 1:length(all_vhdr)
    tok = regexp(all_vhdr{i}, 'sub-(\d+)', 'tokens');
    if ~isempty(tok); ids{i} = tok{1}{1}; end
end
unique_ids = unique(ids(~cellfun(@isempty, ids)));

subjects = struct('id', {}, 'files', {}, 'complete', {});
for s = 1:length(unique_ids)
    this_id = unique_ids{s};
    mine = all_vhdr(strcmp(ids, this_id));
    sub_dir = fileparts(mine{1});
    % -- only processing subjects with no EEG deviations -- 
    n_files = numel(dir(fullfile(sub_dir, '*.vhdr'))) + ...
        numel(dir(fullfile(sub_dir, '*.vmrk'))) + ...
        numel(dir(fullfile(sub_dir, '*.eeg')));
    if n_files ~= 12
        fprintf('Skipping sub-%s: found %d of 12 EEG files\n', this_id, n_files);
        continue
    end
    files = cell(1, numel(run_tags));
    ok = true;
    for k = 1:numel(run_tags)
        hit = mine(contains(mine, run_tags{k}));
        if numel(hit) == 1
            files{k} = hit{1};
        else
            ok = false;   % missing, or more than one match
        end
    end
    subjects(end+1) = struct('id', this_id, 'files', {files}, 'complete', ok);
end

% Edited by Ana: Skip anyone missing a recording rather than half-processing them.
incomplete = {subjects(~[subjects.complete]).id};
if ~isempty(incomplete)
    fprintf('Skipping %d subject(s) missing runs: %s\n', numel(incomplete), strjoin(incomplete, ', '));
end
subjects = subjects([subjects.complete]);

%% --- BATCH PROCESSING & CONCURRENCY CONTROL ---
% This section manages the selection of subjects to ensure that multiple
% instances of this script can run simultaneously (in parallel) without
% processing the same subject twice.
%
% The Logic Flow:
% 1. Safety Lock: It creates a temporary "lock file". If another script sees
%    this file, it waits its turn. This prevents two scripts from editing
%    the list at the exact same moment.
%     Visual Timeline
%
% Time  | Script A                        | Script B
% ------|---------------------------------|----------------------------------
% 0:00  | Creates lock file               |
% 0:01  | Reads CSV                       | Tries to create lock → FAILS
% 0:02  | Updates Subject 001             | Waits...
% 0:03  | Saves CSV                       | Tries again → FAILS
% 0:04  | Deletes lock file               | Waits...
% 0:05  |                                 | Tries again → SUCCESS!
% 0:06  |                                 | Reads CSV (sees 001 is running)
% 0:07  |                                 | Updates Subject 002
% 0:08  |                                 | Saves CSV
% 0:09  |                                 | Deletes lock file
%
% 2. Status File: It looks for 'eeg_data_processing_status.csv'. If missing,
%    it creates it by scanning your data folder and marking all valid IDs
%    as "not_started" (and marking excluded IDs as "outlier").
% 3. Selection: It opens the CSV, finds the first 10 subjects marked
%    "not_started", and immediately changes their status to
%    "preprocessing_running".
% 4. Filtering: It updates the 'datafile_names' variable so that the rest
%    of this script ONLY sees and processes those 10 selected subjects.
% -------------------------------------------------------------------------
% Ensure the output directory exists BEFORE trying to create a lock file inside it
if exist(output_location, 'dir') == 0
    mkdir(output_location);
end

% Edited by Ana: The whole status-CSV-and-file-lock system only makes sense when
% several HPC jobs are competing for subjects. Locally I just want to name the one
% or two people I'm testing on, so the queue is skipped entirely.
if run_local

    local_ids = {'410013','410093','410105'};   % <-- edit while developing
    subjects_to_process = subjects(ismember({subjects.id}, local_ids));
    if isempty(subjects_to_process)
        error('None of the requested local subject IDs were found: %s', strjoin(local_ids, ', '));
    end
    fprintf('LOCAL MODE: processing %d subject(s).\n', numel(subjects_to_process));

else

% Configuration
status_csv_name = 'eeg_data_processing_status.csv';

status_csv_path = [output_location filesep status_csv_name];
lock_file_path = [output_location filesep 'status_access.lock'];
lock_created_marker = fullfile(lock_file_path, 'lock_timestamp.txt');

batch_size = 10; % Everytime we run this script, it will select 10 subjects and process them sequentially.


% Define Exclusion List (Subjects to automatically mark as outliers)
% Edited by Ana: Add STIM outliers here as we find them.
subjects_to_skip = {};

% --- 1. ACQUIRE LOCK (Concurrency Handling) ---
% Create a temporary 'lock' file to pause other scripts. This acts like a
% 'waiting room' so that only one script can pick new subjects at a time,
% ensuring we don't accidentally process the same person twice or more.

% Attempt to create a lock file to prevent other scripts from reading/writing simultaneously
% --- 1. ACQUIRE LOCK (Concurrency Handling) ---
max_retries = 100; % Retry for a while
lock_acquired = false;

% Generates a random pause to desynchronize start times (CRITICAL)
rng('shuffle');
pause(rand * 60); 

for attempt = 1:max_retries
    % 1. Try to create the lock folder (Atomic operation)
    [success, msg, msgid] = mkdir(lock_file_path);
    
    if success && isempty(msg)
        % LOCK ACQUIRED! 
        % Now try to write the timestamp info
        try
            fid = fopen(lock_created_marker, 'w');
            if fid ~= -1
                fprintf(fid, '%f', now);
                fclose(fid);
            end
            lock_acquired = true;
            break; % Exit loop and proceed
        catch
            % If writing failed, release the lock so we don't block others
            rmdir(lock_file_path, 's');
            pause(1);
        end
    else
        % LOCK FAILED - The folder exists. 
        % Now we check if it is "stale" (abandoned).
        
        % Check the folder's properties
        d = dir(lock_file_path);
        
        if isempty(d)
             % Weird edge case: mkdir failed, but dir says it doesn't exist?
             % Just pause and retry.
             pause(2);
             continue;
        end
        
        % Calculate age of the LOCK FOLDER in minutes
        % (uses the creation date of the folder itself)
        folder_age_mins = (now - d(1).datenum) * 24 * 60;
        
        % --- THE SAFETY CHECK ---
        % Only delete the lock if it has been there for > 10 minutes.
        % This gives the other process plenty of time to write its file.
        if folder_age_mins > 10
            fprintf('Stale lock detected (>10 mins old). Force removing: %s\n', lock_file_path);
            try
                rmdir(lock_file_path, 's');
            catch
                % Someone else might have just deleted it. That's fine.
            end
        else
            % Lock is fresh (< 10 mins). Just wait.
            fprintf('Lock exists and is active (%0.1f mins old). Waiting...\n', folder_age_mins);
        end
        
        % Wait random time (2-5s) before retrying to reduce filesystem load
        pause(2 + rand * 3);
    end
end

if ~lock_acquired
    error('Could not acquire lock after %d attempts. Terminating.', max_retries);
end





% max_retries = 180; % Wait up to 180 seconds (3 minutes)
% has_lock = false;
% 
% %%%%%%%%%%%%%%%%%%%%%%%%% NEW
% for attempt = 1:max_retries
%     [success, ~] = mkdir(lock_file_path); 
%     if success
%         fid = fopen(lock_created_marker, 'w');
%         if fid ~= -1
%             fprintf(fid, '%f', now);
%             fclose(fid);
%         end
%         has_lock = true;
%         break;
%     end
% 
%     pause(0.5 + rand); 
% 
%     % Check stale lock
%     if exist(lock_file_path, 'dir')
%         if exist(lock_created_marker, 'file')
%             try
%                 lock_age = (now - dlmread(lock_created_marker)) * 24 * 60;
%                 if lock_age > 3
%                     rmdir(lock_file_path, 's'); 
%                 end
%             catch
%                 % If dlmread fails, the file likely just got deleted by the owner
%             end
%         else
%             % FOLDER exists but MARKER doesn't (crashed during creation)
%             % Check folder age as a fallback
%             f_info = dir(lock_file_path);
%             if ~isempty(f_info) && (now - f_info(1).datenum) * 24 * 60 > 5
%                 rmdir(lock_file_path, 's');
%             end
%         end
%     end
% end
%%%%%%%%%%%%%%%%%%%%%%%%%%%


% if ~has_lock
%     error('Could not acquire file lock after 180 seconds. Another process is busy.');
% end

try
    % --- 2. INITIALIZE CSV (If it doesn''t exist) ---
    if ~exist(status_csv_path, 'file')
        fprintf('Status file not found. Creating and populating from directory...\n');

        % Initialize empty arrays
        id_list = {};
        prep_status_list = {};
        tf_status_list = {};

        % Edited by Ana: One row per subject now, and the ID is already known from
        % the grouping above, so no need to re-parse filenames.
        for i = 1:length(subjects)
            sub_id = subjects(i).id;

            % Check if ID is in exclusion list
            is_excluded = any(contains(subjects_to_skip, sub_id));

            if is_excluded
                status_val = 'outlier_sub_thus_ignored';
                tf_val = 'outlier_sub_thus_ignored';
            else
                status_val = 'not_started';
                tf_val = 'not_started';
            end

            % Add to lists
            id_list{end+1, 1} = sub_id;
            prep_status_list{end+1, 1} = status_val;
            tf_status_list{end+1, 1} = tf_val;
            
        end

        % Create Table and Write
        StatusTable = table(id_list, prep_status_list, tf_status_list, ...
            'VariableNames', {'sub_ID', 'preprocessing_status', 'TF_status'});
        writetable(StatusTable, status_csv_path);
    else % the status csv file already exists
        % Load existing table
        opts = detectImportOptions(status_csv_path);
        opts.VariableTypes = {'string', 'string', 'string'}; % Ensure read as text
        StatusTable = readtable(status_csv_path, opts);
    end

    % --- 3. SELECT BATCH OF SUBJECTS ---
    % Find rows that are 'not_started'
    available_indices = find(strcmp(StatusTable.preprocessing_status, 'not_started'));
    
    if isempty(available_indices)
        % Critical: Release lock before erroring out
        if exist(lock_file_path, 'dir')
            rmdir(lock_file_path, 's');
        end
        error('No subjects found with status "not_started". Preprocessing of all subjects complete.');
    end
    
    % Select up to 10
    num_to_grab = min(length(available_indices), batch_size);
    selected_indices = available_indices(1:num_to_grab);
    selected_ids = StatusTable.sub_ID(selected_indices);
    
    % Update Status in Table in Memory
    StatusTable.preprocessing_status(selected_indices) = {'in_progress'};
    
    % Save Table Back to Disk
    writetable(StatusTable, status_csv_path);
    
    % --- VERIFICATION STEP (Anti-Lag Protection) ---
    % Pause briefly to let the parallel file system (Lustre/GPFS) catch up
    pause(1.0); 
    
    % Re-read the file from disk to ensure the write persisted
    opts_verify = detectImportOptions(status_csv_path);
    opts_verify.VariableTypes = {'string', 'string', 'string'};
    verify_table = readtable(status_csv_path, opts_verify);
    
    % Check if the specific IDs we just grabbed are actually marked 'in_progress' on disk
    verify_statuses = verify_table.preprocessing_status(selected_indices);
    
    if ~all(strcmp(verify_statuses, 'in_progress'))
        error('CRITICAL ERROR: File system write verification failed. The CSV on disk did not update correctly.');
    end
    
    fprintf('Batch selected and verified on disk: %d subjects.\n', num_to_grab);

catch ME
    % If anything goes wrong, delete lock and rethrow error
    if exist(lock_file_path, 'dir')
        rmdir(lock_file_path, 's');
    end
    rethrow(ME);
end

% --- 4. RELEASE LOCK ---
if exist(lock_file_path, 'dir')
    rmdir(lock_file_path, 's');
end

% --- 5. FILTER SUBJECT LIST FOR PROCESSING LOOP ---
% Edited by Ana: Filtering subjects instead of files. cellstr() because readtable
% gives back a string array and ismember silently returns nothing on a type mismatch.
subjects_to_process = subjects(ismember({subjects.id}, cellstr(selected_ids)));

if isempty(subjects_to_process)
    missing_id_list = strjoin(cellstr(selected_ids), ', ');
    error_msg = sprintf(['\n\n!!! CRITICAL ERROR !!!\n' ...
        'The following IDs were selected from the eeg_data_processing_status CSV file and marked as "in_progress", ' ...
        'but no complete set of .vhdr files was found in the source directory.\n\n' ...
        'MISSING IDs: %s\n\n' ...
        '--- MANUAL ACTION REQUIRED ---\n' ...
        '1. Open the file: %s\n' ...
        '2. Locate the IDs listed above.\n' ...
        '3. Manually change their status back to "not_started".\n' ...
        '4. Verify why the .vhdr files are missing and fix the issue.\n'], ...
        missing_id_list, status_csv_name);
    error(error_msg);
end

end  % Edited by Ana: end of the run_local / HPC split opened above

%% Check whether EEGLAB and all necessary plugins are in Matlab path.
if exist('eeglab','file')==0
    error(['Please make sure EEGLAB is on your Matlab path. Please see EEGLAB' ...
        'wiki page for download and instalation instructions']);
end

if exist('pop_firws', 'file')==0
    error(['Please make sure  "firfilt" plugin is in EEGLAB plugin folder and on Matlab path.' ...
        ' Please see EEGLAB wiki page for download and instalation instructions of plugins.']);
end

if exist('channel_properties', 'file')==0
    error(['Please make sure "FASTER" plugin is in EEGLAB plugin folder and on Matlab path.' ...
        ' Please see EEGLAB wiki page for download and instalation instructions of plugins.']);
end

if exist('ADJUST', 'file')==0
    error(['Please make sure you download modified "ADJUST" plugin from GitHub (link is in MADE manuscript)' ...
        ' and ADJUST is in EEGLAB plugin folder and on Matlab path.']);
end

%% Create output folders to save data
if save_interim_result == 1
    if exist([output_location filesep 'filtered_data'], 'dir') == 0
        mkdir([output_location filesep 'filtered_data'])
    end
    if exist([output_location filesep 'ica_data'], 'dir') == 0
        mkdir([output_location filesep 'ica_data'])
    end
end
if exist([output_location filesep 'processed_data'], 'dir') == 0
    mkdir([output_location filesep 'processed_data'])
end

batch_temp_dir = [output_location filesep 'temp_batch_results'];
if ~exist(batch_temp_dir, 'dir')
    mkdir(batch_temp_dir)
end

%% Initialize output variables
reference_used_for_faster=[]; % reference channel used for running faster to identify bad channel/s
faster_bad_channels=[]; % number of bad channel/s identified by faster
ica_preparation_bad_channels=[]; % number of bad channel/s due to channel/s exceeding xx% of artifacted epochs
length_ica_data=[]; % length of data (in second) fed into ICA decomposition
total_ICs=[]; % total independent components (ICs)
ICs_removed=[]; % number of artifacted ICs
total_epochs_before_artifact_rejection=[];
total_epochs_after_artifact_rejection=[];
total_channels_interpolated=[]; % total_channels_interpolated=faster_bad_channels+ica_preparation_bad_channels
rest_bounds=[];

%% Loop over all data files

% switch to output directory
cd(output_location);

% Edited by Ana: num_workers is set at the top -- 0 locally so it runs serially and
% I can actually debug it, full pool on the HPC.
parfor (subject = 1:length(subjects_to_process), num_workers)

    %% Initialize EEG structurem, output variables, and report table
    EEG=[]; %initialize eeg structure
    report_row = []; %report_row is a table that will be created and writen to disk (appended) after processing completes for this participant
    reference_used_for_faster=[]; % reference channel used for running faster to identify bad channel/s
    faster_bad_channels=[]; % number of bad channel/s identified by faster
    ica_preparation_bad_channels=[]; % number of bad channel/s due to channel/s exceeding xx% of artifacted epochs
    length_ica_data=[]; % length of data (in second) fed into ICA decomposition
    total_ICs=[]; % total independent components (ICs)
    ICs_removed=[]; % number of artifacted ICs
    total_epochs_before_artifact_rejection=[];
    total_epochs_after_artifact_rejection=[];
    total_channels_interpolated=[]; % total_channels_interpolated=faster_bad_channels+ica_preparation_bad_channels
    % Edited by Ana: parfor clears everything at the start of each iteration, so
    % these have to be declared in here too, not just above the loop.
    rest_epochs_per_period=[];
    rest_epochs_before_rejection=[];
    channels_analysed=[];
    rest_bounds=[];

    % Edited by Ana: One entry per subject, holding the 4 recordings in order.
    current_sub_id = subjects_to_process(subject).id;
    subj_files     = subjects_to_process(subject).files;
    out_basename   = ['sub-' current_sub_id '_resting'];
    % Edited by Ana: Little trick so I don't have to touch the ~20 strrep() save
    % calls below. They all do strrep(subj_filename_full, subj_ext, '_something.set'),
    % so feeding them these two gives sub-XXXXXX_resting_something.set for free.
    subj_ext           = '.set';
    subj_filename_full = [out_basename subj_ext];

    fprintf('\n\n\n*** Processing subject %d (sub-%s) ***\n\n\n', subject, current_sub_id);
    
    %% --- EXTRACT ID & START ERROR HANDLING ---
    % Get the ID for the current file to use in status updates
    current_file_tokens = regexp(subj_filename_full, 'sub-(\d+)', 'tokens');
    current_sub_id = current_file_tokens{1}{1};


    try % Start of safety block

        %% STEP 1: Import EEG data file and relevant information

        % Edited by Ana: Load all 4 resting recordings and stick them together in
        % order (baseline, afterflanker6, 9, 12). pop_mergeset puts a boundary event
        % at each junction and shifts the marker latencies for us.
        EEG_runs = cell(1, numel(subj_files));
        for k = 1:numel(subj_files)
            [fp, fn, fe] = fileparts(subj_files{k});
            EEG_runs{k} = eeg_checkset(pop_loadbv(fp, [fn fe]));
        end

        EEG = EEG_runs{1};
        for k = 2:numel(EEG_runs)
            EEG = pop_mergeset(EEG, EEG_runs{k});
        end
        EEG = eeg_checkset(EEG);

        %% STEP 3: Adjust stim/response related time offset
        % Edited by Ana: Commented out STEP 3 (stim/response time offset). See note at
        % adjust_time_offset above -- not relevant for resting data, and parfor
        % errors on the deleted variables even inside a branch that never runs.
        %if adjust_time_offset==1
        %    % adjust face stimulus time offset in the feedback task
        %    if face_stim_in_fb_timeOffset~=0
        %        for sto=1:length(EEG.event)
        %            for sm=1:length(face_stim_marker_in_fb)
        %                 if strcmp(EEG.event(sto).type, face_stim_marker_in_fb{sm})
        %                     EEG.event(sto).latency=EEG.event(sto).latency+(face_stim_in_fb_timeOffset/1000)*EEG.srate;
        %                 end
        %             end
        %         end
        %     end
        %     % adjust the feedback circle stimulus time offset
        %     if feedback_stim_in_fb_timeOffset~=0
        %         for sto=1:length(EEG.event)
        %             for sm=1:length(fb_stim_marker_in_fb)
        %                 if strcmp(EEG.event(sto).type, fb_stim_marker_in_fb{sm})
        %                     EEG.event(sto).latency=EEG.event(sto).latency+(feedback_stim_in_fb_timeOffset/1000)*EEG.srate;
        %                 end
        %             end
        %         end
        %     end
        %     % adjust the face stimulus time offset in the memory task
        %     if face_stim_in_mem_timeOffset~=0
        %         for sto=1:length(EEG.event)
        %             for sm=1:length(face_stim_marker_in_mem)
        %                 if strcmp(EEG.event(sto).type, face_stim_marker_in_mem{sm})
        %                     EEG.event(sto).latency=EEG.event(sto).latency+(face_stim_in_mem_timeOffset/1000)*EEG.srate;
        %                 end
        %             end
        %         end
        %     end
        %     % adjust response time offset in the feedback task
        %     if response_in_fb_timeOffset~=0
        %         for rto=1:length(EEG.event)
        %             for rm=1:length(response_markers_in_fb)
        %                 if strcmp(EEG.event(rto).type, response_markers_in_fb{rm})
        %                     EEG.event(rto).latency=EEG.event(rto).latency-(response_in_fb_timeOffset/1000)*EEG.srate;
        %                 end
        %             end
        %         end
        %     end
        % 
        %     % adjust response time offset in the memory task
        %     if response_in_mem_timeOffset~=0
        %         for rto=1:length(EEG.event)
        %             for rm=1:length(response_markers_in_mem)
        %                 if strcmp(EEG.event(rto).type, response_markers_in_mem{rm})
        %                     EEG.event(rto).latency=EEG.event(rto).latency-(response_in_mem_timeOffset/1000)*EEG.srate;
        %                 end
        %             end
        %         end
        %     end
        % end

        %% STEP 4: Change sampling rate
        if down_sample==1
            if floor(sampling_rate) > EEG.srate
                error ('Sampling rate cannot be higher than recorded sampling rate');
            elseif floor(sampling_rate) ~= EEG.srate
                EEG = pop_resample( EEG, sampling_rate);
                EEG = eeg_checkset( EEG );
            end
        end

        % Edited by Ana: MFE removed a sync channel (65) and GSR (64) by index.
        % We have no sync channel, and GSR is channel 32 in our cap. Finding it by
        % label instead of index so this doesn't silently grab the wrong channel.
        gsr_idx = find(strcmp({EEG.chanlocs.labels}, 'GSR'));
        gsrChan = EEG.data(gsr_idx, :); % Copies the gsr channel
        EEG = pop_select( EEG,'nochannel', gsr_idx); % excludes the gsr channel from the original EEG data
        EEG = eeg_checkset( EEG );

        % load in bvef custom locs file and copy chaninfo from custom locs to eeg structure
        newChanlocs = loadbvef(channel_locations);

        % delete ground from newChanLocs
        modNewChanlocs = newChanlocs(2:end);

        % Edited by Ana: Our cap file lists Cz in its physical spot in the montage
        % (24th) instead of first, so the zeroed reference row has to be inserted
        % there rather than at row 1 like in MFE. Looking up the index instead of
        % hardcoding 24, so this still works if the cap file ever changes.
        ref_idx = find(strcmp({modNewChanlocs.labels}, 'Cz'));

        % add in ref channels
        origData = EEG.data;
        [origData_NumRows, origData_NumCols] = size(origData);
        EEG.data = NaN(origData_NumRows+1, origData_NumCols);
        EEG.data(1:ref_idx-1, :)   = origData(1:ref_idx-1, :); % channels before Cz
        EEG.data(ref_idx, :)       = 0;                        % add ref as zeros
        EEG.data(ref_idx+1:end, :) = origData(ref_idx:end, :);  % channels after Cz

        % replace chanlocs with
        EEG.chanlocs = modNewChanlocs;
        EEG = eeg_checkset( EEG ); %will correct the nbchan field in EEG struct to reflect changes

        % Check whether the channel locations were properly imported. The EEG signals and channel numbers should be same.
        if size(EEG.data, 1) ~= length(EEG.chanlocs)
            error('The size of the data does not match with channel numbers.');
        end
        %% STEP 1b: convert all type field markers to string (if not already)

        %loop through all the type markes, if numeric, convert to string
        % (Given that this script assumes that "type" field markers are strings, we need to
        % convert all type field markers to string, in case they are not
        % already)
        for atm=1:length({EEG.event.type})
            if isnumeric(EEG.event(atm).type)
                EEG.event(atm).type = num2str(EEG.event(atm).type);
            end
        end


        %% STEP 5: Delete outer layer of channels
        chans_labels=cell(1,EEG.nbchan);
        for i=1:EEG.nbchan
            chans_labels{i}= EEG.chanlocs(i).labels;
        end

        if delete_outerlayer==1
            [chans,chansidx] = ismember(outerlayer_channel, chans_labels);
            outerlayer_channel_idx = chansidx(chansidx ~= 0);
            if isempty(outerlayer_channel_idx)==1
                error(['None of the outer layer channels present in channel locations of data.'...
                    ' Make sure outer layer channels are present in channel labels of data (EEG.chanlocs.labels).']);
            else
                EEG = pop_select( EEG,'nochannel', outerlayer_channel_idx);
                EEG = eeg_checkset( EEG );
            end
        end

        %% STEP 6: Filter data
        % Calculate filter order using the formula: m = dF / (df / fs), where m = filter order,
        % df = transition band width, dF = normalized transition width, fs = sampling rate
        % dF is specific for the window type. Hamming window dF = 3.3

        high_transband = highpass; % high pass transition band
        low_transband = 10; % low pass transition band

        hp_fl_order = 3.3 / (high_transband / EEG.srate);
        lp_fl_order = 3.3 / (low_transband / EEG.srate);

        % Round filter order to next higher even integer. Filter order is always even integer.
        if mod(floor(hp_fl_order),2) == 0
            hp_fl_order=floor(hp_fl_order);
        elseif mod(floor(hp_fl_order),2) == 1
            hp_fl_order=floor(hp_fl_order)+1;
        end

        if mod(floor(lp_fl_order),2) == 0
            lp_fl_order=floor(lp_fl_order)+2;
        elseif mod(floor(lp_fl_order),2) == 1
            lp_fl_order=floor(lp_fl_order)+1;
        end

        % Calculate cutoff frequency
        high_cutoff = highpass/2;
        low_cutoff = lowpass + (low_transband/2);

        % Performing high pass filtering
        EEG = eeg_checkset( EEG );
        EEG = pop_firws(EEG, 'fcutoff', high_cutoff, 'ftype', 'highpass', 'wtype', 'hamming', 'forder', hp_fl_order, 'minphase', 0);
        EEG = eeg_checkset( EEG );

        % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %

        % pop_firws() - filter window type hamming ('wtype', 'hamming')
        % pop_firws() - applying zero-phase (non-causal) filter ('minphase', 0)

        % Performing low pass filtering
        EEG = eeg_checkset( EEG );
        EEG = pop_firws(EEG, 'fcutoff', low_cutoff, 'ftype', 'lowpass', 'wtype', 'hamming', 'forder', lp_fl_order, 'minphase', 0);
        EEG = eeg_checkset( EEG );

        % pop_firws() - transition band width: 10 Hz
        % pop_firws() - filter window type hamming ('wtype', 'hamming')
        % pop_firws() - applying zero-phase (non-causal) filter ('minphase', 0)

        %% STEP 7: Run faster to find bad channels
        % First check whether reference channel (i.e. zeroed channels) is present in data
        % reference channel is needed to run faster
        ref_chan=[]; FASTbadChans=[]; all_chan_bad_FAST=0;
        ref_chan=find(any(EEG.data, 2)==0);
        if numel(ref_chan)>1
            error(['There are more than 1 zeroed channel (i.e. zero value throughout recording) in data.'...
                ' Only reference channel should be zeroed channel. Delete the zeroed channel/s which is not reference channel.']);
        elseif numel(ref_chan)==1
            list_properties = channel_properties(EEG, 1:EEG.nbchan, ref_chan); % run faster
            FASTbadIdx=min_z(list_properties);
            FASTbadChans=find(FASTbadIdx==1);
            FASTbadChans=FASTbadChans(FASTbadChans~=ref_chan);
            reference_used_for_faster={EEG.chanlocs(ref_chan).labels};
            % EEG = pop_select( EEG,'nochannel', ref_chan); % a bug [kia
            % removed it as George said]
            EEG = eeg_checkset(EEG);
            channels_analysed=EEG.chanlocs; % keep full channel locations to use later for interpolation of bad channels
        elseif numel(ref_chan)==0
            warning('Reference channel is not present in data. channel 1 will be used as reference channel.');
            ref_chan=find(strcmp({EEG.chanlocs.labels}, '1')); % find Cz channel index
            EEG_copy=[];
            EEG_copy=EEG; % make a copy of the dataset
            EEG_copy = pop_reref( EEG_copy, ref_chan,'keepref','on'); % rerefer to Cz in copied dataset
            EEG_copy = eeg_checkset(EEG_copy);
            list_properties = channel_properties(EEG_copy, 1:EEG_copy.nbchan, ref_chan); % run faster on copied dataset
            FASTbadIdx=min_z(list_properties);
            FASTbadChans=find(FASTbadIdx==1);
            channels_analysed=EEG.chanlocs;
            reference_used_for_faster={EEG.chanlocs(ref_chan).labels};
        end

        % If FASTER identifies all channels as bad channels, save the dataset
        % at this stage and ignore the remaining of the preprocessing.
        if numel(FASTbadChans)==EEG.nbchan || numel(FASTbadChans)+1==EEG.nbchan
            all_chan_bad_FAST=1;
            warning(['No usable data for datafile', subj_filename_full]);
            if output_format==1
                EEG = eeg_checkset(EEG);
                EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels'));
                EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
            elseif output_format==2
                % Construct the full path first for clarity
                final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels.mat'));
                parsafe_save_eeg(final_mat_path, EEG); % save .mat format
            end
        else
            % Reject channels that are bad as identified by Faster
            EEG = pop_select( EEG,'nochannel', FASTbadChans);
            EEG = eeg_checkset(EEG);
            if numel(ref_chan)==1
                ref_chan=find(any(EEG.data, 2)==0);
                EEG = pop_select( EEG,'nochannel', ref_chan); % remove reference channel
            end
        end

        if numel(FASTbadChans)==0
            faster_bad_channels='0';
        else
            faster_bad_channels=num2str(FASTbadChans');
        end

        if all_chan_bad_FAST==1
            faster_bad_channels='0';
            ica_preparation_bad_channels='0';
            length_ica_data=0;
            total_ICs=0;
            ICs_removed='0';
            total_epochs_before_artifact_rejection=0;
            total_epochs_after_artifact_rejection=0;
            total_channels_interpolated=0;

            % SAVE TEMP FILE
            save_batch_result(batch_temp_dir, current_sub_id, 'failed_all_channels_bad_FASTER', []);
            

            continue % ignore rest of the processing and go to next subject
        end

        %% Save data after running filter and FASTER function, if saving interim results was preferred
        if save_interim_result ==1
            if output_format==1
                EEG = eeg_checkset( EEG );
                EEG = pop_editset(EEG, 'setname', strrep(subj_filename_full, subj_ext, '_filtered_data'));
                EEG = pop_saveset( EEG,'filename',strrep(subj_filename_full, subj_ext, '_filtered_data.set'),'filepath', [output_location filesep 'filtered_data' filesep]); % save .set format
            elseif output_format==2
                % Construct the full path first for clarity
                final_mat_path = fullfile(output_location, 'filtered_data', strrep(subj_filename_full, subj_ext, '_filtered_data.mat'));
                parsafe_save_eeg(final_mat_path, EEG); % save .mat format
            end
        end

        %% STEP 8: Prepare data for ICA
        EEG_copy=[];
        EEG_copy=EEG; % make a copy of the dataset
        EEG_copy = eeg_checkset(EEG_copy);

        % Perform 1Hz high pass filter on copied dataset
        transband = 1;
        fl_cutoff = transband/2;
        fl_order = 3.3 / (transband / EEG.srate);

        if mod(floor(fl_order),2) == 0
            fl_order=floor(fl_order);
        elseif mod(floor(fl_order),2) == 1
            fl_order=floor(fl_order)+1;
        end

        EEG_copy = pop_firws(EEG_copy, 'fcutoff', fl_cutoff, 'ftype', 'highpass', 'wtype', 'hamming', 'forder', fl_order, 'minphase', 0);
        EEG_copy = eeg_checkset(EEG_copy);

        % Create 1 second epoch
        EEG_copy=eeg_regepochs(EEG_copy,'recurrence', 1, 'limits',[0 1], 'rmbase', [NaN], 'eventtype', '999'); % insert temporary marker 1 second apart and create epochs
        EEG_copy = eeg_checkset(EEG_copy);

        % Find bad epochs and delete them from dataset
        vol_thrs = [-1000 1000]; % [lower upper] threshold limit(s) in mV.
        emg_thrs = [-100 30]; % [lower upper] threshold limit(s) in dB.
        emg_freqs_limit = [20 40]; % [lower upper] frequency limit(s) in Hz.

        % Find channel/s with xx% of artifacted 1-second epochs and delete them
        chanCounter = 1; ica_prep_badChans = [];
        numEpochs =EEG_copy.trials; % find the number of epochs
        all_bad_channels=0;

        for ch=1:EEG_copy.nbchan
            % Find artifaceted epochs by detecting outlier voltage
            EEG_copy = pop_eegthresh(EEG_copy,1, ch, vol_thrs(1), vol_thrs(2), EEG_copy.xmin, EEG_copy.xmax, 0, 0);
            EEG_copy = eeg_checkset( EEG_copy );

            % 1         : data type (1: electrode, 0: component)
            % 0         : display with previously marked rejections? (0: no, 1: yes)
            % 0         : reject marked trials? (0: no (but store the  marks), 1:yes)

            % Find artifaceted epochs by using thresholding of frequencies in the data.
            % this method mainly rejects muscle movement (EMG) artifacts
            EEG_copy = pop_rejspec( EEG_copy, 1,'elecrange',ch ,'method','fft','threshold', emg_thrs, 'freqlimits', emg_freqs_limit, 'eegplotplotallrej', 0, 'eegplotreject', 0);

            % method                : method to compute spectrum (fft)
            % threshold             : [lower upper] threshold limit(s) in dB.
            % freqlimits            : [lower upper] frequency limit(s) in Hz.
            % eegplotplotallrej     : 0 = Do not superpose rejection marks on previous marks stored in the dataset.
            % eegplotreject         : 0 = Do not reject marked trials (but store the  marks).

            % Find number of artifacted epochs
            EEG_copy = eeg_checkset( EEG_copy );
            EEG_copy = eeg_rejsuperpose( EEG_copy, 1, 1, 1, 1, 1, 1, 1, 1);
            artifacted_epochs=EEG_copy.reject.rejglobal;

            % Find bad channel / channel with more than 20% artifacted epochs
            if sum(artifacted_epochs) > (numEpochs*20/100)
                ica_prep_badChans(chanCounter) = ch;
                chanCounter=chanCounter+1;
            end
        end

        % If all channels are bad, save the dataset at this stage and ignore the remaining of the preprocessing.
        if numel(ica_prep_badChans)==EEG.nbchan || numel(ica_prep_badChans)+1==EEG.nbchan
            all_bad_channels=1;
            warning(['No usable data for datafile', subj_filename_full]);
            if output_format==1
                EEG = eeg_checkset(EEG);
                EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels'));
                EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
            elseif output_format==2
                % Construct the full path first for clarity
                final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_channels.mat'));
                parsafe_save_eeg(final_mat_path, EEG); % save .mat format
                
            end

        else
            % Reject bad channel - channel with more than 20% artifacted epochs
            EEG_copy = pop_select( EEG_copy,'nochannel', ica_prep_badChans);
            EEG_copy = eeg_checkset(EEG_copy);
        end

        if numel(ica_prep_badChans)==0
            ica_preparation_bad_channels='0';
        else
            ica_preparation_bad_channels=num2str(ica_prep_badChans);
        end

        if all_bad_channels == 1
            length_ica_data=0;
            total_ICs=0;
            ICs_removed='0';
            total_epochs_before_artifact_rejection=0;
            total_epochs_after_artifact_rejection=0;
            total_channels_interpolated=0;

            % SAVE TEMP FILE
            save_batch_result(batch_temp_dir, current_sub_id, 'failed_all_channels_rejected_preICA', []);

            continue % ignore rest of the processing and go to next datafile
        end

        % Find the artifacted epochs across all channels and reject them before doing ICA.
        EEG_copy = pop_eegthresh(EEG_copy,1, 1:EEG_copy.nbchan, vol_thrs(1), vol_thrs(2), EEG_copy.xmin, EEG_copy.xmax,0,0);
        EEG_copy = eeg_checkset(EEG_copy);

        % 1         : data type (1: electrode, 0: component)
        % 0         : display with previously marked rejections? (0: no, 1: yes)
        % 0         : reject marked trials? (0: no (but store the  marks), 1:yes)

        % Find artifaceted epochs by using power threshold in 20-40Hz frequency band.
        % This method mainly rejects muscle movement (EMG) artifacts.
        EEG_copy = pop_rejspec(EEG_copy, 1,'elecrange', 1:EEG_copy.nbchan, 'method', 'fft', 'threshold', emg_thrs ,'freqlimits', emg_freqs_limit, 'eegplotplotallrej', 0, 'eegplotreject', 0);

        % method                : method to compute spectrum (fft)
        % threshold             : [lower upper] threshold limit(s) in dB.
        % freqlimits            : [lower upper] frequency limit(s) in Hz.
        % eegplotplotallrej     : 0 = Do not superpose rejection marks on previous marks stored in the dataset.
        % eegplotreject         : 0 = Do not reject marked trials (but store the  marks).

        % Find the number of artifacted epochs and reject them
        EEG_copy = eeg_checkset(EEG_copy);
        EEG_copy = eeg_rejsuperpose(EEG_copy, 1, 1, 1, 1, 1, 1, 1, 1);
        reject_artifacted_epochs=EEG_copy.reject.rejglobal;
        EEG_copy = pop_rejepoch(EEG_copy, reject_artifacted_epochs, 0);

        %% STEP 9: Run ICA
        length_ica_data=EEG_copy.trials; % length of data (in second) fed into ICA
        EEG_copy = eeg_checkset(EEG_copy);
        EEG_copy = pop_runica(EEG_copy, 'icatype', 'runica', 'extended', 1, 'stop', 1E-7, 'interupt','off');

        % Find the ICA weights that would be transferred to the original dataset
        ICA_WINV=EEG_copy.icawinv;
        ICA_SPHERE=EEG_copy.icasphere;
        ICA_WEIGHTS=EEG_copy.icaweights;
        ICA_CHANSIND=EEG_copy.icachansind;

        % If channels were removed from copied dataset during preparation of ica, then remove
        % those channels from original dataset as well before transferring ica weights.
        EEG = eeg_checkset(EEG);
        EEG = pop_select(EEG,'nochannel', ica_prep_badChans);

        % Transfer the ICA weights of the copied dataset to the original dataset
        EEG.icawinv=ICA_WINV;
        EEG.icasphere=ICA_SPHERE;
        EEG.icaweights=ICA_WEIGHTS;
        EEG.icachansind=ICA_CHANSIND;
        EEG = eeg_checkset(EEG);

        %% STEP 10: Run adjust to find artifacted ICA components
        badICs=[]; EEG_copy =[];
        EEG_copy = EEG;
        EEG_copy = eeg_regepochs(EEG_copy,'recurrence', 1, 'limits',[0 1], 'rmbase', [NaN], 'eventtype', '999'); % insert temporary marker 1 second apart and create epochs
        EEG_copy = eeg_checkset(EEG_copy);

        if save_interim_result==1
            badICs = adjusted_ADJUST(EEG_copy, [[output_location filesep 'ica_data' filesep] strrep(subj_filename_full, subj_ext, '_adjust_report')]);
        else
            badICs = adjusted_ADJUST(EEG_copy, [[output_location filesep 'processed_data' filesep] strrep(subj_filename_full, subj_ext, '_adjust_report')]);
        end
        close all;



        % Mark the bad ICs found by ADJUST
        for ic=1:length(badICs)
            EEG.reject.gcompreject(1, badICs(ic))=1;
            EEG = eeg_checkset(EEG);
        end
        total_ICs=size(EEG.icasphere, 1);
        if numel(badICs)==0
            ICs_removed='0';
        else
            ICs_removed=num2str(double(badICs));
        end

        %% Save dataset after ICA, if saving interim results was preferred
        if save_interim_result==1
            if output_format==1
                EEG = eeg_checkset(EEG);
                EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_ica_data'));
                EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_ica_data.set'),'filepath', [output_location filesep 'ica_data' filesep ]); % save .set format
            elseif output_format==2
                % Construct the full path first for clarity
                final_mat_path = fullfile(output_location, 'ica_data', strrep(subj_filename_full, subj_ext, '_ica_data.mat'));
                parsafe_save_eeg(final_mat_path, EEG); % save .mat format
            end
        end

        % Ran up to here....

        % no manual review/selection of ica artifact performed...



        %% STEP 11: Remove artifacted ICA components from data
        all_bad_ICs=0;
        ICs2remove=find(EEG.reject.gcompreject); % find ICs to remove

        % If all ICs and bad, save data at this stage and ignore rest of the preprocessing for this subject.
        if numel(ICs2remove)==total_ICs
            all_bad_ICs=1;
            warning(['No usable data for datafile', subj_filename_full]);
            if output_format==1
                EEG = eeg_checkset(EEG);
                EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_ICs'));
                EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_ICs.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
            elseif output_format==2
                % Construct the full path first for clarity
                final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_ICs.mat'));
                parsafe_save_eeg(final_mat_path, EEG); % save .mat format
            end
        else
            EEG = eeg_checkset( EEG );
            EEG = pop_subcomp( EEG, ICs2remove, 0); % remove ICs from dataset
        end

        if all_bad_ICs==1
            total_epochs_before_artifact_rejection=0;
            total_epochs_after_artifact_rejection=0;
            total_channels_interpolated=0;

            % SAVE TEMP FILE
            save_batch_result(batch_temp_dir, current_sub_id, 'failed_all_ICs_rejected', []);

            continue % ignore rest of the processing and go to next datafile
        end

        %% STEP 12: Segment data into fixed length epochs

        % Edited by Ana: Grab the resting window boundaries while the data is still
        % continuous. pop_mergeset shifts EEG.event latencies into the merged timeline
        % but leaves EEG.urevent latencies at their original per-recording values, so
        % urevent can't be trusted for this -- it made every window after baseline
        % point at the wrong place.
        rest_bounds = nan(size(rest_windows,1), 2);
        for w = 1:size(rest_windows,1)
            i0 = find(strcmp({EEG.event.type}, rest_windows{w,2}));
            i1 = find(strcmp({EEG.event.type}, rest_windows{w,3}));
            if numel(i0)==1 && numel(i1)==1 && EEG.event(i1).latency > EEG.event(i0).latency
                rest_bounds(w,:) = [EEG.event(i0).latency, EEG.event(i1).latency];
            else
                warning('Marker problem for resting period %s', rest_windows{w,1});
            end
        end
        
        % Edited by Ana: Removed MFE's trial-labeling script since it doesn't apply (no
        % trials to label.) The equivalent step for STIM is the marker labeling inside
        % the resting branch below, which has to run while the data is
        % still continuous.
        
        if epoch_data==1
            if task_eeg ==1 % task eeg
                EEG = eeg_checkset(EEG);
                EEG = pop_epoch(EEG, task_event_markers, task_epoch_length, 'epochinfo', 'yes');
            elseif task_eeg==0 % resting eeg
                % Edited by Ana: eeg_regepochs() inserts the dummy markers and epochs in
                % one go, which leaves no point where I can tag them while latencies are
                % still continuous. So I place the markers myself here, label them below,
                % and let pop_epoch cut them -- same result, but the tags survive the
                % epochs that pop_epoch drops at the merge boundaries.
                if overlap_epoch==1
                    step_samps = round((rest_epoch_length/2) * EEG.srate);
                else
                    step_samps = round(rest_epoch_length * EEG.srate);
                end
                win_samps = round(rest_epoch_length * EEG.srate);

                onsets = 1 : step_samps : (EEG.pnts - win_samps);
                EEG = eeg_addnewevents(EEG, {onsets}, dummy_events);
                EEG = eeg_checkset(EEG, 'eventconsistency');

                % Edited by Ana: Tag each dummy marker with its resting period while
                % latencies are still in the merged continuous timeline.
                [EEG, rest_epochs_per_period] = label_rest_epochs(EEG, rest_windows, rest_bounds, rest_epoch_length);
                % Edited by Ana: epoch on all five codes, not just '999' -- the
                % resting markers have been rewritten to 111/222/333/444 by now.
                EEG = pop_epoch(EEG, epoch_markers, [0 rest_epoch_length], 'epochinfo', 'yes');
                EEG = eeg_checkset(EEG);
            end
        end

        total_epochs_before_artifact_rejection=EEG.trials;
        % Edited by Ana: The line above now counts the whole session, task included,
        % so it says nothing about resting data quality. Keeping a separate count.
        rest_epochs_before_rejection = sum(rest_epochs_per_period);

        %% STEP 13: Remove baseline
        if remove_baseline==1
            EEG = eeg_checkset( EEG );
            EEG = pop_rmbase( EEG, baseline_window);
        end

        %% STEP 14: Artifact rejection
        all_bad_epochs=0;
        if voltthres_rejection==1 % check voltage threshold rejection
            if interp_epoch==1 % check epoch level channel interpolation
                chans=[]; chansidx=[];chans_labels2=[];
                chans_labels2=cell(1,EEG.nbchan);
                for i=1:EEG.nbchan
                    chans_labels2{i}= EEG.chanlocs(i).labels;
                end
                [chans,chansidx] = ismember(frontal_channels, chans_labels2);
                frontal_channels_idx = chansidx(chansidx ~= 0);
                badChans = zeros(EEG.nbchan, EEG.trials);
                badepoch=zeros(1, EEG.trials);
                if isempty(frontal_channels_idx)==1 % check whether there is any frontal channel in dataset to check
                    warning('No frontal channels from the list present in the data. Only epoch interpolation will be performed.');
                else
                    % find artifaceted epochs by detecting outlier voltage in the specified channels list and remove epoch if artifacted in those channels
                    for ch =1:length(frontal_channels_idx)
                        EEG = pop_eegthresh(EEG,1, frontal_channels_idx(ch), volt_threshold(1), volt_threshold(2), EEG.xmin, EEG.xmax,0,0);
                        EEG = eeg_checkset( EEG );
                        EEG = eeg_rejsuperpose( EEG, 1, 1, 1, 1, 1, 1, 1, 1);
                        badChans(ch,:) = EEG.reject.rejglobal;
                    end

                    for ii=1:size(badChans, 2)
                        badepoch(ii)=sum(badChans(:,ii)); % If any frontal channel was bad in this epoch, the sum will be > 0.
                    end
                    badepoch=logical(badepoch); % Any nonzero element is converted to logical 1 (true) and zeros are converted to logical 0 (false).
                end

                % If all epochs are artifacted, save the dataset and ignore rest of the preprocessing for this subject.
                if sum(badepoch)==EEG.trials || sum(badepoch)+1==EEG.trials
                    all_bad_epochs=1;
                    warning(['No usable data for datafile', subj_filename_full]);
                    if output_format==1
                        EEG = eeg_checkset(EEG);
                        EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epoch'));
                        EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epoch.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
                    elseif output_format==2
                        % Construct the full path first for clarity
                        final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs.mat'));
                        parsafe_save_eeg(final_mat_path, EEG); % save .mat format

                    end
                else % If there is still usable data (i.e., not every single epoch was marked as bad),
                    % physically delete the epochs containing frontal artifacts from the dataset.
                    EEG = pop_rejepoch( EEG, badepoch, 0);
                    EEG = eeg_checkset(EEG);
                end

                if all_bad_epochs==1
                    warning(['No usable data for datafile', subj_filename_full]);
                else % If there is still usable data (i.e., not every single epoch was marked as bad),
                    % Interpolate artifacted data for all remaining channels
                    badChans = zeros(EEG.nbchan, EEG.trials);
                    % Find artifacted epochs by detecting outlier voltage but don't remove
                    for ch=1:EEG.nbchan
                        EEG = pop_eegthresh(EEG,1, ch, volt_threshold(1), volt_threshold(2), EEG.xmin, EEG.xmax,0,0);
                        EEG = eeg_checkset(EEG);
                        EEG = eeg_rejsuperpose(EEG, 1, 1, 1, 1, 1, 1, 1, 1);
                        badChans(ch,:) = EEG.reject.rejglobal; % a matrix of zeros and ones
                    end
                    tmpData = zeros(EEG.nbchan, EEG.pnts, EEG.trials);
                    for e = 1:EEG.trials
                        % Initialize variables EEGe and EEGe_interp;
                        EEGe = []; EEGe_interp = []; badChanNum = [];
                        % Select only this epoch (e)
                        EEGe = pop_selectevent( EEG, 'epoch', e, 'deleteevents', 'off', 'deleteepochs', 'on', 'invertepochs', 'off'); % Creates a temporary mini-dataset containing only the current epoch e.
                        badChanNum = find(badChans(:,e)==1); % find which channels are bad (in terms of threshold) for this epoch
                        EEGe_interp = eeg_interp(EEGe,badChanNum); % interpolate the bad channels for this epoch
                        tmpData(:,:,e) = EEGe_interp.data; % store interpolated data into matrix
                    end
                    EEG.data = tmpData; % now that all of the epochs have been interpolated, write the data back to the main file

                    % If more than 10% of channels in an epoch were interpolated, reject that epoch
                    % Kia: Note this is 10% of the remaining channels (after
                    % deleting channels in FASTER and preICA stages) not 10% of
                    % the initial number of channels.
                    badepoch=zeros(1, EEG.trials);
                    for ei=1:EEG.trials
                        NumbadChan = badChans(:,ei); % find how many channels are bad in an epoch
                        if sum(NumbadChan) > round((10/100)*EEG.nbchan)% check if more than 10% are bad
                            badepoch (ei)= sum(NumbadChan);
                        end
                    end
                    badepoch=logical(badepoch);
                end
                % If all epochs are artifacted, save the dataset and ignore rest of the preprocessing for this subject.
                if sum(badepoch)==EEG.trials || sum(badepoch)+1==EEG.trials
                    all_bad_epochs=1;
                    warning(['No usable data for datafile', subj_filename_full]);
                    if output_format==1
                        EEG = eeg_checkset(EEG);
                        EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs'));
                        EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
                    elseif output_format==2
                        % Construct the full path first for clarity
                        final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs.mat'));
                        parsafe_save_eeg(final_mat_path, EEG); % save .mat format
                    end
                else % if there are good epochs left, only remove the bad epochs
                    EEG = pop_rejepoch(EEG, badepoch, 0);
                    EEG = eeg_checkset(EEG);
                end
            else % if no epoch level channel interpolation
                EEG = pop_eegthresh(EEG, 1, (1:EEG.nbchan), volt_threshold(1), volt_threshold(2), EEG.xmin, EEG.xmax, 0, 0);
                EEG = eeg_checkset(EEG);
                EEG = eeg_rejsuperpose( EEG, 1, 1, 1, 1, 1, 1, 1, 1);
            end % end of epoch level channel interpolation if statement

            % If all epochs are artifacted, save the dataset and ignore rest of the preprocessing for this subject.
            if sum(EEG.reject.rejthresh)==EEG.trials || sum(EEG.reject.rejthresh)+1==EEG.trials
                all_bad_epochs=1;
                warning(['No usable data for datafile', subj_filename_full]);
                if output_format==1
                    EEG = eeg_checkset(EEG);
                    EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs'));
                    EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
                elseif output_format==2
                    % Construct the full path first for clarity
                    final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_no_usable_data_all_bad_epochs.mat'));
                    parsafe_save_eeg(final_mat_path, EEG); % save .mat format
                end
            else
                EEG = pop_rejepoch(EEG,(EEG.reject.rejthresh), 0);
                EEG = eeg_checkset(EEG);
            end
        end % end of voltage threshold rejection if statement



        % if all epochs are found bad during artifact rejection
        if all_bad_epochs==1
            total_epochs_after_artifact_rejection=0;
            total_channels_interpolated=0;

            % SAVE TEMP FILE
            save_batch_result(batch_temp_dir, current_sub_id, 'failed_all_epochs_rejected', []);
            

            continue % ignore rest of the processing and go to next datafile
        else
            total_epochs_after_artifact_rejection=EEG.trials;
        end

        %% STEP 15: Interpolate deleted channels
        if interp_channels==1
            EEG = eeg_interp(EEG, channels_analysed);
            EEG = eeg_checkset(EEG);
        end
        if numel(FASTbadChans)==0 && numel(ica_prep_badChans)==0
            total_channels_interpolated=0;
        else
            total_channels_interpolated=numel(FASTbadChans)+ numel(ica_prep_badChans);
        end

        %% STEP 16: Rereference data
        if rerefer_data==1
            if iscell(reref)==1
                reref_idx=zeros(1, length(reref));
                for rr=1:length(reref)
                    reref_idx(rr)=find(strcmp({EEG.chanlocs.labels}, reref{rr}));
                end
                EEG = eeg_checkset(EEG);
                EEG = pop_reref( EEG, reref_idx);
            else
                EEG = eeg_checkset(EEG);
                EEG = pop_reref(EEG, reref);
            end
        end

        %% Save processed data
        if output_format==1
            EEG = eeg_checkset(EEG);
            EEG = pop_editset(EEG, 'setname',  strrep(subj_filename_full, subj_ext, '_processed_data'));
            EEG = pop_saveset(EEG, 'filename', strrep(subj_filename_full, subj_ext, '_processed_data.set'),'filepath', [output_location filesep 'processed_data' filesep ]); % save .set format
        elseif output_format==2
            % Construct the full path first for clarity
            final_mat_path = fullfile(output_location, 'processed_data', strrep(subj_filename_full, subj_ext, '_processed_data.mat'));
            parsafe_save_eeg(final_mat_path, EEG); % save .mat format
        end

        %% create, write/append table on each iteration of loop

        % Edited by Ana: Swapped in out_basename, and added resting-specific counts.
        % Without these the report only shows session-wide numbers, which hides
        % whether any individual resting period came out unusable.
        rest_epochs_after_rejection = zeros(1, size(rest_windows,1));
        for w = 1:size(rest_windows,1)
            rest_epochs_after_rejection(w) = count_rest_epochs(EEG, rest_windows{w,1});
        end

        report_row=table({out_basename}, {datetime('now')}, {reference_used_for_faster}, {faster_bad_channels}, {ica_preparation_bad_channels}, {length_ica_data}, ...
            {total_ICs}, {ICs_removed}, {total_epochs_before_artifact_rejection}, {total_epochs_after_artifact_rejection}, {total_channels_interpolated}, ...
            {rest_epochs_per_period}, {rest_epochs_after_rejection});

        report_row.Properties.VariableNames={'datafile_names', 'date_processed', 'reference_used_for_faster', 'faster_bad_channels', ...
            'ica_preparation_bad_channels', 'length_ica_data', 'total_ICs', 'ICs_removed', 'total_epochs_before_artifact_rejection', ...
            'total_epochs_after_artifact_rejection', 'total_channels_interpolated', 'rest_epochs_before_rejection', 'rest_epochs_after_rejection'};

        % SAVE TEMP FILE (Success)
        save_batch_result(batch_temp_dir, current_sub_id, 'completed', report_row);


    catch ME
        % --- FAILURE: UNEXPECTED ERROR ---
        % Clean the error message to remove newlines/commas for CSV safety
        clean_msg = regexprep(ME.message, '[\n\r,]', ' ');
        fail_status = ['failed_error_' clean_msg];

        % Truncate if too long (max 100 chars for tidiness)
        if length(fail_status) > 100; fail_status = fail_status(1:100); end

        fprintf('Error processing %s: %s\n', current_sub_id, ME.message);
        
        % Save failure with empty report row (or create a dummy one if preferred)
        save_batch_result(batch_temp_dir, current_sub_id, fail_status, []);

    end % End of try-catch block

end % end of subject parfor loop

% Edited by Ana: Locally there's no status CSV to update, but we still want the
% report row -- otherwise the per-period epoch counts get thrown away with the
% temp file and there's nothing to check afterwards.
if run_local
    report_csv_path = [output_location filesep 'MADE_preprocessing_report.csv'];
    for k = 1:length(subjects_to_process)
        f = fullfile(batch_temp_dir, ['batch_result_' subjects_to_process(k).id '.mat']);
        if exist(f, 'file')
            res = load(f);
            fprintf('%s: %s\n', res.sub_id, res.status_msg);
            if ~isempty(res.report_row)
                writetable(res.report_row, report_csv_path, "WriteMode", "append");
            end
            delete(f);
        else
            fprintf('%s: no result file (crashed?)\n', subjects_to_process(k).id);
        end
    end
    return
end

%% --- AGGREGATE RESULTS ---
% Now that the parallel batch is done, we safely update the CSVs ONLY for our batch
disp('Batch processing complete. Aggregating results...');

report_csv_path = [output_location filesep 'MADE_preprocessing_report.csv'];

% Iterate ONLY through the files assigned to THIS specific batch instance
% Edited by Ana: Iterating over subjects instead of files; the ID is already there.
for k = 1:length(subjects_to_process)

    batch_sub_id = subjects_to_process(k).id;
    
    % 2. Construct the expected filename for THIS subject
    expected_mat_file = fullfile(batch_temp_dir, ['batch_result_' batch_sub_id '.mat']);
    
    % 3. Process the file if it exists
    if exist(expected_mat_file, 'file')
        % Load the temp result
        res = load(expected_mat_file);
        
        % A. Update the Status CSV
        update_processing_status(res.sub_id, res.status_msg, status_csv_path, lock_file_path);
        
        % B. Update the Report CSV
        if ~isempty(res.report_row)
            try
                writetable(res.report_row, report_csv_path, "WriteMode", "append");
            catch ME
                warning('Could not write report for %s: %s', res.sub_id, ME.message);
            end
        end
        
        % C. Delete the temp file (Cleanup)
        delete(expected_mat_file);
        
    else
        % If the file is missing, the worker likely crashed (e.g. out of memory)
        warning('Batch result file missing for %s. Marking as failed.', batch_sub_id);
        update_processing_status(batch_sub_id, 'failed_worker_crash_no_result_file', status_csv_path, lock_file_path);
    end
end

disp('Aggregation complete.');



