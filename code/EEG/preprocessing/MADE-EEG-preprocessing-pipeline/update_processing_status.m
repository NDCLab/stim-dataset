%% --- HELPER FUNCTION: UPDATE STATUS ---
% Written by Kianoosh Hosseini with the help of Gemini and Claude AIs.
% Updated on Feb 9, 2026
%
% PURPOSE:
% This function safely updates the 'eeg_data_processing_status.csv' file with
% the outcome of the preprocessing (e.g., 'completed', 'failed_bad_channels').
%
% WHY THIS IS NEEDED:
% Since multiple scripts might be running at the same time (parallel processing),
% we cannot simply open and save the CSV file, or one script might overwrite
% the work of another. This function acts like a traffic controller.
%
% HOW IT WORKS:
% 1. The "Lock" (Waiting stage): It checks for a 'status_access.lock' file.
%    - If the lock exists, it means another script is currently editing the CSV.
%      This function waits (pauses) and retries every second for up to 180 seconds.
%    - It also checks if the lock is "stale" (older than 5 minutes) and deletes
%      it if the previous script crashed without cleaning up.
% 2. The Edit: Once it has exclusive access (the lock), it loads the CSV,
%    finds the row for the specific Subject ID, and updates the status column.
% 3. The Release: It saves the CSV and immediately deletes the lock file,
%    letting other waiting scripts know they can now access the file.
%
% INPUTS:
% - target_id: The Subject ID (string) to update (e.g., '270010').
% - new_status: The new status message (e.g., 'completed').
% - csv_path: Full path to the status CSV file.
% - lock_path: Full path to the temporary lock file.


%%%%%%%%%%%%%%%%%%%%%%%% NEW
function update_processing_status(target_id, new_status, csv_path, lock_path)
% This function acquires the lock, updates the CSV, and releases the lock.
% 1. Configuration
% 1. Configuration
max_retries = 100;
has_lock = false;
lock_marker = fullfile(lock_path, 'lock_timestamp.txt');

% 2. Acquire Lock
for attempt = 1:max_retries
    % Atomic mkdir - The "True" Lock
    [success, msg] = mkdir(lock_path);

    if success && isempty(msg)
        % Lock Acquired! Write the timestamp.
        try
            fid = fopen(lock_marker, 'w');
            if fid ~= -1
                fprintf(fid, '%f', now);
                fclose(fid);
            end
            has_lock = true;
            break; % Success, exit loop
        catch
            % If writing failed, release lock to avoid deadlocks
            if exist(lock_path, 'dir'); rmdir(lock_path, 's'); end
            pause(1);
        end
    else
        % Lock Failed - Check if it is Stale
        is_stale = false;

        % METHOD A: Try to read the timestamp file (The Precise Way)
        if exist(lock_marker, 'file')
            try
                last_touch = dlmread(lock_marker);
                lock_age_mins = (now - last_touch) * 24 * 60;
                if lock_age_mins > 10
                    is_stale = true;
                end
            catch
                % If reading fails, ignore and fall through to Method B
            end

            % METHOD B: Fallback to Folder Metadata (The Safety Net)
            % Use this if file is missing (Crash-Before-Write) or unreadable
        else
            d = dir(lock_path);
            if ~isempty(d)
                folder_age_mins = (now - d(1).datenum) * 24 * 60;
                if folder_age_mins > 10
                    is_stale = true;
                end
            end
        end

        % Perform deletion if stale
        if is_stale
            fprintf('Stale lock detected (>10 mins). Force removing for %s...\n', target_id);
            try
                if exist(lock_path, 'dir'); rmdir(lock_path, 's'); end
            catch
                % Someone else might have just deleted it. That is fine.
            end
        end

        % Wait random time before retry
        pause(0.5 + rand * 2);
    end
end

if ~has_lock
    warning('Could not acquire lock for %s after %d retries. Status update failed.', target_id, max_retries);
    return;
end

% 3. Read, Update, Write (With Verification)
try
    opts = detectImportOptions(csv_path);
    opts.VariableTypes = {'string', 'string', 'string'};
    StatusTable = readtable(csv_path, opts);

    % Ensure consistent string comparison
    % Convert both column and target to string to avoid cell/char mismatches
    sub_col = string(StatusTable.sub_ID);
    target_str = string(target_id);

    row_idx = find(sub_col == target_str);

    if ~isempty(row_idx)
        StatusTable.preprocessing_status(row_idx) = {new_status};
        writetable(StatusTable, csv_path);

        % Anti-Lag Verification (Just like the main script)
        pause(0.2);

        fprintf('Status updated for %s: %s\n', target_id, new_status);
    else
        warning('Subject ID %s not found in CSV during status update.', target_id);
    end

catch ME
    warning('Failed to update CSV for %s: %s', target_id, ME.message);
end

% 4. Release Lock
if exist(lock_path, 'dir')
    try
        rmdir(lock_path, 's');
    catch
        % Already gone, that's fine
    end
end
end


%%%%%%%%%%%%%%%%%%%%%%% ORIG (old)
% function update_processing_status(target_id, new_status, csv_path, lock_path)
% % This function acquires the lock, updates the CSV, and releases the lock.
%
% % 1. Acquire Lock
% max_retries = 180;
% has_lock = false;
% for attempt = 1:max_retries
%     if ~exist(lock_path, 'file')
%         try
%             fid = fopen(lock_path, 'w');
%             fprintf(fid, 'Locked for update on %s', char(datetime('now')));
%             fclose(fid);
%             has_lock = true;
%             break;
%         catch; end
%     else
%         % Check for stale lock (>5 mins)
%         f_info = dir(lock_path);
%         if (now - f_info.datenum)*24*60 > 5; delete(lock_path); end
%     end
%     pause(1);
% end
%
% if ~has_lock
%     warning('Could not acquire lock to update status for subject %s', target_id);
%     return;
% end
%
% try
%     % 2. Read, Update, Write
%     opts = detectImportOptions(csv_path);
%     opts.VariableTypes = {'string', 'string', 'string'};
%     StatusTable = readtable(csv_path, opts);
%
%     % Find row and update
%     row_idx = strcmp(StatusTable.sub_ID, target_id);
%     if any(row_idx)
%         StatusTable.preprocessing_status(row_idx) = {new_status};
%         writetable(StatusTable, csv_path);
%         fprintf('Status updated for %s: %s\n', target_id, new_status);
%     end
% catch ME
%     warning(ME.identifier, 'Failed to update CSV: %s', ME.message);
% end
%
% % 3. Release Lock
% if exist(lock_path, 'file'); delete(lock_path); end
% end