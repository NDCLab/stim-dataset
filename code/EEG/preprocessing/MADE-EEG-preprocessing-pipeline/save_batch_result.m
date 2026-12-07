%% --- HELPER FUNCTION: Temporary Save function ---
% Written by Kianoosh Hosseini with the help of Gemini and Claude AIs.
% Updated on Feb 9, 2026
function save_batch_result(output_dir, sub_id, status_msg, report_row)
    % This saves the status and report data to a unique .mat file
    % report_row can be empty [] if the subject failed early
    fname = fullfile(output_dir, ['batch_result_' sub_id '.mat']);
    save(fname, 'sub_id', 'status_msg', 'report_row');
end
