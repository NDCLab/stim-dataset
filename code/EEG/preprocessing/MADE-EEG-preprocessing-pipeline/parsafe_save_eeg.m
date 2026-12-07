%% --- HELPER FUNCTION: to bypass parfor save restrictions ---
% Written by Kianoosh Hosseini with the help of Gemini and Claude AIs.
% Updated on Feb 9, 2026
function parsafe_save_eeg(fileName, EEG_struct)
    % EEG_struct is the variable name inside the function
    % We save it so it appears as 'EEG' when loaded back into MATLAB
    EEG = EEG_struct; 
    save(fileName, 'EEG', '-v7.3'); 
end