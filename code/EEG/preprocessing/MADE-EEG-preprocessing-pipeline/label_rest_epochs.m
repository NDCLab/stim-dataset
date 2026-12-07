function [EEG, epochs_per_period] = label_rest_epochs(EEG, rest_windows, rest_bounds, epoch_len)
%% --- HELPER FUNCTION: Tag dummy markers with their resting period ---
% Written by Ana Garcia Morazzani, August 2026.
%
% Edited by Ana: Runs on CONTINUOUS data, after the '999' markers are placed but
% before pop_epoch cuts them. Each marker that falls fully inside a resting window
% gets rewritten to that period's own code ('111' baseline, '222' afterflanker6,
% '333' afterflanker9, '444' afterflanker12) and tagged with the period name.
% Markers outside the windows stay '999' / 'NaN'. Doing it here means both the code
% and the tag ride along into EEG.epoch and survive the epochs pop_epoch drops at
% merge boundaries and the ones artifact rejection removes later.
%
% rest_bounds comes from the main script (read off EEG.event). EEG.urevent is not
% usable for this -- pop_mergeset leaves urevent latencies at their original
% per-recording values, so everything after the first recording points elsewhere.
%
% An epoch must fit ENTIRELY inside a window: the markers sit on a fixed grid from
% the start of the recording, not from S 18, so without this check the marker just
% before S 19 would pull in up to 3 seconds of post-rest data.

n_periods = size(rest_windows, 1);
epochs_per_period = zeros(1, n_periods);

lat0 = rest_bounds(:,1)';
lat1 = rest_bounds(:,2)';
win_samps = round(epoch_len * EEG.srate);

if ~isfield(EEG.event, 'rest_period')
    [EEG.event.rest_period] = deal('NaN');
end

for e = 1:numel(EEG.event)
    if ~strcmp(EEG.event(e).type, '999'); continue; end
    onset = EEG.event(e).latency;
        for w = 1:n_periods
        if ~isnan(lat0(w)) && onset >= lat0(w) && (onset + win_samps) <= lat1(w)
            % Edited by Ana: rewrite the marker code to this period's own value
            % (column 4 of rest_windows) as well as tagging it with the name.
            EEG.event(e).type        = rest_windows{w,4};
            EEG.event(e).rest_period = rest_windows{w,1};
            epochs_per_period(w) = epochs_per_period(w) + 1;
            break;
        end
    end
end

fprintf('Resting markers labeled per period: %s (total %d)\n', ...
    mat2str(epochs_per_period), sum(epochs_per_period));
end