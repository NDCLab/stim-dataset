function n = count_rest_epochs(EEG, tag)
% Edited by Ana: Counts how many epochs with a given resting-period tag survived
% artifact rejection. Checks the anchor event (the one at time 0) in each epoch.
n = 0;
for i = 1:EEG.trials
    lats = EEG.epoch(i).eventlatency;
    rps  = EEG.epoch(i).eventrest_period;
    if iscell(lats); lats = cell2mat(lats); end
    if ~iscell(rps); rps = {rps}; end
    if isempty(lats); continue; end
    [~, k] = min(abs(lats));
    if k <= numel(rps) && strcmp(rps{k}, tag); n = n + 1; end
end
end