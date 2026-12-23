% Code used for parameter values extraction from EEG recordings.
% Author: Lena Bogdanowicz
% Paper : Bogdanowicz et al., Morphological parameterisation of the auditory 
%         P50 in paired-click sensory gating: an exploratory study in 
%         anorexia nervosa

function [p50] = find_p50_gated(p50_gating_val, pks, signal, t_checked, s1_s2_diff)

[~, p50_gating_ind] = min(abs(signal - p50_gating_val));
[~, ms_50_after_S1] = min(abs(t_checked - 0.050));
[~ ,ms_50_after_S2] = min(abs(t_checked -((s1_s2_diff) + 0.050))); 

p50_gating_distance = p50_gating_ind - ms_50_after_S1;

pks_len = length(pks);
pks_indices = [];
peak = 1;

while peak <= pks_len
    peak_ind = find(signal == pks(peak));
    pks_indices = [pks_indices, peak_ind];
    peak = peak + 1;
end

pks_ind_differences_from_50_ms_after_S2 = (pks_indices - ms_50_after_S2);

if(pks_len == 0)
    p50 = 0;
end

if(pks_len == 1)
    p50 = pks(1);
end

if(pks_len > 1)
    [~, p50_ind_in_pks_indices] = min(abs(pks_ind_differences_from_50_ms_after_S2 - p50_gating_distance));  
    p50 = pks(p50_ind_in_pks_indices);
end

end
