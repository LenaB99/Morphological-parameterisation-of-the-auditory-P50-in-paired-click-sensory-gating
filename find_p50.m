% Code used for parameter values extraction from EEG recordings.
% Author: Lena Bogdanowicz
% Paper : Bogdanowicz et al., Morphological parameterisation of the auditory 
%         P50 in paired-click sensory gating: an exploratory study in 
%         anorexia nervosa

function [p50] = find_p50(pks, signal, t_checked, a)

i = 1;
pks_greater_than_0 = [];
pks_smaller_than_0_or_eql = [];

while i <= length(pks)
    if pks(i) <= 0
        pks_smaller_than_0_or_eql(length(pks_smaller_than_0_or_eql) + 1) = pks(i);
    else
        pks_greater_than_0(length(pks_greater_than_0) + 1) = pks(i);
    end
    i = i + 1;
end

if length(pks_greater_than_0) >= 1
    pks = pks_greater_than_0;
end

pks_len = length(pks);
pks_indices = [];
peak = 1;

while peak <= pks_len
    peak_ind = find(signal == pks(peak));
    pks_indices = [pks_indices, peak_ind];
    peak = peak + 1;
end

if(pks_len == 0)
    p50 = 0;
end

if(pks_len == 1)
    p50 = pks(1);
end

if a==1
    [~, ms50_after_ind] = min(abs(t_checked - 0.050));
end

if a==2
    [~, ms50_after_ind] = min(abs(t_checked - 0.550));
end

if(pks_len > 1)
    [~, p50_ind_in_pks_indices] = min(abs(pks_indices - ms50_after_ind));  
    
    p50 = pks(p50_ind_in_pks_indices);
    
    distances_from_50ms_after_ind = (pks_indices - ms50_after_ind);
    
    abs_distances_from_50ms_after_ind = abs(distances_from_50ms_after_ind);
    
    if length(unique(abs_distances_from_50ms_after_ind)) ~= length(abs_distances_from_50ms_after_ind)
        i = 1;
        count = 0;
        while i <= length(abs_distances_from_50ms_after_ind)
            if abs_distances_from_50ms_after_ind(i) == min(abs(pks_indices - ms50_after_ind))
                count = count + 1;
            end
            i = i + 1;
        end
        if count > 1
            diff_samples = min(abs(pks_indices - ms50_after_ind));
            if signal(ms50_after_ind+diff_samples) >= signal(ms50_after_ind - diff_samples)
                p50 = signal(ms50_after_ind + diff_samples);
            else
                p50 = signal(ms50_after_ind - diff_samples);
            end
        end
    end
    
    [smallest_diff, smallest_diff_ind_in_distances] = min(abs_distances_from_50ms_after_ind);
    
    abs_distances_from_50ms_after_ind_copy = abs(distances_from_50ms_after_ind);
    
    abs_distances_from_50ms_after_ind_copy(smallest_diff_ind_in_distances) = [];
     
    secnd_smallest_diff=min(abs_distances_from_50ms_after_ind_copy);
    
    [~, second_smallest_diff_ind_in_distances] = min(abs(abs_distances_from_50ms_after_ind - secnd_smallest_diff));
    
    if (abs(smallest_diff - secnd_smallest_diff) < 50)
        second_smallesst_diff_signed = distances_from_50ms_after_ind(second_smallest_diff_ind_in_distances);
        second_smallesst_diff_peak_ind = second_smallesst_diff_signed + ms50_after_ind;
        if (p50 * 2) < signal(second_smallesst_diff_peak_ind)
            p50 = signal(second_smallesst_diff_peak_ind);
        end
    end
end

end
